#include "covarray/coverage.hpp"

#include <covarray/array.hpp>
#include <covarray/combination.hpp>
#include <covarray/tuple.hpp>

#include <algorithm>
#include <format>
#include <fstream>
#include <limits>
#include <span>
#include <stdexcept>

namespace covarray {

namespace {

// Marks the tuple that row `row` covers for the column combination `combo`,
// given `a`'s columns pre-transposed into `columns_major` (column c occupies
// columns_major[c * n .. c * n + n)). A row with a wildcard (that column's
// own order, `levels[c]`) in any of the chosen columns is ignored outright:
// it covers nothing for this combination. Only symbols in [0, v_c-1] ever
// cover a tuple.
//
// `tuple_scratch` (size t) is owned by the caller and reused across every
// row and every combination, so this hot loop allocates nothing.
void mark_row(const std::vector<std::size_t>& combo,
              std::size_t row,
              std::size_t n,
              const std::vector<symbol_type>& columns_major,
              std::span<const std::size_t> levels,
              std::vector<symbol_type>& tuple_scratch,
              std::vector<bool>& covered,
              std::size_t& covered_count) {
    const std::size_t t = combo.size();
    for (std::size_t i = 0; i < t; ++i) {
        const symbol_type value = columns_major[(combo[i] * n) + row];
        if (value == levels[combo[i]]) {
            return;
        }
        tuple_scratch[i] = value;
    }

    const std::size_t idx = encode_tuple(tuple_scratch, combo, levels);
    if (!covered[idx]) {
        covered[idx] = true;
        ++covered_count;
    }
}

[[nodiscard]] missing_combination make_missing_combination(const std::vector<std::size_t>& combo,
                                                           const std::vector<bool>& covered,
                                                           std::size_t space,
                                                           std::span<const std::size_t> levels) {
    missing_combination result;
    result.columns = combo;
    for (std::size_t idx = 0; idx < space; ++idx) {
        if (!covered[idx]) {
            result.tuples.push_back(decode_tuple(idx, combo, levels));
        }
    }
    return result;
}

}  // namespace

verify_result verify_fast(const array& a, const verify_options& options) {
    a.validate_symbols();

    verify_result result;
    result.is_covering_array = true;

    const std::size_t k = a.columns();
    const std::size_t t = a.strength();
    const std::span<const std::size_t> levels = a.levels();
    const std::size_t n = a.rows();

    // t == 0 means "no columns are required to agree on anything": the one
    // trivial tuple is vacuously covered. k == 0 cannot occur with t > 0 (see
    // check_dimensions), so this also disposes of the only other degenerate
    // shape, a default-constructed array.
    if (k == 0 || t == 0) {
        return result;
    }

    // The largest tuple space any combination can have is the product of the
    // t largest column orders. Checking that one bound up front means no
    // combination can overflow later, and the scratch bitset is sized once
    // for the worst case. For a uniform array this is just v^t.
    const std::size_t max_space = max_tuple_space(levels, t);

    // Column-major transpose, built once. The algorithm below re-reads every
    // column up to C(k - 1, t - 1) times (once per combination containing it);
    // columns_major keeps each one contiguous so that repeated reread is a
    // linear scan rather than a k-element stride through array's row-major
    // storage, which is what made this worth transposing up front.
    std::vector<symbol_type> columns_major(k * n);
    for (std::size_t r = 0; r < n; ++r) {
        for (std::size_t c = 0; c < k; ++c) {
            columns_major[(c * n) + r] = a(r, c);
        }
    }

    std::vector<std::size_t> combo = first_combination(t);

    std::vector<bool> covered(max_space);
    std::vector<symbol_type> tuple_scratch(t);

    bool has_combo = true;
    while (has_combo) {
        const std::size_t space = tuple_space(combo, levels);
        std::fill_n(covered.begin(), space, false);
        std::size_t covered_count = 0;

        // The loop condition is the whole point: once covered_count reaches
        // space, every tuple of this combination has been seen and the remaining rows have
        // nothing left to contribute.
        for (std::size_t r = 0; r < n && covered_count < space; ++r) {
            mark_row(combo, r, n, columns_major, levels, tuple_scratch, covered, covered_count);
        }

        ++result.combinations_checked;
        if (covered_count < space) {
            result.is_covering_array = false;
            ++result.combinations_with_missing;
            result.missing_tuples_total += space - covered_count;
            if (options.collect_missing) {
                result.missing.push_back(make_missing_combination(combo, covered, space, levels));
            }
            if (!options.check_all_combinations) {
                break;
            }
        }

        has_combo = next_combination(combo, k);
    }

    return result;
}

std::string summarize(const verify_result& result) {
    return std::format(
        "{} of {} column combination{} missing at least one tuple, {} tuple{} missing in total",
        result.combinations_with_missing,
        result.combinations_checked,
        result.combinations_checked == 1 ? "" : "s",
        result.missing_tuples_total,
        result.missing_tuples_total == 1 ? "" : "s");
}

std::string missing_report_filename(const array& a) {
    // levels_string() with '_' separators: `v2^3` for a uniform array,
    // `v2^3_3^2` for a mixed-level one.
    return std::format("N{}k{}v{}t{}.missing",
                       a.rows(),
                       a.columns(),
                       levels_string(a, '_'),
                       a.strength());
}

void write_missing(const std::filesystem::path& path, const array& a, const verify_result& result) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("covarray: cannot open '{}' for writing", path.string()));
    }

    out << "# covarray missing-tuple report\n"
        << "# N=" << a.rows() << " k=" << a.columns() << " v=" << levels_string(a)
        << " t=" << a.strength() << "\n"
        << "# columns are 0-indexed; symbols are 0-indexed (a column's wildcard is its own "
           "order, v)\n"
        << "# one block per deficient column combination: a header line naming its\n"
        << "# columns and how many tuples it is missing, then one line per missing\n"
        << "# tuple listing its symbols in the same column order.\n";

    for (const missing_combination& combo : result.missing) {
        out << "columns";
        for (const std::size_t c : combo.columns) {
            out << ' ' << c;
        }
        out << " : " << combo.tuples.size() << " missing\n";
        for (const tuple_values& tuple : combo.tuples) {
            for (std::size_t i = 0; i < tuple.size(); ++i) {
                if (i != 0) {
                    out << ' ';
                }
                out << static_cast<unsigned>(tuple[i]);
            }
            out << '\n';
        }
    }

    out << "# total: " << result.combinations_with_missing << " of " << result.combinations_checked
        << " combinations missing " << result.missing_tuples_total << " tuples overall\n";
}

}  // namespace covarray
