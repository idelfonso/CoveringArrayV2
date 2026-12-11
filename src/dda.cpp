#include "covarray/dda.hpp"

#include <covarray/array.hpp>
#include <covarray/combination.hpp>
#include <covarray/tuple.hpp>

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace covarray {

namespace {

// Two densities within this relative tolerance (plus an absolute floor, see
// dda_builder::floor_) are treated as tied, so that the lowest-index
// tie-break below is decided by the data and not by floating-point rounding.
constexpr double tie_tolerance = 1e-9;

[[nodiscard]] std::size_t checked_add(std::size_t a, std::size_t b, std::string_view what) {
    if (b > std::numeric_limits<std::size_t>::max() - a) {
        throw std::overflow_error(std::format("covarray::dda: {} overflows std::size_t", what));
    }
    return a + b;
}

// One run of the DDA. All state lives here so the per-row routines can share
// it without long parameter lists.
//
// Per t-subset S of columns (indexed by colex rank) and per row under
// construction, the builder keeps:
//   r_[S]            how many uncovered tuples of S agree with the fixed columns;
//   cnt_[S][q][x]    of those, how many put symbol x at S's q-th column.
// The paper's delta_S = (r_S / v_max^free(S))^c is a function of r_S and the
// number of free columns alone, and the value-dependent density the symbol
// choice needs is (cnt_[S][q][x] / v_max^(free(S) - 1))^c. Both are summed
// into d_ (factor density) and w_ (per column and symbol) so each choice is a
// scan over k or v entries; fixing a column then corrects exactly the
// subsets that contain it.
class dda_builder {
   public:
    dda_builder(const std::vector<std::size_t>& levels, std::size_t t, double inflation)
        : levels_(levels),
          k_(levels.size()),
          t_(t),
          vmax_(*std::ranges::max_element(levels)),
          inflation_(inflation),
          vmax_pow_(t + 1, 1.0),
          ranker_(k_, t),
          d_(k_),
          w_(k_ * vmax_),
          is_fixed_(k_),
          row_(k_),
          cols_(t),
          lo_(t),
          hi_(t),
          block_(t),
          free_pos_(t) {
        for (std::size_t m = 1; m <= t_; ++m) {
            vmax_pow_[m] = vmax_pow_[m - 1] * static_cast<double>(vmax_);
        }
        build_offsets();
    }

    [[nodiscard]] array build() {
        std::vector<symbol_type> data;
        std::size_t n = 0;

        while (uncovered_ > 0) {
            compute_row_start_state();
            std::ranges::fill(is_fixed_, false);

            for (std::size_t step = 0; step < k_; ++step) {
                const std::size_t s = choose_factor();
                const std::size_t x = choose_symbol(s);
                fix(s, x);
                row_[s] = static_cast<symbol_type>(x);
                is_fixed_[s] = true;
            }

            // The density never decreases as columns are fixed, and a fully
            // fixed row's density is its number of newly covered
            // interactions, so a row that starts with something uncovered
            // covers at least one. Zero would mean a bug, and without this
            // guard it would loop forever.
            if (commit_row() == 0) {
                throw std::logic_error("covarray::dda_construct: a row covered nothing new");
            }
            data.insert(data.end(), row_.begin(), row_.end());
            ++n;
        }

        array result(n, levels_, t_);
        std::ranges::copy(data, result.data().begin());
        return result;
    }

   private:
    // Lays out the tables indexed by subset: the covered-flag table (subset of
    // colex rank r owns covered_[offsets_[r] .. offsets_[r] + space), indexed
    // by tuple number, see tuple.hpp) and the symbol-count table (subset r
    // owns cnt_[cnt_off_[r] ..), one block of v_c counters per column c of the
    // subset, in column order).
    void build_offsets() {
        // Fail with overflow_error, not a failed allocation, when the tables
        // below could not even be indexed.
        (void)interaction_count(levels_, t_);

        const std::size_t subsets = ranker_.count();
        offsets_.resize(subsets);
        cnt_off_.resize(subsets);
        r_.resize(subsets);

        std::size_t total = 0;
        std::size_t counters = 0;
        ranker_.for_each([&](const std::vector<std::size_t>& cols, std::size_t rank) {
            offsets_[rank] = total;
            total = checked_add(total, tuple_space(cols, levels_), "the number of interactions");

            cnt_off_[rank] = counters;
            for (const std::size_t c : cols) {
                counters = checked_add(counters, levels_[c], "the symbol-count table size");
            }
        });

        covered_.assign(total, false);
        uncovered_ = total;
        cnt_.assign(counters, 0);
    }

    // ---- density bookkeeping -----------------------------------------------

    // A density term x -> x^c.
    [[nodiscard]] double inflate(double x) const {
        if (inflation_ == 1.0) {
            return x;
        }
        if (inflation_ == 2.0) {
            return x * x;
        }
        return std::pow(x, inflation_);
    }

    // The state at the start of a row, when no column is fixed: every
    // uncovered tuple is consistent, so r_[S] is just S's uncovered count and
    // cnt_[S][q][x] how many of them put x at its q-th column; d_ and w_ are
    // the corresponding sums of delta_S and of the symbol densities.
    void compute_row_start_state() {
        std::ranges::fill(d_, 0.0);
        std::ranges::fill(w_, 0.0);

        ranker_.for_each([&](const std::vector<std::size_t>& cols, std::size_t rank) {
            const std::size_t offset = offsets_[rank];

            std::size_t block = cnt_off_[rank];
            for (std::size_t q = 0; q < t_; ++q) {
                block_[q] = block;
                block += levels_[cols[q]];
            }
            std::fill(cnt_.begin() + static_cast<std::ptrdiff_t>(cnt_off_[rank]),
                      cnt_.begin() + static_cast<std::ptrdiff_t>(block),
                      std::size_t{0});

            std::size_t uncovered = 0;
            enumerator_.reset(cols, levels_);
            do {
                if (!covered_[offset + enumerator_.index()]) {
                    ++uncovered;
                    const std::span<const std::size_t> values = enumerator_.values();
                    for (std::size_t q = 0; q < t_; ++q) {
                        ++cnt_[block_[q] + values[q]];
                    }
                }
            } while (enumerator_.next());
            r_[rank] = uncovered;

            if (uncovered == 0) {
                return;
            }
            const double delta = inflate(static_cast<double>(uncovered) / vmax_pow_[t_]);
            for (std::size_t q = 0; q < t_; ++q) {
                d_[cols[q]] += delta;
                for (std::size_t x = 0; x < levels_[cols[q]]; ++x) {
                    const std::size_t count = cnt_[block_[q] + x];
                    if (count != 0) {
                        w_[(cols[q] * vmax_) + x] +=
                            inflate(static_cast<double>(count) / vmax_pow_[t_ - 1]);
                    }
                }
            }
        });

        // Floating-point rounding leaves residue around this magnitude; see
        // strictly_greater().
        floor_ = 1e-12 * std::max(*std::ranges::max_element(d_), *std::ranges::max_element(w_));
    }

    [[nodiscard]] bool strictly_greater(double a, double b) const noexcept {
        return (a - b) > (tie_tolerance * std::max(std::abs(a), std::abs(b))) + floor_;
    }

    // Which free column to fix next: the greatest factor density d_; ties go
    // to the lowest column index (the scan is ascending and only a *strictly*
    // greater density displaces the current best), as in the paper.
    //
    // This and choose_symbol() are the two places the algorithm's choices
    // live.
    [[nodiscard]] std::size_t choose_factor() const {
        std::size_t best = k_;
        for (std::size_t c = 0; c < k_; ++c) {
            if (is_fixed_[c]) {
                continue;
            }
            if (best == k_ || strictly_greater(d_[c], d_[best])) {
                best = c;
            }
        }
        return best;
    }

    // Which symbol to give column `s`: the one whose resulting factor density
    // w_[s][x] is largest; ties go to the lowest symbol (the paper's Figure
    // 1 takes the first of the tied maxima).
    [[nodiscard]] std::size_t choose_symbol(std::size_t s) const {
        std::size_t best = 0;
        for (std::size_t x = 1; x < levels_[s]; ++x) {
            if (strictly_greater(w_[(s * vmax_) + x], w_[(s * vmax_) + best])) {
                best = x;
            }
        }
        return best;
    }

    // Fixes free column `s` to symbol `x` and brings r_, cnt_, d_ and w_ up to
    // date. Only the C(k - 1, t - 1) subsets S containing `s` change. For
    // each, with m free columns before the fix (counting `s`):
    //   - r_[S] becomes cnt_[S][s][x], the tuples that agree with s = x;
    //   - delta_S changes from (r_old / v_max^m)^c to (r_new / v_max^(m-1))^c,
    //     and every other free column of S has that difference added to d_;
    //   - each other free column q's symbol densities, (cnt / v_max^(m-1))^c
    //     before, become (cnt' / v_max^(m-2))^c after, where cnt' drops the
    //     tuples with s != x.
    // Subtracting the old term and adding the new one keeps w_ exact up to
    // rounding without re-summing over every subset.
    void fix(std::size_t s, std::size_t x) {
        const std::size_t r = t_ - 1;
        std::vector<std::size_t> sub = first_combination(r);

        do {
            // Merge `s` into the (t - 1)-subset of the other columns,
            // keeping `cols_` sorted. Subset index m names column m when
            // m < s, and column m + 1 otherwise.
            std::size_t n_cols = 0;
            std::size_t pos_s = r;
            bool placed = false;
            for (std::size_t i = 0; i < r; ++i) {
                const std::size_t col = sub[i] < s ? sub[i] : sub[i] + 1;
                if (!placed && col > s) {
                    pos_s = n_cols;
                    cols_[n_cols++] = s;
                    placed = true;
                }
                cols_[n_cols++] = col;
            }
            if (!placed) {
                pos_s = n_cols;
                cols_[n_cols++] = s;
            }

            const std::size_t rank = ranker_.rank(cols_);
            std::size_t block = cnt_off_[rank];
            std::size_t free_count = 0;  // m: free columns of S, `s` included
            for (std::size_t q = 0; q < t_; ++q) {
                const std::size_t c = cols_[q];
                block_[q] = block;
                block += levels_[c];
                free_pos_[q] = (q != pos_s && !is_fixed_[c]) ? 1 : 0;
                if (q == pos_s || !is_fixed_[c]) {
                    ++free_count;
                }
            }

            const std::size_t r_new = cnt_[block_[pos_s] + x];
            if (free_count >= 2) {
                const double delta_old =
                    inflate(static_cast<double>(r_[rank]) / vmax_pow_[free_count]);
                const double delta_new =
                    inflate(static_cast<double>(r_new) / vmax_pow_[free_count - 1]);

                for (std::size_t q = 0; q < t_; ++q) {
                    if (free_pos_[q] == 0) {
                        continue;
                    }
                    const std::size_t c = cols_[q];
                    d_[c] += delta_new - delta_old;
                    for (std::size_t y = 0; y < levels_[c]; ++y) {
                        const std::size_t count = cnt_[block_[q] + y];
                        if (count != 0) {
                            w_[(c * vmax_) + y] -=
                                inflate(static_cast<double>(count) / vmax_pow_[free_count - 1]);
                        }
                    }
                }

                drop_inconsistent_tuples(rank, pos_s, x);

                for (std::size_t q = 0; q < t_; ++q) {
                    if (free_pos_[q] == 0) {
                        continue;
                    }
                    const std::size_t c = cols_[q];
                    for (std::size_t y = 0; y < levels_[c]; ++y) {
                        const std::size_t count = cnt_[block_[q] + y];
                        if (count != 0) {
                            w_[(c * vmax_) + y] +=
                                inflate(static_cast<double>(count) / vmax_pow_[free_count - 2]);
                        }
                    }
                }
            }
            r_[rank] = r_new;
        } while (next_combination(sub, k_ - 1));
    }

    // For the subset in `cols_` (colex rank `rank`, `block_` and `free_pos_`
    // already set up): removes every uncovered tuple that agrees with the
    // fixed columns but has a symbol other than `x` at position `pos_s` from
    // the symbol counts of the subset's other free columns. Enumerates only
    // tuples that agree with the fixed columns.
    void drop_inconsistent_tuples(std::size_t rank, std::size_t pos_s, std::size_t x) {
        for (std::size_t q = 0; q < t_; ++q) {
            const std::size_t c = cols_[q];
            if (q != pos_s && is_fixed_[c]) {
                lo_[q] = row_[c];
                hi_[q] = row_[c];
            } else {
                lo_[q] = 0;
                hi_[q] = levels_[c] - 1;
            }
        }

        const std::size_t offset = offsets_[rank];
        enumerator_.reset(cols_, levels_, lo_, hi_);
        do {
            const std::span<const std::size_t> values = enumerator_.values();
            if (values[pos_s] != x && !covered_[offset + enumerator_.index()]) {
                for (std::size_t q = 0; q < t_; ++q) {
                    if (free_pos_[q] != 0) {
                        --cnt_[block_[q] + values[q]];
                    }
                }
            }
        } while (enumerator_.next());
    }

    // Marks every interaction the finished row covers; returns how many of
    // them were new.
    [[nodiscard]] std::size_t commit_row() {
        std::size_t newly_covered = 0;
        ranker_.for_each([&](const std::vector<std::size_t>& cols, std::size_t rank) {
            const std::size_t bit = offsets_[rank] + encode_projection(row_, cols, levels_);
            if (!covered_[bit]) {
                covered_[bit] = true;
                ++newly_covered;
            }
        });
        uncovered_ -= newly_covered;
        return newly_covered;
    }

    const std::vector<std::size_t>& levels_;
    std::size_t k_;
    std::size_t t_;
    std::size_t vmax_;
    double inflation_;
    std::vector<double> vmax_pow_;  // vmax_pow_[m] = v_max^m, m = 0..t

    combination_ranker ranker_;  // colex rank of each t-subset of columns
    std::vector<std::size_t> offsets_;  // covered_ offset, by colex rank
    std::vector<std::size_t> cnt_off_;  // cnt_ offset, by colex rank
    std::vector<bool> covered_;
    std::size_t uncovered_ = 0;

    std::vector<std::size_t> r_;    // see the class comment
    std::vector<std::size_t> cnt_;  // see the class comment
    std::vector<double> d_;         // factor density per column
    std::vector<double> w_;         // symbol density per (column, symbol)
    double floor_ = 0.0;
    std::vector<char> is_fixed_;
    std::vector<symbol_type> row_;

    // Scratch reused across the inner loops so they allocate nothing.
    std::vector<std::size_t> cols_;
    std::vector<std::size_t> lo_;
    std::vector<std::size_t> hi_;
    std::vector<std::size_t> block_;
    std::vector<char> free_pos_;
    tuple_enumerator enumerator_;
};

}  // namespace

array dda_construct(const std::vector<std::size_t>& levels,
                    std::size_t t,
                    const dda_options& options) {
    check_dimensions(0, levels, t);
    if (!std::isfinite(options.inflation) || options.inflation < 1.0) {
        throw std::invalid_argument(
            std::format("covarray::dda_construct: inflation {} must be a finite number >= 1",
                        options.inflation));
    }

    // Nothing to cover: no strength, or no columns (check_dimensions forces
    // t == 0 when k == 0).
    if (t == 0 || levels.empty()) {
        return array(0, levels, t);
    }

    dda_builder builder(levels, t, options.inflation);
    return builder.build();
}

array dda_construct(std::size_t k, std::size_t v, std::size_t t, const dda_options& options) {
    check_dimensions(0, k, v, t);
    return dda_construct(std::vector<std::size_t>(k, v), t, options);
}

}  // namespace covarray
