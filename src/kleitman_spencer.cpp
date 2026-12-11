#include "covarray/kleitman_spencer.hpp"

#include <covarray/array.hpp>
#include <covarray/combination.hpp>

#include <stdexcept>
#include <vector>

namespace covarray {

namespace {

// Builds a CA(n; 2, k, 2) from the first k size-m subsets of the n - 1
// non-hub rows, in lexicographic order -- see the header documentation
// for why any distinct size-m subsets work, so "the first k" is as good
// a choice as any.
[[nodiscard]] array build_from_subsets(std::size_t n, std::size_t m, std::size_t k) {
    array result(n, k, 2, 2);

    for (std::size_t c = 0; c < k; ++c) {
        result(0, c) = 1;  // the hub row: 1 in every column.
    }

    std::vector<std::size_t> subset = first_combination(m);

    for (std::size_t c = 0; c < k; ++c) {
        for (std::size_t r = 1; r < n; ++r) {
            result(r, c) = 0;
        }
        for (const std::size_t offset : subset) {
            result(1 + offset, c) = 1;  // offset is into the n - 1 non-hub rows.
        }
        if (c + 1 < k) {
            (void)next_combination(subset, n - 1);
        }
    }

    return result;
}

}  // namespace

std::size_t kleitman_spencer_optimal_rows(std::size_t k) {
    if (k < 2) {
        throw std::invalid_argument(
            "covarray::kleitman_spencer_optimal_rows: k must be >= 2 (strength 2 requires k >= 2)");
    }

    for (std::size_t n = 2;; ++n) {
        const std::size_t m = (n / 2) - 1;
        if (binomial_at_least(n - 1, m, k)) {
            return n;
        }
    }
}

array kleitman_spencer_construct(std::size_t k) {
    const std::size_t n = kleitman_spencer_optimal_rows(k);  // also validates k
    const std::size_t m = (n / 2) - 1;
    return build_from_subsets(n, m, k);
}

array kleitman_spencer_construct_max_columns(std::size_t n) {
    if (n < 4) {
        throw std::invalid_argument(
            "covarray::kleitman_spencer_construct_max_columns: n must be >= 4 (no CA(n; 2, k, 2) "
            "with k >= 2 exists below that)");
    }

    const std::size_t m = (n / 2) - 1;
    const std::size_t k = binomial(n - 1, m);
    return build_from_subsets(n, m, k);
}

}  // namespace covarray
