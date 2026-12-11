#include "covarray/combination.hpp"

#include <algorithm>
#include <format>
#include <limits>
#include <stdexcept>

namespace covarray {

// unsigned __int128 is a GCC extension, not ISO C++ -- -Wpedantic flags
// using it at all, even though this project only ever builds with GCC
// (see CMakeLists.txt) and so can rely on it freely. Scoped to exactly
// the two functions below that need a type wide enough to multiply two
// std::size_t values without overflowing before the matching division
// (which is always exact: after step i the value is C(n, i + 1))
// brings the result back down.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"

std::size_t binomial(std::size_t n, std::size_t r) {
    if (r > n) {
        return 0;
    }
    const std::size_t original_r = r;
    if (r > n - r) {
        r = n - r;
    }

    // C(n, i + 1) = C(n, i) * (n - i) / (i + 1), exact at every step. The
    // __int128 intermediate has an unreachably large amount of headroom over
    // any std::size_t value.
    unsigned __int128 value = 1;
    for (std::size_t i = 0; i < r; ++i) {
        value = (value * (n - i)) / (i + 1);
    }

    if (value > std::numeric_limits<std::size_t>::max()) {
        throw std::overflow_error(
            std::format("covarray: C({}, {}) overflows std::size_t", n, original_r));
    }
    return static_cast<std::size_t>(value);
}

bool binomial_at_least(std::size_t n, std::size_t r, std::size_t threshold) {
    if (r > n) {
        return threshold == 0;
    }
    if (r > n - r) {
        r = n - r;
    }

    unsigned __int128 value = 1;
    for (std::size_t i = 0; i < r; ++i) {
        value = (value * (n - i)) / (i + 1);
        if (value >= threshold) {
            return true;
        }
    }
    return value >= threshold;
}

#pragma GCC diagnostic pop

combination_ranker::combination_ranker(std::size_t universe_size, std::size_t m)
    : n_(universe_size), m_(m) {
    if (m_ > n_) {
        throw std::invalid_argument(std::format(
            "covarray::combination_ranker: combination size {} exceeds universe size {}", m_, n_));
    }

    // Pascal's triangle, rows 0..n and columns 0..m. Entries with j > i stay
    // 0, which is what rank() needs for a combination element below its
    // position.
    table_.assign((n_ + 1) * (m_ + 1), 0);
    for (std::size_t i = 0; i <= n_; ++i) {
        table_[i * (m_ + 1)] = 1;
        for (std::size_t j = 1; j <= std::min(i, m_); ++j) {
            const std::size_t above_left = table_[((i - 1) * (m_ + 1)) + j - 1];
            const std::size_t above = table_[((i - 1) * (m_ + 1)) + j];
            if (above > std::numeric_limits<std::size_t>::max() - above_left) {
                throw std::overflow_error(std::format(
                    "covarray: C({}, {}) overflows std::size_t", i, j));
            }
            table_[(i * (m_ + 1)) + j] = above_left + above;
        }
    }
}

}  // namespace covarray
