#include "covarray/tuple.hpp"

#include <covarray/array.hpp>

#include <algorithm>
#include <format>
#include <functional>
#include <limits>
#include <stdexcept>

namespace covarray {

namespace {

[[nodiscard]] std::size_t checked_mul(std::size_t a, std::size_t b, const char* what) {
    if (a != 0 && b > std::numeric_limits<std::size_t>::max() / a) {
        throw std::overflow_error(std::format("covarray: {} overflows std::size_t", what));
    }
    return a * b;
}

[[nodiscard]] std::size_t checked_add(std::size_t a, std::size_t b, const char* what) {
    if (b > std::numeric_limits<std::size_t>::max() - a) {
        throw std::overflow_error(std::format("covarray: {} overflows std::size_t", what));
    }
    return a + b;
}

}  // namespace

std::size_t tuple_space(std::span<const std::size_t> cols, std::span<const std::size_t> levels) {
    std::size_t space = 1;
    for (const std::size_t c : cols) {
        space = checked_mul(space, levels[c], "the number of tuples");
    }
    return space;
}

std::size_t max_tuple_space(std::span<const std::size_t> levels, std::size_t t) {
    std::vector<std::size_t> sorted(levels.begin(), levels.end());
    std::ranges::sort(sorted, std::greater<>{});

    std::size_t space = 1;
    for (std::size_t i = 0; i < t; ++i) {
        space = checked_mul(space, sorted[i], "the product of the t largest column orders");
    }
    return space;
}

std::size_t interaction_count(std::span<const std::size_t> levels, std::size_t t) {
    // e[j] = degree-j elementary symmetric polynomial of the orders seen so
    // far; folding in one more order v adds v * e[j - 1] to each e[j].
    std::vector<std::size_t> e(t + 1, 0);
    e.at(0) = 1;
    for (const std::size_t v : levels) {
        for (std::size_t j = t; j >= 1; --j) {
            e[j] = checked_add(
                e[j], checked_mul(e[j - 1], v, "the number of interactions"), "the number of interactions");
        }
    }
    return e[t];
}

tuple_values decode_tuple(std::size_t idx,
                          std::span<const std::size_t> cols,
                          std::span<const std::size_t> levels) {
    tuple_values values(cols.size());
    for (std::size_t i = cols.size(); i-- > 0;) {
        const std::size_t v = levels[cols[i]];
        values[i] = static_cast<symbol_type>(idx % v);
        idx /= v;
    }
    return values;
}

void tuple_enumerator::reset(std::span<const std::size_t> cols,
                             std::span<const std::size_t> levels) {
    lo_.assign(cols.size(), 0);
    hi_.resize(cols.size());
    for (std::size_t i = 0; i < cols.size(); ++i) {
        hi_[i] = levels[cols[i]] - 1;
    }
    reset(cols, levels, lo_, hi_);
}

void tuple_enumerator::reset(std::span<const std::size_t> cols,
                             std::span<const std::size_t> levels,
                             std::span<const std::size_t> lo,
                             std::span<const std::size_t> hi) {
    const std::size_t t = cols.size();

    // `lo`/`hi` may alias lo_/hi_ (the first overload passes them), so copy
    // element-wise only when they do not.
    if (lo.data() != lo_.data()) {
        lo_.assign(lo.begin(), lo.end());
    }
    if (hi.data() != hi_.data()) {
        hi_.assign(hi.begin(), hi.end());
    }

    stride_.resize(t);
    stride_[t - 1] = 1;
    for (std::size_t i = t - 1; i > 0; --i) {
        stride_[i - 1] = stride_[i] * levels[cols[i]];
    }

    values_.assign(lo_.begin(), lo_.end());
    index_ = 0;
    for (std::size_t i = 0; i < t; ++i) {
        index_ += lo_[i] * stride_[i];
    }
}

}  // namespace covarray
