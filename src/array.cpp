#include "covarray/array.hpp"

#include <algorithm>
#include <functional>
#include <format>

namespace covarray {

namespace {

// The strength-vs-column-count rule shared by both check_dimensions()
// overloads.
void check_strength(std::size_t k, std::size_t t) {
    if (k == 0) {
        if (t != 0) {
            throw std::invalid_argument("covarray::array: strength t must be 0 when k = 0");
        }
        return;
    }

    if (t > k) {
        throw std::invalid_argument(
            std::format("covarray::array: strength t = {} exceeds column count k = {}", t, k));
    }
}

// Validates a uniform (n, k, v, t) and expands it to the per-column levels
// the mixed-level constructor takes. Exists so the uniform constructor can
// delegate while still rejecting a bad `v` even when k == 0.
[[nodiscard]] std::vector<std::size_t> uniform_levels(std::size_t n,
                                                      std::size_t k,
                                                      std::size_t v,
                                                      std::size_t t) {
    check_dimensions(n, k, v, t);
    return std::vector<std::size_t>(k, v);
}

}  // namespace

void check_dimensions([[maybe_unused]] std::size_t n, std::size_t k, std::size_t v, std::size_t t) {
    // N carries no constraint of its own; every value including 0 is legal.

    if (v < 1 || v > max_order) {
        throw std::invalid_argument(
            std::format("covarray::array: order v = {} is out of range [1, {}]", v, max_order));
    }

    check_strength(k, t);
}

void check_dimensions([[maybe_unused]] std::size_t n,
                      std::span<const std::size_t> levels,
                      std::size_t t) {
    for (std::size_t c = 0; c < levels.size(); ++c) {
        if (levels[c] < 1 || levels[c] > max_order) {
            throw std::invalid_argument(std::format(
                "covarray::array: order v = {} of column {} is out of range [1, {}]",
                levels[c],
                c,
                max_order));
        }
    }

    check_strength(levels.size(), t);
}

array::array(std::size_t n, std::size_t k, std::size_t v, std::size_t t)
    : array(n, uniform_levels(n, k, v, t), t) {}

array::array(std::size_t n, const std::vector<std::size_t>& levels, std::size_t t)
    : n_(n), k_(levels.size()), t_(t), levels_(levels) {
    check_dimensions(n_, levels_, t_);

    max_order_ = levels_.empty() ? 0 : *std::ranges::max_element(levels_);
    uniform_ = std::ranges::adjacent_find(levels_, std::not_equal_to<>{}) == levels_.end();
    data_.assign(n_ * k_, symbol_type{0});
}

std::vector<level_group> array::level_groups() const {
    std::vector<level_group> groups;
    for (const std::size_t v : levels_) {
        if (!groups.empty() && groups.back().order == v) {
            ++groups.back().count;
        } else {
            groups.push_back({v, 1});
        }
    }
    return groups;
}

symbol_type& array::at(std::size_t row, std::size_t col) {
    if (row >= n_ || col >= k_) {
        throw std::out_of_range(std::format(
            "covarray::array::at: index ({}, {}) out of range for a {} x {} array", row, col, n_, k_));
    }
    return data_[(row * k_) + col];
}

symbol_type array::at(std::size_t row, std::size_t col) const {
    return const_cast<array&>(*this).at(row, col);
}

std::optional<symbol_violation> array::find_invalid_symbol() const noexcept {
    for (std::size_t r = 0; r < n_; ++r) {
        for (std::size_t c = 0; c < k_; ++c) {
            const symbol_type s = data_[(r * k_) + c];
            if (s > wildcard(c)) {  // valid symbols are 0..v_c inclusive.
                return symbol_violation{r, c, s};
            }
        }
    }
    return std::nullopt;
}

void array::validate_symbols() const {
    const auto violation = find_invalid_symbol();
    if (!violation) {
        return;
    }
    throw std::invalid_argument(std::format(
        "covarray::array: symbol {} at (row {}, column {}) is out of range [0, {}]",
        static_cast<unsigned>(violation->value),
        violation->row,
        violation->column,
        order(violation->column)));
}

std::string levels_string(const array& a, char separator) {
    const std::vector<level_group> groups = a.level_groups();
    if (groups.empty()) {
        return "1^0";
    }

    std::string text;
    for (const level_group& g : groups) {
        if (!text.empty()) {
            text += separator;
        }
        text += std::format("{}^{}", g.order, g.count);
    }
    return text;
}

}  // namespace covarray
