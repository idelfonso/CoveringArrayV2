// The covering array type: an N x k matrix of symbols plus its defining
// parameters (N, k, t) and one order (number of symbols) per column.
//
// A covering array CA(N; t, k, v) is stored as a row-major N x k matrix of
// symbols in `{0, ..., v-1}`, plus the reserved wildcard symbol `v` for
// entries that carry no coverage obligation. A *mixed-level* covering array
// generalizes this: column c has its own order `v_c`, holds symbols in
// `{0, ..., v_c-1}`, and its wildcard is `v_c`. A uniform array is just the
// special case where every `v_c` is equal, and everything below that only
// mentions "the order" refers to that case. This header is deliberately a
// pure data type: dimensions, storage and bounds-checked access, nothing
// else.
//   - Reading it from and writing it to the project's text format lives in
//     covarray::read_array() / covarray::write_array() (covarray/io.hpp).
//   - Checking that it actually covers every t-tuple is a separate
//     concern, covarray::verify_fast() (covarray/coverage.hpp) — an array
//     mid-repair by a heuristic is allowed to be momentarily non-covering,
//     so that check is never forced on construction or mutation here.
#ifndef COVARRAY_ARRAY_HPP
#define COVARRAY_ARRAY_HPP

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace covarray {

// One matrix entry. `v` is hard-capped at 255 project-wide, and the
// wildcard symbol is `v` itself, so `std::uint8_t` represents every legal
// value (0..255) with no wasted storage and no risk of overflow at the cap.
using symbol_type = std::uint8_t;

// Hard limit on the order (number of symbols per factor). Above this, the
// wildcard symbol (`v`) would not fit in symbol_type. Applies to every
// column of a mixed-level array individually.
inline constexpr std::size_t max_order = 255;

// Location of a symbol outside `[0, v]`, as found by array::find_invalid_symbol().
struct symbol_violation {
    std::size_t row;     // 0-based row index of the offending entry.
    std::size_t column;  // 0-based column index of the offending entry.
    symbol_type value;   // The out-of-range value itself.
};

// A run of `count` consecutive columns that all have order `order`; see
// array::level_groups().
struct level_group {
    std::size_t order;
    std::size_t count;
};

// Checks that `(n, k, v, t)` are self-consistent.
//
// `v` must be in `[1, max_order]`, and `t` must not exceed `k`.
// `N` carries no constraint of its own -- `N == 0` is a legal, empty array.
//
//   n - rows (unconstrained; accepted for signature symmetry with the
//       other three parameters).
//   k - columns.
//   v - order (number of symbols); must be in `[1, max_order]`.
//   t - strength; must satisfy `t <= k`.
// Throws std::invalid_argument naming the offending parameter on failure.
void check_dimensions(std::size_t n, std::size_t k, std::size_t v, std::size_t t);

// Mixed-level overload: checks that `(n, levels, t)` are self-consistent,
// where `levels[c]` is column c's order and `k = levels.size()`.
//
// Every `levels[c]` must be in `[1, max_order]`, and `t` must not exceed `k`
// (and must be 0 when `k` is 0). `n` is unconstrained, as above.
// Throws std::invalid_argument naming the offending column or parameter.
void check_dimensions(std::size_t n, std::span<const std::size_t> levels, std::size_t t);

// A covering array CA(N; t, k, v): an N x k matrix of symbols, plus
// the parameters that define it -- or, more generally, a mixed-level
// covering array whose columns have individual orders.
//
// Entries of column c are in `[0, v_c-1]`, or equal to `v_c` for a wildcard
// ("don't care", no coverage obligation).
//
// This type enforces its own shape invariants (dimensions self-consistent,
// symbols in range) but not the covering property itself — see the file
// documentation above.
class array {
   public:
    // Constructs an empty (0 x 0) array. Valid but not useful on its own;
    // typically immediately overwritten by covarray::read_array().
    array() noexcept = default;

    // Allocates an N x k matrix in which every column has order `v`, with
    // the given strength, every entry initialized to symbol 0.
    //   n - rows.
    //   k - columns.
    //   v - order (number of symbols).
    //   t - strength.
    // Throws std::invalid_argument if the dimensions are not self-consistent
    // (see check_dimensions()).
    array(std::size_t n, std::size_t k, std::size_t v, std::size_t t);

    // Allocates a mixed-level N x k matrix, where `k = levels.size()` and
    // column c has order `levels[c]`. Every entry is initialized to symbol 0.
    // Throws std::invalid_argument if the dimensions are not self-consistent
    // (see the mixed-level check_dimensions()).
    array(std::size_t n, const std::vector<std::size_t>& levels, std::size_t t);

    [[nodiscard]] std::size_t rows() const noexcept { return n_; }  // N

    [[nodiscard]] std::size_t columns() const noexcept { return k_; }  // k

    // The order of a uniform array. For a mixed-level array this is the
    // *largest* column order (0 for an array with no columns); use
    // order(col) or levels() when the individual orders matter.
    [[nodiscard]] std::size_t order() const noexcept { return max_order_; }  // v

    // The order (number of symbols) of column `col`; undefined behavior if
    // `col >= columns()`.
    [[nodiscard]] std::size_t order(std::size_t col) const noexcept { return levels_[col]; }

    // Every column's order, in column order; `levels().size() == columns()`.
    [[nodiscard]] std::span<const std::size_t> levels() const noexcept { return levels_; }

    // True iff every column has the same order (always true for 0 or 1 columns).
    [[nodiscard]] bool is_uniform() const noexcept { return uniform_; }

    // The columns' orders run-length encoded, in column order, e.g. orders
    // 2 2 3 2 become {(2,2), (3,1), (2,1)}. Empty for an array with no columns.
    [[nodiscard]] std::vector<level_group> level_groups() const;

    [[nodiscard]] std::size_t strength() const noexcept { return t_; }  // t

    // The reserved "don't care" symbol of column `col`: `order(col)`, one past
    // that column's last real symbol. Undefined behavior if `col >= columns()`.
    [[nodiscard]] symbol_type wildcard(std::size_t col) const noexcept {
        return static_cast<symbol_type>(levels_[col]);
    }

    // Whether `s` is the wildcard symbol of column `col`.
    [[nodiscard]] bool is_wildcard(std::size_t col, symbol_type s) const noexcept {
        return s == wildcard(col);
    }

    // True iff this array has zero rows.
    [[nodiscard]] bool empty() const noexcept { return n_ == 0; }

    // Unchecked element access for inner search/coverage loops.
    //
    // No bounds or range check. Intended for maximum performance.
    // Prefer at() wherever the indices, or the stored value, are
    // not already known-good (file I/O, tests).
    //   row - 0-based row index; undefined behavior if `row >= rows()`.
    //   col - 0-based column index; undefined behavior if `col >= columns()`.
    [[nodiscard]] symbol_type& operator()(std::size_t row, std::size_t col) noexcept {
        return data_[(row * k_) + col];
    }

    // Const overload of operator()(std::size_t, std::size_t).
    [[nodiscard]] symbol_type operator()(std::size_t row, std::size_t col) const noexcept {
        return data_[(row * k_) + col];
    }

    // Bounds-checked element access.
    //
    // Does not check that the stored symbol itself is in range — use
    // find_invalid_symbol() for that.
    // Throws std::out_of_range if `row >= rows()` or `col >= columns()`.
    [[nodiscard]] symbol_type& at(std::size_t row, std::size_t col);

    // Const overload of at(std::size_t, std::size_t).
    [[nodiscard]] symbol_type at(std::size_t row, std::size_t col) const;

    // Row `r` as a mutable, contiguous span of columns() symbols.
    [[nodiscard]] std::span<symbol_type> row(std::size_t r) noexcept {
        return std::span(data_).subspan(r * k_, k_);
    }

    // Const overload of row(std::size_t).
    [[nodiscard]] std::span<const symbol_type> row(std::size_t r) const noexcept {
        return std::span(data_).subspan(r * k_, k_);
    }

    // The whole matrix, row-major and contiguous — for vectorized coverage code.
    [[nodiscard]] std::span<symbol_type> data() noexcept { return data_; }

    // Const overload of data().
    [[nodiscard]] std::span<const symbol_type> data() const noexcept { return data_; }

    // Finds the first entry outside its column's `[0, v_c]` in row-major
    // order, if any.
    //
    // An array accepted by covarray::write_array() always has none.
    // Returns the location of the first out-of-range symbol, or
    // `std::nullopt` if every entry is valid.
    [[nodiscard]] std::optional<symbol_violation> find_invalid_symbol() const noexcept;

    // Validates every entry is in its column's `[0, v_c]`.
    // Throws std::invalid_argument naming the row, column and value of the
    // first out-of-range symbol, if any; otherwise does nothing.
    void validate_symbols() const;

   private:
    std::size_t n_ = 0;
    std::size_t k_ = 0;
    std::size_t t_ = 0;
    std::size_t max_order_ = 0;  // largest levels_ entry; 0 when k_ == 0.
    bool uniform_ = true;
    std::vector<std::size_t> levels_;  // per-column order; size k_.
    std::vector<symbol_type> data_;
};

// The column orders of `a` as the compact text used by the file format and
// reports: run-length groups `v^m` joined by `separator`, e.g. `"6^12"` for a
// uniform array or `"2^3 3^2"` for a mixed one. An array with no columns
// gives `"1^0"`.
[[nodiscard]] std::string levels_string(const array& a, char separator = ' ');

}  // namespace covarray

#endif  // COVARRAY_ARRAY_HPP
