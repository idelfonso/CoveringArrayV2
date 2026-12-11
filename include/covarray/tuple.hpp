// Tuples: the symbol assignments ("interactions") that a covering array has to
// cover on a set of columns, and their numbering.
//
// A *tuple* over a sorted set of columns `cols` is one symbol per column,
// symbol i in `[0, levels[cols[i]])` where `levels[c]` is column c's order.
// The `prod levels[cols[i]]` tuples over `cols` are numbered by a mixed-radix
// encoding, first column most significant, so a uniform array's tuples are
// numbered in plain base-v order and a mixed-level array's in the radix its
// own columns define.
//
// Shared by coverage checking (which tuples does a row cover on a column
// combination) and the DDA (its covered-flag table and symbol counts are
// indexed by tuple number).
#ifndef COVARRAY_TUPLE_HPP
#define COVARRAY_TUPLE_HPP

#include <covarray/array.hpp>

#include <cstddef>
#include <span>
#include <vector>

namespace covarray {

// One tuple's symbols, in the column order of the combination it belongs to.
using tuple_values = std::vector<symbol_type>;

// ---- Sizes -----------------------------------------------------------------

// The number of tuples over `cols`: the product of their columns' orders.
// Throws std::overflow_error if it does not fit in std::size_t.
[[nodiscard]] std::size_t tuple_space(std::span<const std::size_t> cols,
                                      std::span<const std::size_t> levels);

// The largest tuple_space() over any `t` columns: the product of the `t`
// largest orders. Useful to check once, up front, that no combination can
// overflow, and to size scratch space once. Requires t <= levels.size().
// Throws std::overflow_error if it does not fit in std::size_t.
[[nodiscard]] std::size_t max_tuple_space(std::span<const std::size_t> levels, std::size_t t);

// The number of t-way interactions in total: the sum of tuple_space() over
// every t-subset of columns -- the degree-t elementary symmetric polynomial
// of `levels`, which is C(k, t) * v^t for a uniform array. 1 when t == 0.
// Throws std::overflow_error if it (or an intermediate term) does not fit in
// std::size_t.
[[nodiscard]] std::size_t interaction_count(std::span<const std::size_t> levels, std::size_t t);

// ---- Numbering -------------------------------------------------------------

// The number of the tuple whose i-th symbol is `values[i]`, over `cols`:
//   (...((values[0]) * v_1 + values[1]) * v_2 + ...) + values[t-1],
// with v_i = levels[cols[i]]. `values` must hold one in-range symbol per
// column of `cols`; no range check is done.
[[nodiscard]] inline std::size_t encode_tuple(std::span<const symbol_type> values,
                                              std::span<const std::size_t> cols,
                                              std::span<const std::size_t> levels) noexcept {
    std::size_t idx = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        idx = (idx * levels[cols[i]]) + values[i];
    }
    return idx;
}

// Like encode_tuple() for the tuple a whole row projects onto `cols`:
// `row[c]` is the symbol of column c, and the tuple's i-th symbol is
// `row[cols[i]]`. Saves gathering the symbols first.
[[nodiscard]] inline std::size_t encode_projection(std::span<const symbol_type> row,
                                                   std::span<const std::size_t> cols,
                                                   std::span<const std::size_t> levels) noexcept {
    std::size_t idx = 0;
    for (const std::size_t c : cols) {
        idx = (idx * levels[c]) + row[c];
    }
    return idx;
}

// Inverse of encode_tuple(): the symbols of tuple number `idx` over `cols`.
// `idx` must be below tuple_space(cols, levels).
[[nodiscard]] tuple_values decode_tuple(std::size_t idx,
                                        std::span<const std::size_t> cols,
                                        std::span<const std::size_t> levels);

// ---- Enumeration -----------------------------------------------------------

// Walks the tuples over `cols` in increasing tuple number (last column
// fastest, like an odometer), optionally restricted to a box: column i only
// takes symbols in `[lo[i], hi[i]]`. It tracks the current tuple's symbols
// and its number incrementally, so each step is O(1) amortized.
//
// Reusable: reset() reuses the object's storage, so a hot loop can hold one
// enumerator and reset it per column combination without allocating once
// its vectors have reached their working size.
//
//   tuple_enumerator e;
//   e.reset(cols, levels);
//   do { use(e.values(), e.index()); } while (e.next());
class tuple_enumerator {
   public:
    // All tuples over `cols`. `cols` must be non-empty.
    void reset(std::span<const std::size_t> cols, std::span<const std::size_t> levels);

    // The tuples over `cols` with symbol i in `[lo[i], hi[i]]`; `lo` and `hi`
    // have one entry per column and lo[i] <= hi[i] < levels[cols[i]].
    // `cols` must be non-empty.
    void reset(std::span<const std::size_t> cols,
               std::span<const std::size_t> levels,
               std::span<const std::size_t> lo,
               std::span<const std::size_t> hi);

    // The current tuple's symbols, one per column.
    [[nodiscard]] std::span<const std::size_t> values() const noexcept { return values_; }

    // The current tuple's number, as encode_tuple() would give it.
    [[nodiscard]] std::size_t index() const noexcept { return index_; }

    // Advances to the next tuple and returns true; or, after the last tuple,
    // returns false and wraps back to the first (so the enumerator is ready
    // to run again).
    [[nodiscard]] bool next() noexcept {
        for (std::size_t i = values_.size(); i-- > 0;) {
            if (values_[i] < hi_[i]) {
                ++values_[i];
                index_ += stride_[i];
                return true;
            }
            index_ -= (hi_[i] - lo_[i]) * stride_[i];
            values_[i] = lo_[i];
        }
        return false;
    }

   private:
    std::vector<std::size_t> values_;
    std::vector<std::size_t> lo_;
    std::vector<std::size_t> hi_;
    std::vector<std::size_t> stride_;  // tuple-number weight of one step in each column
    std::size_t index_ = 0;
};

}  // namespace covarray

#endif  // COVARRAY_TUPLE_HPP
