// The Deterministic Density Algorithm (DDA) for covering array construction,
// after Colbourn, Cohen and Turban, "A Deterministic Density Algorithm for
// Pairwise Interaction Coverage" (IASTED 2004), generalized to strength t.
//
// Overall shape (one-row-at-a-time greedy): start with no rows; while some
// t-way interaction is uncovered, build one more row and mark everything it
// covers. An *interaction* is a choice of t columns ("factors") together with
// a symbol ("level") for each.
//
// Building a row -- the paper's section 5, for t = 2:
//
//   Columns are *fixed* to a symbol one at a time; the rest are *free*.
//   For each pair of columns (i, j) the paper defines a local density
//   delta_ij from the uncovered pairs that are still consistent with the
//   columns already fixed:
//
//     - Let v_max be the largest order of any column.
//     - For a symbol a of column i, take the number of uncovered pairs
//       involving a and a symbol of column j, divided by v_max (or by 1 if
//       column j is already fixed).
//     - Sum that over the symbols a of column i (just the one symbol if i is
//       fixed), divide by v_max (or by 1 if i is fixed), and raise the result
//       to the *inflation factor* c. The paper settles on c = 2 ("squaring
//       the previous contributions gave a useful improvement").
//
//   The v_max normalization makes every uncovered pair worth the same
//   regardless of its columns' orders, so columns with many symbols, whose
//   pairs are the hardest to cover, are not under-weighted in mixed-level
//   arrays. The inflation makes a pair worth more when it belongs to a column
//   pair with many uncovered pairs left, steering the row toward them.
//
//   The *factor density* of column i is delta_i = the sum of delta_ij over
//   all other columns j. Then, repeatedly:
//     1. Fix the free column with the largest factor density.
//     2. Give it the symbol whose resulting factor density is largest (the
//        paper's "value yielding the largest increase in density").
//   Both choices break ties by taking the *first* -- the lowest column index
//   and the lowest symbol -- as in the paper's Figure 1 walkthrough. When
//   every column is fixed the row is complete.
//
// Strength t. The paper is pairwise; the natural reading for strength t,
// used here, replaces "pair of columns" by "t-subset S of columns":
//
//     delta_S = ( r_S / v_max^(free(S)) )^c
//
// where r_S is the number of uncovered tuples on S that agree with the fixed
// columns and free(S) is how many of S's columns are still free. For t = 2
// this is exactly the paper's local density above (check: both free gives
// r / v_max^2; one fixed gives r_{a,j} / v_max; both fixed gives 0 or 1).
// The factor density of column i is then the sum of delta_S over the
// t-subsets S containing i. The paper does not define the t > 2 case; this
// is a generalization and the one place the implementation goes beyond it.
//
// Guarantee. With the inflation factor c = 1 the density never decreases as
// columns are fixed (the best symbol is at least the average over symbols,
// and v_max is at least every column's order), so a finished row covers at
// least ceil(u / v_max^t) of the u uncovered interactions, which bounds the
// final size (the discrete Stein-Lovasz-Johnson bound). With c > 1 convexity
// keeps the density from decreasing as well, but its starting value is
// smaller than u / v_max^t, so no such explicit bound follows; the paper only
// notes that the guarantee then changes "by a constant factor". c = 2 is the default because it is
// the setting the paper reports results for.
//
// "Deterministic" means exactly this: no randomness anywhere, so the same
// levels and strength always give the identical array. Two densities are
// treated as tied when they differ by less than a 1e-9 relative tolerance, so
// that floating-point rounding cannot make the choice depend on the order of
// additions.
//
// Cost: one "covered" bit per interaction (sum over t-subsets of columns of
// the product of their orders, i.e. C(k, t) * v^t when uniform), plus a table
// of per-subset symbol counts, the working storage of a row. Each row does
// O(k) fixings that each touch the t-subsets through one column.
#ifndef COVARRAY_DDA_HPP
#define COVARRAY_DDA_HPP

#include <covarray/array.hpp>

#include <cstddef>
#include <vector>

namespace covarray {

// Tuning of the density computation; the defaults are the paper's.
struct dda_options {
    // The inflation factor c (>= 1): local densities are raised to this
    // power. The paper uses 2; 1 gives the plain v_max-normalized density,
    // for which the size guarantee described above applies.
    double inflation = 2.0;
};

// Builds a mixed-level covering array of strength `t` with the DDA, where
// `levels[c]` is column c's order.
//
// The result has no wildcards, `levels` as its column orders, and strength
// `t`; it is the same array for the same inputs on every run.
// Throws std::invalid_argument if the dimensions are not self-consistent
// (see check_dimensions()), including t > levels.size(), or if
// `options.inflation` is not a finite number >= 1.
// Throws std::overflow_error if the number of interactions does not fit in
// std::size_t; std::bad_alloc if it fits but the tables cannot be allocated.
// t == 0 (or no columns) needs no interactions covered and yields an array
// with no rows.
[[nodiscard]] array dda_construct(const std::vector<std::size_t>& levels,
                                  std::size_t t,
                                  const dda_options& options = {});

// Uniform convenience form: `k` columns, all of order `v`.
[[nodiscard]] array dda_construct(std::size_t k,
                                  std::size_t v,
                                  std::size_t t,
                                  const dda_options& options = {});

}  // namespace covarray

#endif  // COVARRAY_DDA_HPP
