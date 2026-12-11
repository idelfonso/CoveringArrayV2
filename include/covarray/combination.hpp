// Combinations: enumerating them, counting them, and numbering them.
//
// Shared by coverage checking (every t-subset of columns), the
// Kleitman-Spencer construction (size-m subsets of rows, and the binomial
// coefficients that size it) and the DDA (every t-subset of columns, indexed
// by a dense rank).
//
// A *combination* of m out of a universe of n is a vector of m strictly
// increasing indices in [0, n).
#ifndef COVARRAY_COMBINATION_HPP
#define COVARRAY_COMBINATION_HPP

#include <cstddef>
#include <numeric>
#include <vector>

namespace covarray {

// ---- Lexicographic enumeration ---------------------------------------------

// The first combination of m in lexicographic order: `{0, 1, ..., m - 1}`.
[[nodiscard]] inline std::vector<std::size_t> first_combination(std::size_t m) {
    std::vector<std::size_t> combo(m);
    std::iota(combo.begin(), combo.end(), std::size_t{0});
    return combo;
}

// Advances `combo` (m strictly increasing indices into [0, universe_size)) to
// the next combination in lexicographic order; returns false once there is
// none, leaving `combo` unspecified.
//
// Start from first_combination(m) to visit all C(universe_size, m)
// combinations. An empty `combo` is the single empty combination, so the
// first call returns false. `combo` must be a valid combination of the
// universe on entry (in particular m <= universe_size).
[[nodiscard]] inline bool next_combination(std::vector<std::size_t>& combo,
                                           std::size_t universe_size) {
    const std::size_t m = combo.size();
    std::size_t i = m;
    while (i > 0) {
        --i;
        if (combo[i] < universe_size - m + i) {
            ++combo[i];
            for (std::size_t j = i + 1; j < m; ++j) {
                combo[j] = combo[j - 1] + 1;
            }
            return true;
        }
    }
    return false;
}

// ---- Binomial coefficients -------------------------------------------------

// The exact value of C(n, r); 0 when r > n.
// Throws std::overflow_error if it does not fit in std::size_t.
[[nodiscard]] std::size_t binomial(std::size_t n, std::size_t r);

// True iff C(n, r) >= threshold, computed incrementally and stopped the
// moment that is established, without ever needing the full value of
// C(n, r) -- which, for r <= n / 2, is reached by a strictly increasing
// sequence, so stopping early is safe. Never overflows, so unlike binomial()
// it is usable to search for the first n whose C(n, r) reaches a huge
// threshold. (For r > n / 2 it uses r = n - r.)
[[nodiscard]] bool binomial_at_least(std::size_t n, std::size_t r, std::size_t threshold);

// ---- Colexicographic ranking -----------------------------------------------

// A dense numbering of the C(n, m) combinations of m out of n, in
// *colexicographic* order: combinations are compared by their largest
// element first, then the next largest, and so on. Its two defining
// properties are that rank() is the position next() visits a combination in
// (so the sequence from first_combination(m) through next() visits ranks
// 0, 1, 2, ...), and that rank() is a plain sum of table lookups,
//
//     rank(c) = sum over i of C(c[i], i + 1),
//
// so it is cheap enough for inner loops -- which is why it is used here
// instead of lexicographic order, whose rank needs a harder formula.
//
// Construction builds the Pascal-triangle table behind rank() once.
class combination_ranker {
   public:
    // Throws std::invalid_argument if m > universe_size.
    // Throws std::overflow_error if some C(i, j) the table needs (i <=
    // universe_size, j <= m) does not fit in std::size_t.
    combination_ranker(std::size_t universe_size, std::size_t m);

    [[nodiscard]] std::size_t universe_size() const noexcept { return n_; }

    // The combination size m.
    [[nodiscard]] std::size_t size() const noexcept { return m_; }

    // C(universe_size, m): how many combinations there are.
    [[nodiscard]] std::size_t count() const noexcept { return table_[(n_ * (m_ + 1)) + m_]; }

    // The colex rank of `combo`, in [0, count()). `combo` must be a valid
    // combination of this universe and size.
    [[nodiscard]] std::size_t rank(const std::vector<std::size_t>& combo) const noexcept {
        std::size_t rank = 0;
        for (std::size_t i = 0; i < m_; ++i) {
            rank += table_[(combo[i] * (m_ + 1)) + i + 1];
        }
        return rank;
    }

    // Advances `combo` to the next combination in colex order; returns false
    // once there is none, leaving `combo` unspecified.
    [[nodiscard]] bool next(std::vector<std::size_t>& combo) const noexcept {
        for (std::size_t i = 0; i < m_; ++i) {
            const std::size_t limit = (i + 1 < m_) ? combo[i + 1] : n_;
            if (combo[i] + 1 < limit) {
                ++combo[i];
                for (std::size_t j = 0; j < i; ++j) {
                    combo[j] = j;
                }
                return true;
            }
        }
        return false;
    }

    // Calls fn(combo, rank) for every combination, in colex order (so `rank`
    // runs 0, 1, 2, ...).
    template <typename F>
    void for_each(F&& fn) const {
        std::vector<std::size_t> combo = first_combination(m_);
        std::size_t rank = 0;
        do {
            fn(combo, rank++);
        } while (next(combo));
    }

   private:
    std::size_t n_;
    std::size_t m_;
    std::vector<std::size_t> table_;  // table_[i * (m + 1) + j] = C(i, j)
};

}  // namespace covarray

#endif  // COVARRAY_COMBINATION_HPP
