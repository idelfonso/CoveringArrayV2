#include <covarray/combination.hpp>

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

namespace {

using combo_t = std::vector<std::size_t>;

TEST(FirstCombination, IsTheIdentityPrefix) {
    EXPECT_EQ(covarray::first_combination(0), combo_t{});
    EXPECT_EQ(covarray::first_combination(1), (combo_t{0}));
    EXPECT_EQ(covarray::first_combination(4), (combo_t{0, 1, 2, 3}));
}

TEST(NextCombination, VisitsEveryCombinationInLexicographicOrder) {
    combo_t combo = covarray::first_combination(2);

    std::vector<combo_t> seen{combo};
    while (covarray::next_combination(combo, 4)) {
        seen.push_back(combo);
    }

    const std::vector<combo_t> expected{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    EXPECT_EQ(seen, expected);
}

TEST(NextCombination, CountsMatchTheBinomialCoefficient) {
    for (std::size_t n = 0; n <= 8; ++n) {
        for (std::size_t m = 0; m <= n; ++m) {
            combo_t combo = covarray::first_combination(m);
            std::size_t count = 1;
            while (covarray::next_combination(combo, n)) {
                ++count;
            }
            EXPECT_EQ(count, covarray::binomial(n, m)) << "C(" << n << ", " << m << ")";
        }
    }
}

TEST(NextCombination, TheFullSetAndTheEmptySetHaveNoSuccessor) {
    combo_t full{0, 1, 2};
    EXPECT_FALSE(covarray::next_combination(full, 3));

    combo_t empty;
    EXPECT_FALSE(covarray::next_combination(empty, 5));
}

TEST(Binomial, MatchesKnownValues) {
    EXPECT_EQ(covarray::binomial(0, 0), 1u);
    EXPECT_EQ(covarray::binomial(5, 0), 1u);
    EXPECT_EQ(covarray::binomial(5, 5), 1u);
    EXPECT_EQ(covarray::binomial(10, 3), 120u);
    EXPECT_EQ(covarray::binomial(10, 7), 120u);
    EXPECT_EQ(covarray::binomial(52, 5), 2598960u);
    EXPECT_EQ(covarray::binomial(60, 30), 118264581564861424u);
}

TEST(Binomial, IsZeroWhenRExceedsN) {
    EXPECT_EQ(covarray::binomial(3, 4), 0u);
    EXPECT_EQ(covarray::binomial(0, 1), 0u);
}

TEST(Binomial, ThrowsWhenTheValueDoesNotFit) {
    // C(70, 35) = 112186277816662845432 > 2^64.
    EXPECT_THROW((void)covarray::binomial(70, 35), std::overflow_error);
    EXPECT_NO_THROW((void)covarray::binomial(66, 33));  // 7219428434016265740 fits
}

TEST(BinomialAtLeast, AgreesWithBinomialWhereThatFits) {
    for (std::size_t n = 0; n <= 12; ++n) {
        for (std::size_t r = 0; r <= n + 1; ++r) {
            const std::size_t exact = covarray::binomial(n, r);
            for (const std::size_t threshold : {std::size_t{0}, exact, exact + 1, exact == 0 ? 0 : exact - 1}) {
                EXPECT_EQ(covarray::binomial_at_least(n, r, threshold), exact >= threshold)
                    << "C(" << n << ", " << r << ") >= " << threshold;
            }
        }
    }
}

TEST(BinomialAtLeast, NeverOverflowsEvenForHugeValues) {
    // C(200, 100) is astronomically above any size_t; the answer is simply yes.
    EXPECT_TRUE(covarray::binomial_at_least(200, 100, std::numeric_limits<std::size_t>::max()));
    EXPECT_FALSE(covarray::binomial_at_least(5, 2, 11));
}

TEST(CombinationRanker, RankIsThePositionInColexOrder) {
    for (std::size_t n = 0; n <= 7; ++n) {
        for (std::size_t m = 0; m <= n; ++m) {
            const covarray::combination_ranker ranker(n, m);
            EXPECT_EQ(ranker.count(), covarray::binomial(n, m));
            EXPECT_EQ(ranker.size(), m);
            EXPECT_EQ(ranker.universe_size(), n);

            std::size_t expected_rank = 0;
            ranker.for_each([&](const combo_t& combo, std::size_t rank) {
                EXPECT_EQ(rank, expected_rank);
                EXPECT_EQ(ranker.rank(combo), expected_rank) << "n=" << n << " m=" << m;
                ++expected_rank;
            });
            EXPECT_EQ(expected_rank, ranker.count());
        }
    }
}

TEST(CombinationRanker, EnumeratesInColexNotLexOrder) {
    // C(4, 2) in colex order: compare the largest element first.
    const covarray::combination_ranker ranker(4, 2);
    std::vector<combo_t> seen;
    ranker.for_each([&](const combo_t& combo, std::size_t) { seen.push_back(combo); });

    const std::vector<combo_t> expected{{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {2, 3}};
    EXPECT_EQ(seen, expected);
}

TEST(CombinationRanker, NextStopsAfterTheLastCombination) {
    const covarray::combination_ranker ranker(5, 3);
    combo_t combo{2, 3, 4};  // the colex-last combination
    EXPECT_FALSE(ranker.next(combo));
    EXPECT_EQ(ranker.rank(combo_t{2, 3, 4}), ranker.count() - 1);
}

TEST(CombinationRanker, EmptyCombinationsAreASingleton) {
    const covarray::combination_ranker ranker(5, 0);
    EXPECT_EQ(ranker.count(), 1u);
    std::size_t calls = 0;
    ranker.for_each([&](const combo_t& combo, std::size_t rank) {
        EXPECT_TRUE(combo.empty());
        EXPECT_EQ(rank, 0u);
        ++calls;
    });
    EXPECT_EQ(calls, 1u);
}

TEST(CombinationRanker, RejectsCombinationsLargerThanTheUniverse) {
    EXPECT_THROW(covarray::combination_ranker(3, 4), std::invalid_argument);
}

TEST(CombinationRanker, ThrowsWhenATableEntryOverflows) {
    EXPECT_THROW(covarray::combination_ranker(90, 45), std::overflow_error);
    EXPECT_NO_THROW(covarray::combination_ranker(90, 3));
}

}  // namespace
