#include <covarray/array.hpp>
#include <covarray/tuple.hpp>

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

namespace {

using idx_t = std::vector<std::size_t>;

TEST(TupleSpace, IsTheProductOfTheColumnsOrders) {
    const idx_t levels{2, 3, 4, 5};
    EXPECT_EQ(covarray::tuple_space(idx_t{0, 2}, levels), 8u);
    EXPECT_EQ(covarray::tuple_space(idx_t{1, 2, 3}, levels), 60u);
    EXPECT_EQ(covarray::tuple_space(idx_t{}, levels), 1u);
}

TEST(TupleSpace, ThrowsOnOverflow) {
    const idx_t levels(20, 255);
    EXPECT_THROW((void)covarray::tuple_space(idx_t(20, 0), levels), std::overflow_error);
}

TEST(MaxTupleSpace, IsTheProductOfTheTLargestOrders) {
    EXPECT_EQ(covarray::max_tuple_space(idx_t{2, 5, 3, 4}, 2), 20u);
    EXPECT_EQ(covarray::max_tuple_space(idx_t{2, 5, 3, 4}, 4), 120u);
    EXPECT_EQ(covarray::max_tuple_space(idx_t{3, 3, 3}, 2), 9u);
    EXPECT_EQ(covarray::max_tuple_space(idx_t{3, 3, 3}, 0), 1u);
    EXPECT_THROW((void)covarray::max_tuple_space(idx_t(30, 255), 30), std::overflow_error);
}

TEST(InteractionCount, IsTheElementarySymmetricPolynomial) {
    // levels {2, 3, 4}: degree 1 = 9, degree 2 = 2*3 + 2*4 + 3*4 = 26, degree 3 = 24.
    const idx_t levels{2, 3, 4};
    EXPECT_EQ(covarray::interaction_count(levels, 0), 1u);
    EXPECT_EQ(covarray::interaction_count(levels, 1), 9u);
    EXPECT_EQ(covarray::interaction_count(levels, 2), 26u);
    EXPECT_EQ(covarray::interaction_count(levels, 3), 24u);
}

TEST(InteractionCount, UniformIsBinomialTimesPower) {
    // C(6, 3) * 2^3 = 160.
    EXPECT_EQ(covarray::interaction_count(idx_t(6, 2), 3), 160u);
    EXPECT_THROW((void)covarray::interaction_count(idx_t(60, 255), 30), std::overflow_error);
}

TEST(EncodeTuple, UsesMixedRadixWithTheFirstColumnMostSignificant) {
    // Over columns {0, 2} of levels {2, 3, 4}: radix (2, 4), so (1, 3) -> 1*4 + 3 = 7.
    const idx_t levels{2, 3, 4};
    const idx_t cols{0, 2};
    const std::vector<covarray::symbol_type> values{1, 3};
    EXPECT_EQ(covarray::encode_tuple(values, cols, levels), 7u);
}

TEST(EncodeTuple, UniformIsPlainBaseV) {
    const idx_t levels(3, 5);
    const idx_t cols{0, 1, 2};
    EXPECT_EQ(covarray::encode_tuple(std::vector<covarray::symbol_type>{1, 2, 3}, cols, levels),
              1u * 25 + 2 * 5 + 3);
}

TEST(EncodeProjection, MatchesGatheringTheSymbolsFirst) {
    const idx_t levels{2, 3, 4, 5};
    const std::vector<covarray::symbol_type> row{1, 2, 3, 4};
    const idx_t cols{1, 3};
    EXPECT_EQ(covarray::encode_projection(row, cols, levels),
              covarray::encode_tuple(std::vector<covarray::symbol_type>{2, 4}, cols, levels));
}

TEST(DecodeTuple, InvertsEncodeForEveryTuple) {
    const idx_t levels{2, 3, 4};
    const idx_t cols{0, 1, 2};
    for (std::size_t idx = 0; idx < covarray::tuple_space(cols, levels); ++idx) {
        const covarray::tuple_values values = covarray::decode_tuple(idx, cols, levels);
        EXPECT_EQ(covarray::encode_tuple(values, cols, levels), idx);
    }
    EXPECT_EQ(covarray::decode_tuple(7, idx_t{0, 2}, levels), (covarray::tuple_values{1, 3}));
}

TEST(TupleEnumerator, WalksEveryTupleInIncreasingNumber) {
    const idx_t levels{2, 3, 4};
    const idx_t cols{0, 2};
    covarray::tuple_enumerator e;
    e.reset(cols, levels);

    std::size_t expected = 0;
    do {
        EXPECT_EQ(e.index(), expected);
        const auto values = e.values();
        ASSERT_EQ(values.size(), 2u);
        const std::vector<covarray::symbol_type> as_symbols{static_cast<covarray::symbol_type>(values[0]),
                                                            static_cast<covarray::symbol_type>(values[1])};
        EXPECT_EQ(covarray::encode_tuple(as_symbols, cols, levels), e.index());
        ++expected;
    } while (e.next());
    EXPECT_EQ(expected, 8u);
}

TEST(TupleEnumerator, WrapsBackToTheFirstTupleAfterTheLast) {
    const idx_t levels{2, 3};
    covarray::tuple_enumerator e;
    e.reset(idx_t{0, 1}, levels);
    std::size_t steps = 0;
    while (e.next()) {
        ++steps;
    }
    EXPECT_EQ(steps, 5u);  // 6 tuples -> 5 advances
    EXPECT_EQ(e.index(), 0u);
    EXPECT_EQ(e.values()[0], 0u);
    EXPECT_EQ(e.values()[1], 0u);
}

TEST(TupleEnumerator, RestrictedBoxVisitsOnlyItsTuplesWithTheFullRadixNumbers) {
    // levels {3, 4, 2}: fix column 1 to symbol 2 and let columns 0 and 2 range freely.
    const idx_t levels{3, 4, 2};
    const idx_t cols{0, 1, 2};
    const idx_t lo{0, 2, 0};
    const idx_t hi{2, 2, 1};

    covarray::tuple_enumerator e;
    e.reset(cols, levels, lo, hi);

    std::vector<std::size_t> indices;
    do {
        EXPECT_EQ(e.values()[1], 2u);
        indices.push_back(e.index());
    } while (e.next());

    // (a, 2, c) -> a * 8 + 2 * 2 + c, for a in 0..2, c in 0..1.
    const std::vector<std::size_t> expected{4, 5, 12, 13, 20, 21};
    EXPECT_EQ(indices, expected);
}

TEST(TupleEnumerator, IsReusableAcrossDifferentColumnSets) {
    const idx_t levels{2, 3, 4};
    covarray::tuple_enumerator e;

    e.reset(idx_t{0, 1, 2}, levels);
    std::size_t first = 0;
    do {
        ++first;
    } while (e.next());
    EXPECT_EQ(first, 24u);

    e.reset(idx_t{1}, levels);
    std::size_t second = 0;
    do {
        ++second;
    } while (e.next());
    EXPECT_EQ(second, 3u);
}

}  // namespace
