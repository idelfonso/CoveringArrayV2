#include <covarray/array.hpp>
#include <covarray/coverage.hpp>
#include <covarray/dda.hpp>

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

namespace {

using levels_t = std::vector<std::size_t>;

// `v^m` groups in column order -> per-column orders.
levels_t groups(std::initializer_list<std::array<std::size_t, 2>> list) {
    levels_t levels;
    for (const auto& [v, m] : list) {
        levels.insert(levels.end(), m, v);
    }
    return levels;
}

void expect_valid_dda(const levels_t& levels,
                      std::size_t t,
                      const covarray::dda_options& options = {}) {
    const covarray::array a = covarray::dda_construct(levels, t, options);
    EXPECT_EQ(a.columns(), levels.size());
    EXPECT_EQ(a.strength(), t);
    for (std::size_t c = 0; c < levels.size(); ++c) {
        EXPECT_EQ(a.order(c), levels[c]);
    }
    EXPECT_FALSE(a.find_invalid_symbol().has_value());

    // No wildcards: DDA only ever places real symbols.
    for (std::size_t r = 0; r < a.rows(); ++r) {
        for (std::size_t c = 0; c < a.columns(); ++c) {
            EXPECT_LT(a(r, c), levels[c]) << "row " << r << ", column " << c;
        }
    }

    EXPECT_TRUE(covarray::verify_fast(a).is_covering_array);
}

TEST(Dda, BuildsValidUniformCoveringArrays) {
    for (const auto& [k, v, t] : std::vector<std::array<std::size_t, 3>>{{3, 2, 2},
                                                                         {4, 2, 2},
                                                                         {10, 2, 2},
                                                                         {7, 3, 2},
                                                                         {12, 3, 2},
                                                                         {5, 2, 3},
                                                                         {8, 2, 3},
                                                                         {6, 3, 3},
                                                                         {7, 2, 4},
                                                                         {6, 4, 3},
                                                                         {6, 2, 6}}) {
        SCOPED_TRACE(testing::Message() << "k=" << k << " v=" << v << " t=" << t);
        expect_valid_dda(levels_t(k, v), t);
    }
}

TEST(Dda, BuildsValidMixedLevelCoveringArrays) {
    expect_valid_dda({2, 3}, 2);
    expect_valid_dda({2, 2, 3}, 2);
    expect_valid_dda({3, 2, 2, 4, 2}, 2);
    expect_valid_dda({2, 3, 2, 3, 2}, 3);
    expect_valid_dda({5, 2, 2, 2, 3, 3}, 3);
    expect_valid_dda({2, 2, 2, 3, 3, 4}, 4);
    expect_valid_dda({1, 3, 2, 3}, 2);  // an order-1 column is legal and trivial
}

TEST(Dda, EveryInflationFactorGivesAValidArray) {
    for (const double c : {1.0, 1.5, 2.0, 3.0}) {
        SCOPED_TRACE(testing::Message() << "inflation=" << c);
        covarray::dda_options options;
        options.inflation = c;
        expect_valid_dda({3, 3, 2, 2, 4}, 2, options);
        expect_valid_dda({2, 3, 2, 3, 2}, 3, options);
    }
}

TEST(Dda, UniformOverloadMatchesTheLevelsOverload) {
    const covarray::array a = covarray::dda_construct(6, 3, 2);
    const covarray::array b = covarray::dda_construct(levels_t(6, 3), 2);
    ASSERT_EQ(a.rows(), b.rows());
    for (std::size_t r = 0; r < a.rows(); ++r) {
        for (std::size_t c = 0; c < a.columns(); ++c) {
            EXPECT_EQ(a(r, c), b(r, c));
        }
    }
}

TEST(Dda, IsDeterministic) {
    const levels_t levels{2, 3, 3, 2, 4};
    const covarray::array a = covarray::dda_construct(levels, 3);
    const covarray::array b = covarray::dda_construct(levels, 3);
    ASSERT_EQ(a.rows(), b.rows());
    for (std::size_t r = 0; r < a.rows(); ++r) {
        for (std::size_t c = 0; c < a.columns(); ++c) {
            EXPECT_EQ(a(r, c), b(r, c)) << "row " << r << ", column " << c;
        }
    }
}

TEST(Dda, FirstRowIsAllZerosByTheTieBreak) {
    // With nothing covered every symbol of a column has the same density, so
    // the lowest symbol wins every tie.
    const covarray::array a = covarray::dda_construct(levels_t{3, 2, 4, 3}, 2);
    for (std::size_t c = 0; c < a.columns(); ++c) {
        EXPECT_EQ(a(0, c), 0) << "column " << c;
    }
}

TEST(Dda, ReproducesThePapersFigureOneStep) {
    // Figure 1 of Colbourn, Cohen & Turban: MCA(N; 2, 4^1 2^1 3^1). After the
    // first test (0, 0, 0) the second test fixes the 4-level factor first (the
    // most levels, so the largest factor density) to a symbol other than 0
    // (the one with the most uncovered pairs; the first of the tied best is
    // 1), and then the 3-level factor to the *first* of the tied best symbols
    // -- local densities 1.25, 1.5, 1.5, so the middle symbol, "7" in the
    // paper's global numbering.
    const covarray::array a = covarray::dda_construct(levels_t{4, 2, 3}, 2);
    ASSERT_GE(a.rows(), 2u);
    EXPECT_EQ(a(0, 0), 0);
    EXPECT_EQ(a(0, 1), 0);
    EXPECT_EQ(a(0, 2), 0);
    EXPECT_EQ(a(1, 0), 1);
    EXPECT_EQ(a(1, 2), 1);
}

// The DDA column of the paper's Table 3 ("Comparison with Published Results"),
// strength 2, parameters written as v^m groups. The paper ran its own C
// implementation; the cases that this implementation reproduces exactly are
// asserted exactly, the rest are held to within the gap observed when this
// test was written (a regression guard, not a claim of equality).
struct table3_case {
    levels_t levels;
    std::size_t paper;      // the paper's DDA size
    std::size_t tolerance;  // 0 = this implementation matches the paper exactly
};

TEST(DdaTable3, MatchesThePublishedSizes) {
    const std::vector<table3_case> cases{
        {groups({{5, 1}, {3, 8}, {2, 2}}), 21, 0},
        {groups({{7, 1}, {6, 1}, {5, 1}, {4, 5}, {3, 8}, {2, 3}}), 43, 0},
        {groups({{5, 1}, {4, 4}, {3, 11}, {2, 5}}), 27, 0},
        {groups({{6, 1}, {5, 1}, {4, 6}, {3, 8}, {2, 3}}), 34, 2},
        {groups({{4, 15}, {3, 17}, {2, 29}}), 35, 0},
        {groups({{4, 1}, {3, 39}, {2, 35}}), 27, 0},
        {groups({{3, 13}}), 18, 1},
        {groups({{2, 100}}), 15, 0},
        {groups({{4, 40}}), 43, 0},
        {groups({{4, 100}}), 51, 1},
        {groups({{10, 20}}), 201, 2},
    };

    for (const table3_case& c : cases) {
        SCOPED_TRACE(testing::Message() << "k=" << c.levels.size() << " paper=" << c.paper);
        const covarray::array a = covarray::dda_construct(c.levels, 2);
        EXPECT_TRUE(covarray::verify_fast(a).is_covering_array);
        if (c.tolerance == 0) {
            EXPECT_EQ(a.rows(), c.paper);
        } else {
            EXPECT_GE(a.rows(), c.paper);
            EXPECT_LE(a.rows(), c.paper + c.tolerance);
        }
    }
}

TEST(Dda, WhenStrengthEqualsColumnsEveryRowIsNeeded) {
    // Each row covers exactly one interaction of the single column set, so
    // the array is the full factorial: prod v_c rows.
    EXPECT_EQ(covarray::dda_construct(levels_t(3, 3), 3).rows(), 27u);
    EXPECT_EQ(covarray::dda_construct(levels_t{2, 3, 4}, 3).rows(), 24u);
}

TEST(Dda, StrengthOneNeedsOnlyTheLargestOrderManyRows) {
    EXPECT_EQ(covarray::dda_construct(levels_t{2, 5, 3}, 1).rows(), 5u);
    EXPECT_TRUE(covarray::verify_fast(covarray::dda_construct(levels_t{2, 5, 3}, 1)).is_covering_array);
}

TEST(Dda, TwoColumnsGiveTheFullProduct) {
    EXPECT_EQ(covarray::dda_construct(levels_t{2, 3}, 2).rows(), 6u);
}

TEST(Dda, ZeroStrengthOrNoColumnsIsAnEmptyArray) {
    const covarray::array a = covarray::dda_construct(levels_t{2, 3, 4}, 0);
    EXPECT_EQ(a.rows(), 0u);
    EXPECT_EQ(a.columns(), 3u);
    EXPECT_EQ(covarray::dda_construct(levels_t{}, 0).rows(), 0u);
}

TEST(Dda, RejectsBadDimensionsAndOptions) {
    EXPECT_THROW((void)covarray::dda_construct(levels_t(3, 2), 4), std::invalid_argument);
    EXPECT_THROW((void)covarray::dda_construct(levels_t{2, 0, 2}, 2), std::invalid_argument);
    EXPECT_THROW((void)covarray::dda_construct(levels_t{2, 256}, 2), std::invalid_argument);
    EXPECT_THROW((void)covarray::dda_construct(3, 0, 2), std::invalid_argument);
    EXPECT_THROW((void)covarray::dda_construct(levels_t{}, 1), std::invalid_argument);

    covarray::dda_options bad;
    bad.inflation = 0.5;
    EXPECT_THROW((void)covarray::dda_construct(levels_t(3, 2), 2, bad), std::invalid_argument);
    bad.inflation = std::numeric_limits<double>::infinity();
    EXPECT_THROW((void)covarray::dda_construct(levels_t(3, 2), 2, bad), std::invalid_argument);
}

TEST(Dda, InteractionCountOverflowThrowsBeforeAllocating) {
    EXPECT_THROW((void)covarray::dda_construct(levels_t(60, 255), 30), std::overflow_error);
}

}  // namespace
