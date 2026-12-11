#include <covarray/array.hpp>
#include <covarray/coverage.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

namespace {

// CA(4; 2, 3, 2): every pair of the 3 columns covers all 4 binary tuples.
covarray::array binary_ca_2_3_2() {
    covarray::array a(4, 3, 2, 2);
    const covarray::symbol_type rows[4][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {1, 0, 1},
        {1, 1, 0},
    };
    for (std::size_t r = 0; r < 4; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }
    return a;
}

TEST(coverage, ValidArrayPasses) {
    const covarray::array a = binary_ca_2_3_2();
    const covarray::verify_result result = covarray::verify_fast(a);
    EXPECT_TRUE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 3u);  // C(3, 2)
    EXPECT_EQ(result.combinations_with_missing, 0u);
    EXPECT_EQ(result.missing_tuples_total, 0u);
    EXPECT_TRUE(result.missing.empty());
}

TEST(coverage, DefaultModeHaltsAtTheFirstDeficientCombination) {
    // Drop the last row of the valid array: columns (0, 1) lose tuple (1, 1).
    covarray::array a(3, 3, 2, 2);
    const covarray::symbol_type rows[3][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {1, 0, 1},
    };
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }

    const covarray::verify_result result = covarray::verify_fast(a);
    EXPECT_FALSE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 1u);  // halted after the first combo
    EXPECT_EQ(result.combinations_with_missing, 1u);
    EXPECT_GT(result.missing_tuples_total, 0u);
    EXPECT_TRUE(result.missing.empty());  // collect_missing defaults to false
}

TEST(coverage, AllColumnsScansEveryCombinationAndAccumulates) {
    covarray::array a(3, 3, 2, 2);
    const covarray::symbol_type rows[3][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {1, 0, 1},
    };
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }

    covarray::verify_options options;
    options.check_all_combinations = true;
    const covarray::verify_result result = covarray::verify_fast(a, options);

    EXPECT_FALSE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 3u);  // every C(3, 2), not just the first failure
    EXPECT_GE(result.combinations_with_missing, 1u);
    EXPECT_GT(result.missing_tuples_total, 0u);
}

TEST(coverage, CollectMissingRecordsColumnsAndTuples) {
    covarray::array a(3, 3, 2, 2);
    const covarray::symbol_type rows[3][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {1, 0, 1},
    };
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }

    covarray::verify_options options;
    options.collect_missing = true;
    const covarray::verify_result result = covarray::verify_fast(a, options);

    ASSERT_FALSE(result.missing.empty());
    const covarray::missing_combination& combo = result.missing.front();
    const std::vector<std::size_t> expected_columns{0, 1};
    EXPECT_EQ(combo.columns, expected_columns);
    ASSERT_EQ(combo.tuples.size(), 1u);
    const covarray::tuple_values expected_tuple{1, 1};
    EXPECT_EQ(combo.tuples.front(), expected_tuple);
}

TEST(coverage, WildcardRowIsIgnored) {
    // Two rows, v = 2: row 0 has a wildcard and so covers nothing; row 1 only
    // covers (0, 0). The pair (1, 1) is never covered by either row.
    covarray::array a(2, 2, 2, 2);
    a(0, 0) = a.wildcard(0);
    a(0, 1) = a.wildcard(1);
    a(1, 0) = 0;
    a(1, 1) = 0;

    const covarray::verify_result result = covarray::verify_fast(a);
    EXPECT_FALSE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 1u);
    EXPECT_EQ(result.missing_tuples_total, 3u);
}

TEST(coverage, TupleSpaceOverflowThrows) {
    // 255^30 does not fit in 64-bit std::size_t.
    const covarray::array a(1, 30, 255, 30);
    EXPECT_THROW((void)covarray::verify_fast(a), std::overflow_error);
}

TEST(coverage, InvalidSymbolThrows) {
    // operator() is unchecked, so this is the one way to get a value
    // outside [0, v] into an array without going through read_array().
    covarray::array a(2, 2, 2, 2);
    a(0, 0) = 5;  // out of range: v = 2, so valid symbols are 0, 1, 2 (wildcard).
    EXPECT_THROW((void)covarray::verify_fast(a), std::invalid_argument);
}

TEST(coverage, TrivialStrengthZeroAlwaysPasses) {
    const covarray::array a(0, 4, 3, 0);
    const covarray::verify_result result = covarray::verify_fast(a);
    EXPECT_TRUE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 0u);
}

TEST(Summarize, ReportsCountsWithNoLocation) {
    covarray::verify_result result;
    result.combinations_checked = 10;
    result.combinations_with_missing = 2;
    result.missing_tuples_total = 5;

    const std::string summary = covarray::summarize(result);
    EXPECT_NE(summary.find('2'), std::string::npos);
    EXPECT_NE(summary.find("10"), std::string::npos);
    EXPECT_NE(summary.find('5'), std::string::npos);
    // No column index or tuple value is named.
    EXPECT_EQ(summary.find("column 0"), std::string::npos);
    EXPECT_EQ(summary.find("tuple ("), std::string::npos);
}

// MCA(6; 2, 2^2 3^1): the columns in the order {2, 2, 3}. Row i is
// (a, b, c); every pair of columns covers all of its 4 / 6 / 6 tuples.
covarray::array mixed_ca_2_2_3() {
    covarray::array a(6, std::vector<std::size_t>{2, 2, 3}, 2);
    const covarray::symbol_type rows[6][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {0, 0, 2},
        {1, 1, 0},
        {1, 0, 1},
        {1, 1, 2},
    };
    for (std::size_t r = 0; r < 6; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }
    return a;
}

TEST(MixedCoverage, AcceptsAValidMixedLevelArray) {
    const covarray::verify_result result = covarray::verify_fast(mixed_ca_2_2_3());
    EXPECT_TRUE(result.is_covering_array);
    EXPECT_EQ(result.combinations_checked, 3u);
}

TEST(MixedCoverage, ColumnOrderDoesNotMatterToTheCheck) {
    // Same array with the columns permuted to (a, c, b): orders {2, 3, 2}, so
    // the mixed-radix encoding runs over a different radix sequence.
    const covarray::array src = mixed_ca_2_2_3();
    covarray::array a(6, std::vector<std::size_t>{2, 3, 2}, 2);
    for (std::size_t r = 0; r < 6; ++r) {
        a(r, 0) = src(r, 0);
        a(r, 1) = src(r, 2);
        a(r, 2) = src(r, 1);
    }
    EXPECT_TRUE(covarray::verify_fast(a).is_covering_array);
}

TEST(MixedCoverage, ReportsTheMissingTupleInTheRightRadix) {
    // Orders {2, 3}: dropping row (1, 2) leaves exactly that tuple missing.
    covarray::array a(5, std::vector<std::size_t>{2, 3}, 2);
    const covarray::symbol_type rows[5][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 1}};
    for (std::size_t r = 0; r < 5; ++r) {
        a(r, 0) = rows[r][0];
        a(r, 1) = rows[r][1];
    }

    covarray::verify_options options;
    options.collect_missing = true;
    const covarray::verify_result result = covarray::verify_fast(a, options);
    EXPECT_FALSE(result.is_covering_array);
    EXPECT_EQ(result.missing_tuples_total, 1u);
    ASSERT_EQ(result.missing.size(), 1u);
    ASSERT_EQ(result.missing.front().tuples.size(), 1u);
    const covarray::tuple_values expected{1, 2};
    EXPECT_EQ(result.missing.front().tuples.front(), expected);
}

TEST(MixedCoverage, EachColumnHasItsOwnWildcard) {
    // Orders {2, 3}: symbol 2 is a wildcard in column 0 but a real symbol in
    // column 1, and 3 is the wildcard in column 1.
    covarray::array a(7, std::vector<std::size_t>{2, 3}, 2);
    const covarray::symbol_type rows[7][2] = {
        {0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 1}, {1, 2},
        {2, 3},  // wildcard in both columns: covers nothing, but is a legal row
    };
    for (std::size_t r = 0; r < 7; ++r) {
        a(r, 0) = rows[r][0];
        a(r, 1) = rows[r][1];
    }
    EXPECT_TRUE(covarray::verify_fast(a).is_covering_array);

    // Replacing (1, 2) by a column-1 wildcard must now leave it missing.
    a(5, 1) = a.wildcard(1);
    EXPECT_FALSE(covarray::verify_fast(a).is_covering_array);
}

TEST(MixedCoverage, SymbolAboveItsOwnColumnsOrderThrows) {
    covarray::array a(1, std::vector<std::size_t>{2, 3}, 2);
    a(0, 0) = 3;  // legal in column 1, not in column 0
    EXPECT_THROW((void)covarray::verify_fast(a), std::invalid_argument);
}

TEST(MixedCoverage, OverflowIsJudgedOnTheLargestColumnsOnly) {
    // 30 columns of order 255 and strength 30 overflows, as in the uniform case.
    const covarray::array big(1, std::vector<std::size_t>(30, 255), 30);
    EXPECT_THROW((void)covarray::verify_fast(big), std::overflow_error);

    // Many order-255 columns but strength 2: the bound is 255^2, no overflow.
    const covarray::array wide(1, std::vector<std::size_t>(30, 255), 2);
    EXPECT_NO_THROW((void)covarray::verify_fast(wide));
}

TEST(MissingReportFilename, MixedLevelUsesTheGroupedOrders) {
    const covarray::array a(6, std::vector<std::size_t>{2, 2, 3}, 2);
    EXPECT_EQ(covarray::missing_report_filename(a), "N6k3v2^2_3^1t2.missing");
}

TEST(MissingReportFilename, MatchesTheProjectsHeaderFormat) {
    const covarray::array a(3886, 12, 6, 4);
    EXPECT_EQ(covarray::missing_report_filename(a), "N3886k12v6^12t4.missing");
}

TEST(WriteMissing, ProducesOneBlockPerDeficientCombination) {
    covarray::array a(3, 3, 2, 2);
    const covarray::symbol_type rows[3][3] = {
        {0, 0, 0},
        {0, 1, 1},
        {1, 0, 1},
    };
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = rows[r][c];
        }
    }

    covarray::verify_options options;
    options.check_all_combinations = true;
    options.collect_missing = true;
    const covarray::verify_result result = covarray::verify_fast(a, options);

    const std::string path = "test_write_missing_output.missing";
    covarray::write_missing(path, a, result);

    std::ifstream in(path);
    ASSERT_TRUE(in.is_open());
    std::ostringstream contents;
    contents << in.rdbuf();
    in.close();
    std::remove(path.c_str());

    const std::string text = contents.str();
    EXPECT_NE(text.find("columns 1 2 : 1 missing"), std::string::npos);
    EXPECT_NE(text.find("1 1"), std::string::npos);
    EXPECT_NE(text.find("# total:"), std::string::npos);
}

}  // namespace
