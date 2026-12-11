// `covarray_cli` — thin command-line front end over the library.
//
// Today this has five subcommands:
//
//   covarray_cli verify <file> [--all-columns] [--write-missing]
//   covarray_cli dda <t> <v^m>... [<outfile>] [--inflation <c>]
//   covarray_cli kleitman-spencer-rows <k>
//   covarray_cli kleitman-spencer-construct <k> [<outfile>]
//   covarray_cli kleitman-spencer-max-columns <n> [<outfile>]
//
// built on covarray::verify_fast(), covarray::dda_construct() and
// covarray/kleitman_spencer.hpp respectively. `--help` (or `-h`) and
// `--version` are a stable contract: given as the first argument, both always
// succeed and print to stdout, whatever follows. Running with no arguments at
// all prints the same usage text and also succeeds.
//
// `verify` checks that `<file>` (the project's `N k v^k t` text format, or
// `N k v1^m1 v2^m2 ... t` for a mixed-level array; see covarray/io.hpp) is a
// covering array, mixed-level or not:
//   - By default it halts at the first `C(k, t)` column combination missing
//     a tuple and reports that combination's columns plus one example
//     missing tuple — a witness, never a bare failure.
//   - `--all-columns` checks every combination instead and prints the
//     location-free summarize() count.
//   - `--write-missing` writes every deficient combination found (just the
//     one, in the default mode) to its canonical
//     `covarray::missing_report_filename()`:
//     `N<rows>k<columns>v<orders>t<strength>.missing`, where `<orders>` is
//     `v^k` for a uniform array and the `_`-joined `v^m` groups of the
//     columns' orders for a mixed-level one (`2^2_3^1`).
//
// One subtlety: `verify_options::collect_missing` is forced on whenever
// `--all-columns` is not given, even without `--write-missing` — the
// default mode holds at most one deficient combination, which is exactly
// what the witness message needs. Under `--all-columns` it is only turned
// on when `--write-missing` will actually consume it, since that list can
// be large.
//
// Exit status for verify: `0` if `<file>` is a covering array, `1` if it
// is not, `2` on a usage or parse error.
//
// `dda` is a thin wrapper over covarray::dda_construct(): it builds a
// (possibly mixed-level) covering array of strength `<t>` with the
// Deterministic Density Algorithm -- see include/covarray/dda.hpp. The
// column orders are given as `v^m` groups (m columns of order v), in column
// order, exactly as in the file format's header, optionally followed by the
// output file. `--inflation <c>` sets the density inflation factor (a number
// >= 1, default 2, the paper's) and may appear anywhere after `<t>`. The last
// argument is taken as `<outfile>` unless it contains `^`, in which case it is
// a `v^m` group (so an output name cannot contain `^`). Exit status: `0` on
// success, `2` on a usage or parse error (including a strength larger than
// the column count, and an inflation below 1).
//
// Output: every command that takes `[<outfile>]` writes the array to that
// file when it is given, with a one-line `covarray: wrote ...` status on
// stdout. Without it the array itself goes to stdout in the same text format
// and the status line goes to stderr instead, so stdout holds nothing but the
// array and can be piped or redirected.
//
// The three `kleitman-spencer-*` subcommands are thin wrappers over
// covarray::kleitman_spencer_optimal_rows(), covarray::kleitman_spencer_
// construct(), and covarray::kleitman_spencer_construct_max_columns()
// respectively -- see include/covarray/kleitman_spencer.hpp for what
// they compute and why it is exact (not heuristic) for this one
// parameter point, strength 2 over 2 symbols. Exit status: `0` on
// success, `2` on a usage or parse error (including the k < 2 / n < 4
// domain errors those functions themselves throw on).
#include <covarray/array.hpp>
#include <covarray/config.hpp>
#include <covarray/coverage.hpp>
#include <covarray/dda.hpp>
#include <covarray/io.hpp>
#include <covarray/kleitman_spencer.hpp>

#include <charconv>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace {

void print_usage(std::ostream& out) {
    out << "covarray " << COVARRAY_VERSION_STRING << " -- construct and verify covering arrays\n\n"
        << "Usage:\n"
        << "  covarray_cli verify <file> [--all-columns] [--write-missing]\n"
        << "  covarray_cli dda <t> <v^m>... [<outfile>] [--inflation <c>]\n"
        << "  covarray_cli kleitman-spencer-rows <k>\n"
        << "  covarray_cli kleitman-spencer-construct <k> [<outfile>]\n"
        << "  covarray_cli kleitman-spencer-max-columns <n> [<outfile>]\n"
        << "  covarray_cli --help | -h     (also what no arguments prints)\n"
        << "  covarray_cli --version\n\n"
        << "verify checks that <file> (the project's 'N k v^k t' text format, or\n"
        << "'N k v1^m1 v2^m2 ... t' for a mixed-level array) is a covering array.\n"
        << "Exit status: 0 if it is, 1 if it is not, 2 on a usage or parse error.\n\n"
        << "  --all-columns    check every C(k, t) column combination instead of\n"
        << "                   halting at the first one missing a tuple.\n"
        << "  --write-missing  write every deficient combination found to\n"
        << "                   N<rows>k<columns>v<orders>t<strength>.missing, where\n"
        << "                   <orders> is v^k (e.g. 2^3) or, for a mixed-level array,\n"
        << "                   its v^m groups joined by '_' (e.g. 2^2_3^1)\n\n"
        << "dda builds a covering array of strength <t> with the Deterministic Density\n"
        << "Algorithm (include/covarray/dda.hpp). The column orders are v^m groups --\n"
        << "m columns with v symbols each, in column order -- so '3^4 2^2' is 4\n"
        << "three-symbol columns then 2 binary ones. --inflation sets the density\n"
        << "inflation factor c >= 1 (default 2, the paper's setting); it may appear\n"
        << "anywhere after <t>. The last argument is <outfile> unless it contains '^'\n"
        << "(then it is a v^m group, so an output name cannot contain one).\n"
        << "Exit status: 0 on success, 2 on a usage or parse error.\n\n"
        << "dda and the kleitman-spencer-construct / -max-columns commands write the\n"
        << "array to [<outfile>]; when it is omitted the array is printed to standard\n"
        << "output (and the one-line status goes to standard error instead).\n\n"
        << "The three kleitman-spencer-* commands build exact, optimal CA(N; 2, k, 2)\n"
        << "covering arrays (strength 2, 2 symbols) -- see\n"
        << "include/covarray/kleitman_spencer.hpp. Exit status: 0 on success, 2 on a\n"
        << "usage or parse error.\n\n"
        << "  kleitman-spencer-rows <k>\n"
        << "      print the fewest rows any CA(N; 2, k, 2) can have.\n"
        << "  kleitman-spencer-construct <k> [<outfile>]\n"
        << "      write (or print) a CA(N; 2, k, 2) with that many rows.\n"
        << "  kleitman-spencer-max-columns <n> [<outfile>]\n"
        << "      write (or print) a CA(n; 2, k, 2) with the most columns any such array\n"
        << "      can have in n rows.\n";
}

// Parses `text` in full as a base-10 unsigned integer of type T; returns
// false (leaving `out` unspecified) on a partial, empty, or otherwise
// malformed parse, rather than silently accepting a numeric prefix.
template <typename T>
[[nodiscard]] bool parse_uint(std::string_view text, T& out) {
    const std::from_chars_result parsed = std::from_chars(text.data(), text.data() + text.size(), out);
    return parsed.ec == std::errc{} && parsed.ptr == (text.data() + text.size());
}

// Prints an exception from the library as one `covarray: ...` line on stderr.
// Library messages already name their origin -- either `covarray: ...` or
// `covarray::<module>: ...` -- so the prefix is only added to a message that
// lacks one, rather than printing `covarray: covarray: ...`.
void report_error(const std::exception& e) {
    const std::string_view message = e.what();
    if (!message.starts_with("covarray")) {
        std::cerr << "covarray: ";
    }
    std::cerr << message << '\n';
}

// Emits a constructed array: to `out_path` when one was given (the status
// line then goes to stdout), otherwise to stdout itself in the same text
// format (the status line then goes to stderr, so stdout is only the array and
// can be piped or redirected). Returns false after reporting an I/O error.
[[nodiscard]] bool emit_array(const covarray::array& a, std::optional<std::string_view> out_path,
                              const std::string& summary) {
    try {
        if (out_path) {
            covarray::write_array(std::filesystem::path(*out_path), a);
        } else {
            covarray::write_array(std::cout, a);
        }
    } catch (const std::exception& e) {
        report_error(e);
        return false;
    }
    if (out_path) {
        std::cout << "covarray: wrote " << *out_path << " -- " << summary << '\n';
    } else {
        std::cerr << "covarray: " << summary << '\n';
    }
    return true;
}

// Prints the columns and one example missing tuple from `combo` — the
// "uncovered tuple and witnessing columns" the project's verifiers are
// expected to report, never a bare failure.
void print_witness(std::ostream& out, const covarray::missing_combination& combo) {
    out << "  columns:";
    for (const std::size_t c : combo.columns) {
        out << ' ' << c;
    }
    out << " -- " << combo.tuples.size() << " tuple(s) not covered, e.g.:";
    for (const covarray::symbol_type s : combo.tuples.front()) {
        out << ' ' << static_cast<unsigned>(s);
    }
    out << '\n';
}

int run_verify(std::span<const std::string_view> args) {
    bool all_columns = false;
    bool write_missing = false;
    std::string_view path;
    bool has_path = false;

    for (const std::string_view arg : args) {
        if (arg == "--all-columns") {
            all_columns = true;
        } else if (arg == "--write-missing") {
            write_missing = true;
        } else if (!has_path) {
            path = arg;
            has_path = true;
        } else {
            std::cerr << "covarray: unrecognized argument '" << arg << "'\n";
            return 2;
        }
    }

    if (!has_path) {
        std::cerr << "covarray: verify needs a file argument\n";
        return 2;
    }

    covarray::array a;
    try {
        a = covarray::read_array(std::filesystem::path(path));
    } catch (const std::exception& e) {
        report_error(e);
        return 2;
    }

    covarray::verify_options options;
    options.check_all_combinations = all_columns;
    // In the default (halt-at-first-failure) mode there is at most one
    // deficient combination to hold onto, and reporting it is the whole
    // point. Under --all-columns the list can be large, so it is only
    // collected when --write-missing will actually use it.
    options.collect_missing = write_missing || !all_columns;

    const covarray::verify_result result = covarray::verify_fast(a, options);

    std::cout << std::string(path) << ": ";
    if (result.is_covering_array) {
        if (a.is_uniform()) {
            std::cout << "covering array CA(" << a.rows() << "; " << a.strength() << ", "
                      << a.columns() << ", " << a.order() << ")\n";
        } else {
            std::cout << "mixed-level covering array MCA(" << a.rows() << "; " << a.strength()
                      << ", " << covarray::levels_string(a) << ")\n";
        }
    } else if (all_columns) {
        std::cout << "NOT a covering array -- " << covarray::summarize(result) << '\n';
    } else {
        std::cout << "NOT a covering array\n";
        print_witness(std::cout, result.missing.front());
    }

    if (write_missing && !result.missing.empty()) {
        const std::string report_path = covarray::missing_report_filename(a);
        covarray::write_missing(report_path, a, result);
        std::cout << "covarray: wrote " << report_path << '\n';
    }

    return result.is_covering_array ? 0 : 1;
}

int run_dda(std::span<const std::string_view> args) {
    if (args.size() < 2) {
        std::cerr << "covarray: dda needs <t> and at least one <v^m> group\n";
        return 2;
    }
    std::size_t t = 0;
    if (!parse_uint(args[0], t)) {
        std::cerr << "covarray: invalid t value '" << args[0] << "'\n";
        return 2;
    }

    // Everything after <t> is either `--inflation <c>` or a positional: the
    // `<v^m>` groups, then optionally <outfile>.
    covarray::dda_options options;
    std::vector<std::string_view> positionals;
    const std::span<const std::string_view> rest = args.subspan(1);
    for (std::size_t i = 0; i < rest.size(); ++i) {
        if (rest[i] != "--inflation") {
            positionals.push_back(rest[i]);
            continue;
        }
        const std::string_view value = (i + 1 < rest.size()) ? rest[i + 1] : std::string_view{};
        const std::from_chars_result parsed =
            std::from_chars(value.data(), value.data() + value.size(), options.inflation);
        if (value.empty() || parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size()) {
            std::cerr << "covarray: --inflation needs a number\n";
            return 2;
        }
        ++i;
    }
    // <outfile> is the last positional unless that one is a `v^m` group, which
    // is told apart by its `^` (so an output name cannot contain one).
    std::optional<std::string_view> out_path;
    if (!positionals.empty() && positionals.back().find('^') == std::string_view::npos) {
        out_path = positionals.back();
        positionals.pop_back();
    }
    if (positionals.empty()) {
        std::cerr << "covarray: dda needs <t> and at least one <v^m> group\n";
        return 2;
    }

    std::vector<std::size_t> levels;
    for (const std::string_view group : positionals) {
        const std::size_t caret = group.find('^');
        std::size_t v = 0;
        std::size_t m = 0;
        if (caret == std::string_view::npos || !parse_uint(group.substr(0, caret), v) ||
            !parse_uint(group.substr(caret + 1), m)) {
            std::cerr << "covarray: invalid order group '" << group << "' (expected v^m)\n";
            return 2;
        }
        if (m > covarray::max_order * 1'000'000) {  // reject absurd column counts before allocating
            std::cerr << "covarray: too many columns in '" << group << "'\n";
            return 2;
        }
        levels.insert(levels.end(), m, v);
    }

    covarray::array result;
    try {
        result = covarray::dda_construct(levels, t, options);
    } catch (const std::exception& e) {
        report_error(e);
        return 2;
    }

    const std::string summary = std::to_string(result.rows()) + " rows, strength " + std::to_string(t) +
                                ", orders " + covarray::levels_string(result);
    return emit_array(result, out_path, summary) ? 0 : 2;
}

int run_kleitman_spencer_rows(std::span<const std::string_view> args) {
    if (args.size() != 1) {
        std::cerr << "covarray: kleitman-spencer-rows needs <k>\n";
        return 2;
    }
    std::size_t k = 0;
    if (!parse_uint(args[0], k)) {
        std::cerr << "covarray: invalid k value '" << args[0] << "'\n";
        return 2;
    }

    try {
        std::cout << covarray::kleitman_spencer_optimal_rows(k) << '\n';
    } catch (const std::exception& e) {
        report_error(e);
        return 2;
    }
    return 0;
}

int run_kleitman_spencer_construct(std::span<const std::string_view> args) {
    if (args.empty() || args.size() > 2) {
        std::cerr << "covarray: kleitman-spencer-construct needs <k> [<outfile>]\n";
        return 2;
    }
    std::size_t k = 0;
    if (!parse_uint(args[0], k)) {
        std::cerr << "covarray: invalid k value '" << args[0] << "'\n";
        return 2;
    }
    std::optional<std::string_view> out_path;
    if (args.size() == 2) {
        out_path = args[1];
    }

    covarray::array result;
    try {
        result = covarray::kleitman_spencer_construct(k);
    } catch (const std::exception& e) {
        report_error(e);
        return 2;
    }

    return emit_array(result, out_path, "CA(" + std::to_string(result.rows()) + "; 2, " + std::to_string(k) + ", 2)")
               ? 0
               : 2;
}

int run_kleitman_spencer_max_columns(std::span<const std::string_view> args) {
    if (args.empty() || args.size() > 2) {
        std::cerr << "covarray: kleitman-spencer-max-columns needs <n> [<outfile>]\n";
        return 2;
    }
    std::size_t n = 0;
    if (!parse_uint(args[0], n)) {
        std::cerr << "covarray: invalid n value '" << args[0] << "'\n";
        return 2;
    }
    std::optional<std::string_view> out_path;
    if (args.size() == 2) {
        out_path = args[1];
    }

    covarray::array result;
    try {
        result = covarray::kleitman_spencer_construct_max_columns(n);
    } catch (const std::exception& e) {
        report_error(e);
        return 2;
    }

    return emit_array(result, out_path,
                      "CA(" + std::to_string(n) + "; 2, " + std::to_string(result.columns()) + ", 2)")
               ? 0
               : 2;
}

}  // namespace

int main(int argc, char** argv) {
    const std::vector<std::string_view> args(argv + 1, argv + argc);

    if (args.empty() || args.front() == "--help" || args.front() == "-h") {
        print_usage(std::cout);
        return 0;
    }
    if (args.front() == "--version") {
        std::cout << "covarray " << COVARRAY_VERSION_STRING << '\n';
        return 0;
    }
    if (args.front() == "verify") {
        return run_verify(std::span(args).subspan(1));
    }
    if (args.front() == "dda") {
        return run_dda(std::span(args).subspan(1));
    }
    if (args.front() == "kleitman-spencer-rows") {
        return run_kleitman_spencer_rows(std::span(args).subspan(1));
    }
    if (args.front() == "kleitman-spencer-construct") {
        return run_kleitman_spencer_construct(std::span(args).subspan(1));
    }
    if (args.front() == "kleitman-spencer-max-columns") {
        return run_kleitman_spencer_max_columns(std::span(args).subspan(1));
    }

    std::cerr << "covarray: unknown command '" << args.front() << "'\n\n";
    print_usage(std::cerr);
    return 2;
}
