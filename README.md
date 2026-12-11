# CoveringArrays

A C++ library and CLI for manipulating covering arrays.

## Layout

- `include/covarray/`, `src/` — the `covarray` library: the array type
  (`array.hpp`; uniform and mixed-level, i.e. each column has its own order), coverage checking (`coverage.hpp`), the text file format
  (`io.hpp`), the exact Kleitman-Spencer construction for strength-2,
  2-symbol covering arrays (`kleitman_spencer.hpp`), and the Deterministic
  Density Algorithm, a greedy generator for any strength and mixed levels
  (`dda.hpp`). Two small helper modules are shared by those: combinations
  (`combination.hpp`: enumeration, binomials, colex ranking) and tuples
  (`tuple.hpp`: mixed-radix numbering, sizes, enumeration).
- `tools/covarray_cli.cpp` — the `covarray_cli` command-line tool.
- `tests/` — GoogleTest suite.
- `third_party/googletest/` — the vendored GoogleTest sources the test
  suite builds against.
- `data/instances/` — pre-built covering array instances for manual checks
  and testing; see `data/README.md`.

## Build

```bash
cmake -S . -B build -DCMAKE_CXX_COMPILER=g++
cmake --build build -j
ctest --test-dir build
```

GCC/g++ is the only supported compiler. The project requires C++20 (it
uses `std::span`, among other C++20 library features).

With no `-DCMAKE_BUILD_TYPE`, the build above defaults to `RelWithDebInfo`
(`-O2 -g`). Two other configurations are useful on top of that:

### Release build (optimized, no debug info)

```bash
cmake -S . -B build-release -DCMAKE_CXX_COMPILER=g++ -DCMAKE_BUILD_TYPE=Release
cmake --build build-release -j
```

`Release` is GCC's `-O3 -DNDEBUG`, with no `-g` -- the smallest, fastest
binary, for benchmarking or anything else where you don't need a debugger
to see source lines.

### ASan/UBSan build

```bash
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=g++ -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-asan -j
ctest --test-dir build-asan
```

There is no CMake option for this -- the sanitizer flags are passed
straight through `CMAKE_CXX_FLAGS`/`CMAKE_EXE_LINKER_FLAGS` into every
target, including `covarray_tests`. `-fno-sanitize-recover=all` makes
UBSan abort on the first violation instead of merely printing and
continuing, so a violation always fails the test run it happens in.

## CLI usage

```
covarray_cli verify <file> [--all-columns] [--write-missing]
covarray_cli dda <t> <v^m>... [<outfile>] [--inflation <c>]
covarray_cli kleitman-spencer-rows <k>
covarray_cli kleitman-spencer-construct <k> [<outfile>]
covarray_cli kleitman-spencer-max-columns <n> [<outfile>]
covarray_cli --help          # also -h, and what running with no arguments prints
covarray_cli --version
```

`verify` checks that `<file>` (the project's `N k v^k t` text format, see
`include/covarray/io.hpp`) is a covering array. Mixed-level arrays, where
columns have different numbers of symbols, list one `v^m` group per run of
columns instead -- e.g. `6 3 2^2 3^1 2` is 6 rows, 3 columns (two with 2
symbols, then one with 3), strength 2 -- and are verified the same way.
Exit status: `0` if it is a covering array, `1` if it is not, `2` on a usage
or parse error.

- `--all-columns` checks every column combination instead of halting at the
  first one missing a tuple.
- `--write-missing` writes every deficient combination found to
  `N<rows>k<columns>v<orders>t<strength>.missing` (columns and symbols are
  both 0-indexed in that report). `<orders>` is `v^k` for a uniform array,
  e.g. `N4k3v2^3t2.missing`, or for a mixed-level one its `v^m` groups joined
  by `_`, e.g. `N5k3v2^2_3^1t2.missing`.

Example:

```bash
./build/covarray_cli verify data/instances/CA_N4_k3_v2_t2.txt
```

`dda` builds a covering array of strength `<t>` with the Deterministic Density
Algorithm of Colbourn, Cohen and Turban (see `include/covarray/dda.hpp` for the
algorithm, which parts are the paper's and which a generalization to
`t > 2`). `--inflation <c>` sets the paper's density inflation factor, a
number `>= 1` (default 2); it may appear anywhere after `<t>`. The column
orders are `v^m` groups -- `m` columns of `v` symbols each, in column order --
so `3^4 2^2` is four 3-symbol columns followed by two binary ones. The last
argument is `<outfile>` unless it contains `^`, in which case it is a `v^m`
group -- so an output name cannot contain `^`. The result is deterministic:
the same arguments always give the same file. It stores one bit per
interaction (`C(k, t) * v^t` when uniform) plus a table of per-column-subset
symbol counts, so it suits problems where those fit in memory. Exit status:
`0` on success, `2` on a usage or parse error (including a strength larger
than the number of columns, and an inflation below 1).

```bash
./build/covarray_cli dda 2 3^4 2^2 ca.txt     # mixed-level, strength 2
./build/covarray_cli verify ca.txt
```

The three `kleitman-spencer-*` commands build exact, optimal
`CA(N; 2, k, 2)` covering arrays (strength 2, 2 symbols), after Kleitman
and Spencer's 1973 result -- see `include/covarray/kleitman_spencer.hpp`.
Exit status: `0` on success, `2` on a usage or parse error (including
`k < 2` or `n < 4`, which have no valid array to build).

`dda`, `kleitman-spencer-construct` and `kleitman-spencer-max-columns` write
the array to `<outfile>` when it is given, and print a one-line status on
stdout. Without `<outfile>` they print the array itself to stdout, in the same
text format, and send the status line to stderr, so stdout can be piped or
redirected:

```bash
./build/covarray_cli dda 2 3^4 2^2 > ca.txt     # same file as passing ca.txt
./build/covarray_cli kleitman-spencer-construct 10 > ca.txt
```

- `kleitman-spencer-rows <k>` prints the fewest rows any `CA(N; 2, k, 2)`
  can have.
- `kleitman-spencer-construct <k> [<outfile>]` writes (or prints) a
  `CA(N; 2, k, 2)` with that many rows.
- `kleitman-spencer-max-columns <n> [<outfile>]` writes (or prints) a
  `CA(n; 2, k, 2)` with the most columns any such array can have in `n` rows.

Example:

```bash
./build/covarray_cli kleitman-spencer-rows 20            # -> 8
./build/covarray_cli kleitman-spencer-construct 20 ca.txt
```
