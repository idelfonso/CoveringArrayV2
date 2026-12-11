# data

## data/instances

Pre-built covering array instances, kept here so they can be fed straight to
`covarray_cli verify` (or read via `covarray::read_array`) for manual checks,
regression tests, and benchmarking, without having to construct one by hand
first.

### File format

Each file is the project's plain-text covering array format (see
`include/covarray/io.hpp`):

```
N k v^k t
<row 0: k whitespace-separated symbols>
...
<row N-1: k symbols>
```

`#` and DIMACS-style `c `-prefixed lines are comments.

Mixed-level arrays (columns with different orders) replace `v^k` with one
`v^m` group per run of columns, in column order: `N k v1^m1 v2^m2 ... t`, with
the exponents summing to `k`. Column `c`'s symbols are `0..v_c-1` and its
wildcard is `v_c`. See `include/covarray/io.hpp`.

### Naming convention

`CA_N<rows>_k<columns>_v<order>_t<strength>.txt`, e.g. `CA_N4_k3_v2_t2.txt` is
CA(4; 2, 3, 2). Add a short `c` comment line at the top of new files noting
where the instance came from (hand-built, a known optimal array from the
literature, a specific generator run, etc.).

`CA_N6_k3_v2^2_3^1_t2.txt` is a mixed-level example, MCA(6; 2, 2^2 3^1):
the one instance here whose columns do not all share one order. For a
mixed-level array the `v<order>` part of the name is its `v^m` groups joined
by `_` (`v2^2_3^1`), the same spelling `covarray_cli verify --write-missing`
uses in its report filename.

### Usage

```bash
./build/covarray_cli verify data/instances/CA_N4_k3_v2_t2.txt
```

### NIST instances

Some of the files here (named `ca.<t>.<v>^<k>.txt`, e.g. `ca.2.3^3.txt`) were
downloaded from the NIST covering array tables
(https://math.nist.gov/coveringarrays/, IPOG-F-generated arrays) and
verified with `covarray_cli verify` before being committed. They keep their
original NIST filename rather than this project's `CA_N...` convention
above, so the source of each is unambiguous; `<t>` and `<v>` are the
strength and order, and `<k>` (after the `^`) is the column count. They
vary across all four covering array parameters (strength `t`, order `v`,
column count `k`, and row count `N`); see the individual filenames and the
`c` comment line at the top of each file for the specifics of a given
instance.

Their content was converted from NIST's native format into this project's
format (see "File format" above) in two ways: a header line stating `N k
v^k t` was added (NIST's own files have no such header — `k`, `v`, and `t`
are only encoded in the filename, and the first line is just `N`), and
don't-care cells, written by NIST as `-`, were replaced with this project's
wildcard value `v`.

## data/colbourn_tables

Best-known covering array sizes CA(N; t, k, v), one file per `(t, v)` pair
(`ca_t<t>_v<v>.txt`, e.g. `ca_t2_v2.txt` is `t=2, v=2`), covering `t=2..6`
and `v=2..25`. Scraped from the Colbourn covering array tables
(https://web.archive.org/web/20201127133425/http://www.public.asu.edu/~ccolbou/src/tabby/catable.html,
see the `# source:` comment line at the top of each file for that `(t, v)` 
pair's exact URL and Wayback Machine snapshot date).

### File format

Tab-separated, one row per `k`: `k N source`. `N` is the smallest known
row count for a CA(N; t, k, v) at that `k`; `source` is free-text naming
the construction method that produced it (often empty — not every entry
in the original tables cites one), e.g. `orthogonal array`, `Incomplete
Transversal Design`, `simulated annealing (Torres-Jimenez)`, or a
covering-perfect-hash-family variant such as `Restricted CPHF Sim
Annealing (TJ-IM)` (optionally followed by one or more ` fuse` suffixes,
denoting a further fusion step applied on top of that construction).
`#` comment lines at the top of each file give the source URL; there is
no header line before the `k N source` row.

This is not itself a covering array file — like `data/known_optimal.txt`
below, it is a sizes-only reference for comparing a constructor's output
against, not an array to feed to `covarray_cli verify`. Unlike
`data/known_optimal.txt`, most of these `N` values are best-known upper
bounds, not proven-optimal: a constructor beating one is a genuine
improvement on the literature, not a bug.

## data/nist_ipogf_sizes.txt

A reference table of covering array sizes CA(N; t, k, v) published in the
NIST covering array tables' IPOG-F results
(https://math.nist.gov/coveringarrays/ipof/ipof-results.html), one row per
`t k v N` (whitespace-separated, sorted by `t` then `k` then `v`; `#`
comment lines at the top describe the coverage and exact format). It is
not itself a covering array file — it is what was used to decide which
NIST instances to fetch into `data/instances/` above, and is otherwise
useful as a quick lookup for a published IPOG-F array's size without
downloading the array itself.

## data/orderly_algorithm_results.txt

Results of an exhaustive, orderly-generation search over covering array
isomorphism classes, one row per `N k t v Classes CPU-time`: for the
given `N, k, t, v`, `Classes` is how many pairwise non-isomorphic valid
CA(N; t, k, v) the search found (`0` means none exist at that `N`), and
`CPU-time` is how long the search took. A `Classes = 0` row immediately
below a `Classes > 0` row for the same `k, t, v` and the next smaller `N`
is what proves that `N` optimal — this is exactly the data
`data/known_optimal.txt` was built from.

## data/known_optimal.txt

Known-optimal covering array sizes CA(N; t, k, v), one row per `N t k v`,
for comparing constructors' output against. See the comment block at the
top of the file itself for what "known-optimal" means here (exhaustively
established via `data/orderly_algorithm_results.txt` above, and
deliberately excluding the `(t, v) = (2, 2)` family, which already has a
closed-form optimal `N` via `covarray::kleitman_spencer_optimal_rows()`).
