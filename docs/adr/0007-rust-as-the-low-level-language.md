# ADR 0007: Rust as the low-level language

Status: Proposed

Date: 2026-12-22

Deciders: (filled in on approval)

Issue: #196 (part of #115)

PR: #195

## Context

ROTIFER's target is that every operation answers at once on lab-scale
data. Today the slow paths are Python loops over lines, rows or groups.
The main operations of `release/0.2.0` were timed on synthetic inputs
at lab scale (Python 3.13, pandas 3.1, a 4-core container, one fresh
process per operation):

| Operation | Input | Time | Peak memory |
| --- | --- | --- | --- |
| `rotifer.pandas.to_blocks` on a `NeighborhoodDF` | 1M rows | 251 s | 1.2 GB |
| `crc64` (Biopython, used by `rotifer.db.methods`) | 1M sequences | 52 s | 0.5 GB |
| `rotifer.interval.architecture.domain2architecture` | 1M domains | 47 s | 2.7 GB |
| `rotifer.io.blast.read_blast` | 1M HSPs, 526 MB | 23–27 s | 1.7 GB |
| `rotifer.io.hmmer.read_hmmer` | 1M domains | 11 s | 1.2 GB |
| `NeighborhoodDF.compact` | 1M rows | 7.4 s | 1.1 GB |

`to_blocks` and `domain2architecture` spend their time in pandas
overhead per group and per row, which vectorising fixes in Python first;
`crc64` belongs to Biopython. `read_blast` was chosen as the hot spot
for the prototype: every search goes through it, it is ROTIFER's own
code, about 60% of its time is a pure Python line loop
(`parse_blast_text`), and its memory use is already on #114's list.

**The prototype.** `read_blast` was rewritten in Rust with PyO3 0.30
and maturin 1.16 (416 lines; crates `pyo3` and `regex`) at two levels.
Level 1 replaces only the parsing loop and hands flat columns to a
Python adapter that rebuilds the nested records the rest of `read_blast`
expects. Level 2 replaces the default path for one uncompressed file
(parse, format, filter, merge redundant HSPs) and returns finished
columns. It does not handle compressed files, lists of files, open
handles, standard input, identifier cleaners or query renaming.

Both levels were compared with the Python code by
`pandas.testing.assert_frame_equal(check_exact=True)` on a synthetic
100k-HSP report and six hand-written reports (empty, header only, no
hits, multi-line descriptions, `Query_N` and `BL_ORD_ID` renaming,
`Expect(2)`, `e-100`, zero and large E-values, reversed coordinates,
repeated queries with merged HSPs, region names, a zero hit length,
CRLF line endings), each with seven option sets: 98 comparisons, no
differences. The comparison also showed that the Python code does not
recompute coverage when a merge widens an HSP; the prototype keeps that
behaviour. An independent review found differences the tests miss:
compressed input, lone `\r` line endings, a bad `overlap` with
`nonredundant=False`, the missing-query-name log message and numbers
that overflow 64 bits. The prototype, its scripts and the commands to
reproduce every number here are in `docs/adr/evidence/0007-read-blast/`.

| HSPs | Python | Rust, level 1 | Rust, level 2 | Level 2 speed-up |
| --- | --- | --- | --- | --- |
| 100k | 2.22 s, 273 MB | 1.56 s, 331 MB | 0.57 s, 283 MB | 3.9× |
| 300k | 6.89 s, 585 MB | 5.06 s, 717 MB | 1.91 s, 628 MB | 3.6× |
| 1M | 26.9 s, 1709 MB | 20.0 s, 2241 MB | 6.96 s, 1839 MB | 3.9× |

Medians of five runs in one process (three for Python at 1M); memory is
the process peak, including about 100 MB of imports. At 1M, the Rust
parse alone takes 3.4 s against 12.3 s for the Python loop, but level
1's adapter gives most of that back. In level 2, 1.2 s goes into the
DataFrame built from Python lists, and memory is 8% above Python's
because the whole report is read at once. For the same 970,155-row
table, reading a Parquet file takes 0.06 s and reading a tab-separated
file with pandas 0.09 s. An optimised pure-Python `read_blast` was not
measured.

The numbers say three things. Moving only an inner loop to Rust helps
little when the code around it still runs in Python per record. Moving
the whole operation helps (3.9×), and much of what remains is crossing
back into Python objects. And no faster parser reaches 1000×: that
comes from not parsing the same report twice, which is the job of the
planned cache and storage decisions.

## Decision

1. **Rust is ROTIFER's low-level language.** New native code is written
   in Rust and bound with PyO3, built with maturin. Python stays the
   language of the public API and of users. No new C, C++ or Cython code
   is added.
2. **One crate, one private module.** The Rust code lives in one Cargo
   workspace under `rust/`, built into a private extension module,
   `rotifer._core`. Public functions stay in their Python modules and
   call it; users never import `rotifer._core`. maturin becomes the
   package's build backend, with the Python code still under `lib/`.
3. **Rust owns whole operations.** A function moves to Rust from its
   input to its final columns, not one inner loop at a time, and results
   cross into Python as whole columns, not one Python object per record.
   How columns cross (for example NumPy or Arrow buffers) and any
   dependency that needs are decided with the data models (ADR 0011);
   until then no port merges. The GIL is released while Rust works, and
   data-parallel kernels MAY use threads where the result does not
   depend on order.
4. **Measured first, Python first where it suffices.** A function moves
   to Rust when the benchmark harness (#114) puts it on the hot list, an
   optimised Python version has been measured, and Rust is measurably
   better than both.
5. **Equivalence before replacement.** Before a Python implementation is
   replaced, tests pin its output on real reports from the tools it reads
   and on corner cases, including every input form the function accepts.
   The Rust version MUST give exactly the same tables, unless the change
   is declared as a `results` change with its own changelog fragment.
   The Python implementation is then deleted: there is one
   implementation, and no runtime fallback.
6. **Wheels for the supported platforms.** Release automation (#102)
   builds `abi3` wheels (one per platform for Python 3.11 and later) for
   Linux (x86_64 and aarch64, glibc) and macOS (x86_64 and arm64), before
   the first Rust code is released. Other platforms install from source,
   which needs a Rust toolchain.
7. **Pinned toolchain.** `rust-toolchain.toml` pins a stable Rust
   release, and CI runs `cargo test` and builds the extension on every
   pull request, next to the Python tests.

## Alternatives considered

- **Better Python only** (vectorised pandas, pyarrow, Polars). Decision 4
  keeps it as the first step. It cannot remove a per-line parsing loop or
  a per-record algorithm such as HSP merging, where Python itself is the
  cost; how far it gets on `read_blast` is still to be measured.
- **C++ with pybind11 or nanobind.** As fast as Rust, with more
  bioinformatics libraries, but without memory safety, with a harder
  build and packaging story, and harder for one developer and agents to
  review safely.
- **Cython.** Easy for loops over arrays, but strings and nested state,
  which parsing needs, end up in Python objects again.
- **Numba.** Good for numeric kernels, weak for text and variable-length
  data, and it adds a JIT and LLVM to every install.
- **A Rust versus C++ study first**, as the original #115 proposed. The
  roadmap dropped it: the choice rests on safety, packaging and the Rust
  ecosystem already used from Python (Polars, Arrow, PyO3).
- **No native code.** Keeps the build simple, but leaves the per-record
  loops above as they are.

## Consequences

- Hot paths can get faster by a constant factor, 3.9× in the prototype.
  The 1000× target still depends on caching and precomputed storage.
- Compatibility: once a module is ported, platforms without wheels
  (Windows, musl Linux, other architectures) need a Rust toolchain to
  install ROTIFER, and the "OS Independent" classifier no longer holds.
  Adding Windows wheels later is cheap if users ask.
- Contributors who change Rust code need a Rust toolchain; others do
  not, once wheels exist. CI gets a Rust build step (the prototype built
  in 31 s from clean and 1 s incrementally; its wheel is 0.8 MB).
- Switching the build backend to maturin changes how the package is
  built, so it is done in its own pull request under #115, with the
  clean-install check of #53.
- The first port is `read_blast`, after ADR 0011 and after an optimised
  Python baseline. Whether merged HSPs should get their coverage
  recomputed is decided in the `rotifer.io` refactor first, so the port
  copies a deliberate behaviour.
- No user-visible change comes from the ADR itself, so it needs no
  changelog fragment.

## Validation

Every port is shown to work before it merges: the equivalence tests of
decision 5 pass with exact comparison, and the benchmark harness (#114)
records time and peak memory before and after on the standard
workloads. A port that is not faster, or that uses more peak memory, on
those workloads does not merge.

## References

- [PyO3](https://pyo3.rs) and [maturin](https://www.maturin.rs)
- [Polars](https://pola.rs), a dataframe library written in Rust with Python bindings
- Prototype and benchmarks: `docs/adr/evidence/0007-read-blast/`
