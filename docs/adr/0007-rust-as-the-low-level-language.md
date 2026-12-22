# ADR 0007: Rust as the low-level language

Status: Proposed

Date: 2026-12-22

Deciders: Robson F. de Souza, Vinicius Castelli

Issue: #115

PR: #

## Context

ROTIFER's target is that every operation answers at once on lab-scale
data. Today the slow paths are Python loops over lines, rows or groups.
To find the top hot spot, the main operations of `release/0.2.0` were
timed on generated inputs at lab scale (Python 3.13, pandas 3.1, a
4-core container, one fresh process per run):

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
`crc64` belongs to Biopython. `read_blast` was chosen: every search goes
through it, it is ROTIFER's own code, two thirds of its time is a pure
Python line loop (`parse_blast_text`), and its memory use is already on
#114's list.

**The prototype.** `read_blast` was rewritten in Rust with PyO3 0.30
and maturin 1.16 (416 lines of Rust, one dependency, `regex`) at two
levels: level 1 replaces only the parsing loop, level 2 replaces the
whole default path (parse, format, filter, merge redundant HSPs) and
returns finished columns. Both were checked against the Python code with
`pandas.testing.assert_frame_equal(check_exact=True)` on a 100k-HSP
report and seven reports written to hit the corner cases (empty input,
multi-line descriptions, `Query_N` and `BL_ORD_ID` renaming, `Expect(2)`,
`e-100`, reversed coordinates, PSI-BLAST rounds with merged HSPs, region
names, CRLF line endings), each with seven option sets: 98 comparisons,
no differences. The comparison also showed that the Python code does
not recompute coverage when a merge widens an HSP; the prototype keeps
that behaviour. The prototype, its benchmarks and the commands to
reproduce them are in `docs/adr/evidence/0007-read-blast/`.

| HSPs | Python | Rust, level 1 | Rust, level 2 | Level 2 speed-up |
| --- | --- | --- | --- | --- |
| 100k | 2.22 s, 273 MB | 1.56 s, 331 MB | 0.57 s, 283 MB | 3.9× |
| 300k | 6.89 s, 585 MB | 5.06 s, 717 MB | 1.91 s, 628 MB | 3.6× |
| 1M | 26.9 s, 1709 MB | 20.0 s, 2241 MB | 6.96 s, 1839 MB | 3.9× |

Medians of five runs (three for Python at 1M). Of level 2's 7 s at 1M,
about 2.1 s is spent turning Rust results into Python lists and then
into a DataFrame, and the whole report is held in memory. For the same
970,155-row table, reading a Parquet file takes 0.06 s, and reading
BLAST's own tabular output with pandas takes 0.10 s.

The numbers say three things. Rust that owns only an inner loop barely
helps (1.3×), because the Python around it still runs per row. Rust that
owns the whole operation helps (3.9×), and most of what remains is the
crossing back into Python objects. And no rewrite of a parser reaches
1000×: that comes from not parsing twice, which is the job of the cache
and storage ADRs (0005, 0014).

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
   input (bytes, files) to its final columns, not one inner loop at a
   time. Results cross into Python as columnar buffers, never as one
   Python object per row; the column layout is the one ADR 0011 sets.
   The GIL is released while Rust works, and data-parallel kernels MAY
   use threads where the result does not depend on order.
4. **Measured first, vectorised first.** A function moves to Rust when
   the benchmark harness (#114) puts it on the hot list and the gain is
   measured. When pandas overhead is the cost, vectorising in Python is
   tried first.
5. **Equivalence before replacement.** Before a Python implementation is
   replaced, tests pin its output on real and corner-case inputs. The
   Rust version MUST give exactly the same tables, unless the change is
   declared as a `results` change with its own changelog fragment. The
   Python implementation is then deleted: there is one implementation,
   and no runtime fallback.
6. **Wheels for every supported platform.** Release automation (#102)
   builds wheels for Linux (x86_64 and aarch64) and macOS (x86_64 and
   arm64) for Python 3.11 to 3.13, before the first Rust code is released.
   Installing from source needs a Rust toolchain, and the install guide
   says so.
7. **Pinned toolchain.** `rust-toolchain.toml` pins a stable Rust
   release, and CI runs `cargo test` and builds the extension on every
   pull request, next to the Python tests.

## Alternatives considered

- **Better Python only** (vectorised pandas, pyarrow, Polars). It is the
  first step for operations whose cost is pandas overhead, and decision
  4 keeps it. It cannot remove a per-line parsing loop or a per-row
  algorithm such as HSP merging, where Python itself is the cost.
- **C++ with pybind11 or nanobind.** As fast as Rust, with more
  bioinformatics libraries, but without memory safety, with a harder
  build and packaging story, and harder for one developer and agents to
  review safely.
- **Cython.** Easy for loops over arrays, but strings and nested state,
  which parsing needs, end up in Python objects again; it is also C in
  practice for anything complex.
- **Numba.** Good for numeric kernels, weak for text and variable-length
  data, and it adds a JIT and LLVM to every install.
- **A Rust versus C++ study first**, as the original #115 proposed. The
  roadmap dropped it: the choice above rests on safety, packaging and the
  existing Rust ecosystem (Polars, Arrow, PyO3), and a study would delay
  the prototype it needs anyway.

## Consequences

- Hot paths can get faster by a constant factor (3.9× here, more once
  results cross as columns), and memory can drop once parsing streams.
  The 1000× target still depends on caching and precomputed storage.
- Contributors who change Rust code need a Rust toolchain; contributors
  who only change Python code do not, once wheels exist. CI gets a Rust
  build step (the prototype built in 31 s from clean, 1 s incrementally;
  its wheel is 0.8 MB).
- Switching the build backend to maturin changes how the package is
  built, so it is done in its own pull request under #115, with the
  clean-install check of #53.
- The first port is `read_blast`, once ADR 0011 fixes the column layout.
  Whether merged HSPs should get their coverage recomputed is decided
  in the `rotifer.io` refactor first, so the port copies a deliberate
  behaviour.
- No user-visible change comes from the ADR itself, so it needs no
  changelog fragment.

## Validation

Every port is shown to work in two ways before it merges: the
equivalence tests of decision 5 pass with exact comparison, and the
benchmark harness (#114) records time and peak memory before and after
on the standard workloads. A port that is not faster on those workloads
does not merge.

## References

- [PyO3](https://pyo3.rs) and [maturin](https://www.maturin.rs)
- [Apache Arrow C data interface](https://arrow.apache.org/docs/format/CDataInterface.html)
- [Polars](https://pola.rs), a dataframe library written in Rust with Python bindings
- ADR 0011, Data models (column layout); ADRs 0005 and 0014, storage and instant results
