# ADR 0011: Core data models

Status: Proposed

Date: 2026-12-22

Deciders: Robson F. de Souza (approval pending), Vinicius Castelli

Issue: #105

PR: #187

## Context

A *data model* is the shape in which ROTIFER keeps one kind of data,
such as "genome features are a table with one row per gene". Every
cursor, parser, analysis, command and figure depends on these shapes, so
they must be settled before the cursor redesign (ADR 0004), the pipeline
engine (ADR 0009) and the interop suite (#116) build on them.

{doc}`/contributing/data-model-inventory` describes the current models
in detail. In short:

- **Three shapes for one idea.** `NeighborhoodDF` and `MSA` subclass a
  pandas DataFrame, `sequence` wraps one, and every parser returns a
  plain DataFrame. Each needs its own conversion code.
- **No identity.** No sequence has a fingerprint, a code computed from
  its letters. Tables are joined by accession strings stored under seven
  different column names.
- **No schema.** Column lists are constants scattered over modules,
  copied in places, mostly without types, and never checked.
- **Models do too much.** `sequence` has 52 methods and opens two NCBI
  connections every time it is created; `NeighborhoodDF` mixes data,
  analyses, text output and annotation. Fowler's *Refactoring* calls
  these smells *Large Class* and *Divergent Change*.
- **Subclassing pandas leaks.** Every slice, merge or concat of a
  `NeighborhoodDF` claims to be one, even without its required columns
  (*Refused Bequest*). pandas warns that subclassing is fragile, and
  `add_features` already broke under pandas 3.
- **Wrong dependency direction.** Library modules import unstable
  `devel/beta` code, and the model layer imports personal `devel/alpha`
  code through `Annotatable.annotate`.
- **No columnar layout.** Nothing is stored as Apache Arrow or Parquet,
  and structures, embeddings and protein families have no model.

The ROTIFER principles add constraints: operations must be instant, Rust
must be able to read the data without copying, interop must take no
effort, and each operation is defined once.

## Decision

The decision follows the design principle the Gang of Four book (GoF,
*Design Patterns*, 1994) calls *favor object composition over class
inheritance*: data stays plain, and behaviour comes from outside it.

1. **Every model is a plain pandas DataFrame with a declared schema**
   (option C in #105). ROTIFER defines no DataFrame subclasses and no
   classes that wrap a DataFrame.
2. **Schemas are declared once**, in a new package `rotifer.models`,
   as Arrow schemas: for each column, its name, type, whether it is
   required and whether it may be empty. `rotifer.models.validate(df,
   kind)` checks a table and raises `SchemaError` listing every problem.
   Cursors and parsers call it on the tables they return; tests call
   it on every model they build. It is not called inside every
   operation, so checking costs nothing on the fast path.
3. **Column types are Arrow types only**: no Python objects inside
   cells. Any model can then be written to Parquet and read by Polars,
   DuckDB, R or Rust without conversion code.
4. **Every sequence has a fingerprint**, in a column named
   `fingerprint`: the GA4GH refget digest (`sha512t24u`: SHA-512 cut
   to 24 bytes, written in URL-safe base64) of the sequence in upper
   case, without gaps or a final `*`, stored as `SQ.` plus the digest,
   the form GA4GH VRS uses in its `ga4gh:SQ.…` identifiers. Accessions stay in their own column.
   Equal sequences share one fingerprint, so they can be stored and
   computed once (GoF *Flyweight*). `rotifer.models.fingerprint`
   computes it.
5. **The first model kinds** are: `features` (genome features; today's
   `NeighborhoodDF` columns plus `fingerprint`), `sequences` (one row
   per sequence, aligned or not), `column_annotations` (per-position
   annotations of an alignment, in their own table instead of mixed
   rows), `hits` (search results from BLAST, HMMER, HH-suite, MMseqs2
   and Foldseek, with shared names for query, target, coordinates,
   E-value and score), `mappings`, `taxonomy`, `structures`
   (fingerprint, source, model identifier, file location, mean and
   per-residue pLDDT), `embeddings` (fingerprint, model name, fixed-length
   vector) and `families` (fingerprint, family, representative, method).
   Large data such as structure files and PAE matrices is stored by
   location and loaded on demand (GoF *Proxy*). Exact column lists are
   reviewed in the pull request that adds each schema.
6. **Behaviour lives in functions** in the domain modules, for example
   `rotifer.genome.neighbors(features, ...)`, which take model tables and
   return model tables. One pandas accessor, `df.rotifer`, offers the
   same functions as methods for convenience and contains no logic of
   its own, so each operation is defined once.
7. **Models depend on nothing else in ROTIFER.** `rotifer.models`
   imports only pandas and pyarrow; it never imports cursors, pipelines
   or `devel` code, and importing it touches no files. Cursors and
   parsers produce models; models never fetch data.
8. **Annotation becomes a function**, `annotate`, which picks its
   method from a declared table of annotators (GoF *Strategy*) instead
   of looking up a name in `devel` code. Its exact interface is settled
   in #181.
9. **Conversions to other libraries are adapters** (GoF *Adapter*):
   one module per library under `rotifer.interop`, each importing its
   library only when called, each covered by a round-trip test (#116).
10. **Old models are kept for one deprecation period** (ADR 0001).
    `NeighborhoodDF` and `sequence` become thin layers whose methods
    call the new functions and warn, pointing to their deprecation
    issue (Fowler's *Replace Superclass with Delegate*). `MSA` is
    deprecated; its conservation scores become functions on
    `sequences`.

The migration follows Fowler's rule: tests that fix today's behaviour
come first, then small steps that keep those tests green.

## Alternatives considered

- **A: subclass DataFrame everywhere.** Familiar, and methods sit on
  the table. Rejected: results lose required columns but keep the type,
  `_constructor` and `_metadata` break on pandas upgrades, and Rust or
  Polars cannot use the subclass.
- **B: wrap a DataFrame in a class.** Keeps invariants inside one
  object. Rejected: every pandas operation must be forwarded or users
  reach into `.df` (Fowler's *Middle Man*), and conversion is needed at
  every boundary.
- **Arrow tables or Polars as the main type.** Fastest and closest to
  Rust. Not chosen now: lab users and existing code work in pandas.
  Decision 3 keeps the data ready to move.
- **A schema library such as pandera.** Richer checks, but it is a new
  dependency and does not give Arrow types; Arrow schemas already
  describe what is needed.
- **Do nothing.** Every new model would keep needing its own
  conversion code, and the critical path (cursors, engine, Atlas) would
  build on shapes that are known to break.

## Consequences

- Easier: one way to build, check, save and convert every model;
  joins across tables through `fingerprint`; Parquet, Polars, DuckDB
  and Rust read the data as it is; pandas upgrades stop breaking models.
- Harder: model rules are no longer enforced on every operation, only
  when tables are validated; methods such as `ndf.neighbors()` move to
  `rotifer.genome.neighbors(ndf)` or `ndf.rotifer.neighbors()`.
- **New dependency:** pyarrow moves from an optional extra to a core
  dependency. This needs Vinicius's approval.
- Compatibility: `NeighborhoodDF`, `sequence` and `MSA` keep working,
  with deprecation warnings, for the period ADR 0001 sets. Each removal
  has its own issue under #104.
- Changelog: `added` for `rotifer.models` and the new functions,
  `deprecated` for the old classes, `breaking` only at removal.
- Follow-up: one pull request per schema and its migration; `sequence`
  moves into the library (#105); cursors return models (#110); interop
  adapters (#116); annotation design (#181).

## Validation

This decision can change scientific results, so it is accepted only
after both checks below pass.

1. **Prototype measurements** (#105): options A, B and C built for
   `features` and `sequences`, measured on the same data for building
   from `SeqRecord`s, `neighbors`, `compact_neighborhood`, filter,
   merge, concat, Parquet write and read, memory use, conversion to
   Biopython and Polars, and behaviour on the next pandas pre-release.
   Option C must be no slower than A beyond measurement noise and use
   no more memory; if not, this ADR is revised before acceptance.
2. **Equivalence:** for each migrated method, the new function returns
   the same table as the old method on the golden data in `test/`
   (`compact_neighborhood` and lineage already have such tests;
   `neighbors`, `vicinity` and `sequence` file I/O need them first).

## References

- {doc}`/contributing/data-model-inventory`: current models, design
  review and interop matrix.
- Martin Fowler, *Refactoring*, 2nd edition, 2018.
- E. Gamma, R. Helm, R. Johnson, J. Vlissides, *Design Patterns*, 1994.
- [GA4GH refget](https://ga4gh.github.io/refget/) and
  [GA4GH VRS](https://vrs.ga4gh.org/) sequence digests.
- [pandas: subclassing](https://pandas.pydata.org/docs/development/extending.html)
  and [Apache Arrow](https://arrow.apache.org/).
- Issues #105, #110, #116, #181; ADR 0001.
