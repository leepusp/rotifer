# ADR 0011: Core data models

Status: Proposed

Date: 2026-12-22

Deciders: Robson F. de Souza (pending), Vinicius Castelli (pending)

Issue: #105

PR: #187

## Context

A *data model* is the shape in which ROTIFER keeps one kind of data,
such as "genome features are a table with one row per gene". Cursors,
parsers, analyses, commands and figures all depend on these shapes, so
they must be settled before the cursor redesign (#110), the pipeline
engine (#96) and the interop suite (#116) build on them. Terms such as
Arrow, Parquet and golden data are explained in the glossary of
{doc}`/contributing/data-model-inventory`, which also gives the evidence
for every point below.

- **Three shapes for one idea.** `NeighborhoodDF` and `MSA` subclass a
  pandas DataFrame, `sequence` wraps one, and every parser returns a
  plain DataFrame. Each shape needs its own conversion code.
- **No identity.** No sequence has a fingerprint (a code computed from
  its letters). Tables are joined by accession strings stored under
  seven different column names.
- **No schema.** Column lists are scattered constants, copied in
  places, mostly without types, and never checked.
- **Models do too much.** `sequence` has 52 methods and opens two NCBI
  connections each time it is created; `NeighborhoodDF` mixes data,
  analyses, text output and annotation.
- **Subclassing pandas leaks.** Every slice, merge or concat of a
  `NeighborhoodDF` still says it is one, even when its required columns
  are gone: it inherits behaviour that does not fit it. `add_features`
  already broke under pandas 3.
- **Wrong dependency direction.** Library modules import unstable
  `devel/beta` code, and the model layer imports personal `devel/alpha`
  code.
- **No columnar layout**, and no model for structures, embeddings or
  protein families.

ROTIFER's principles add constraints: instant operations, data that Rust
can read without copying, zero-effort interop, and each operation
defined once.

## Decision

The design follows the GoF principle *favor object composition over
class inheritance*: data stays plain, and behaviour comes from outside
it.

1. **New models are plain pandas DataFrames with a declared schema**
   (option C in #105). New code defines no DataFrame subclasses and no
   classes that wrap a DataFrame.
2. **Schemas are declared once**, in a new package `rotifer.models`, as
   Arrow schemas: each column's name, type, and whether it is required
   and may be empty. `rotifer.models.validate(df, kind)` raises
   `SchemaError` listing every problem. Cursors and parsers call it on
   the tables they return, and tests call it on every model they build;
   ordinary operations do not, so checking adds no cost to them.
3. **Every column uses an Arrow-backed pandas type**
   (`pd.ArrowDtype`, as produced by `dtype_backend="pyarrow"`), never
   Python objects. Tables then convert to Arrow, Parquet, Polars,
   DuckDB, R and Rust without copying or conversion code.
4. **Every sequence has a fingerprint**, in a column `fingerprint`:
   the GA4GH refget digest `sha512t24u` (SHA-512 cut to 24 bytes, in
   URL-safe base64), written as `SQ.` plus the digest, as GA4GH VRS does
   in its `ga4gh:SQ.…` identifiers. Before hashing, ROTIFER applies its
   own normalisation: upper case, gaps (`-`, `.`) removed and a final
   `*` removed. A3M input is normalised from its aligned form, so its
   lower-case insert marks do not change the fingerprint. Accessions
   stay in their own column. `rotifer.models.fingerprint` computes it.
5. **Four model kinds come first**: `features` (genome features:
   today's `NeighborhoodDF` columns plus `fingerprint`), `sequences`
   (one row per sequence, aligned or not), `column_annotations`
   (per-position annotations of an alignment, in their own table
   instead of mixed in with sequences) and `hits` (search results, with
   one set of names for query, target, coordinates, E-value and score).
   `structures`, `embeddings` and `families` follow the same rules and
   join through `fingerprint`; large data such as structure files is
   stored by location and loaded on demand. Each schema's exact columns
   are reviewed in the pull request that adds it.
6. **Behaviour lives in functions** in the domain modules, for example
   `rotifer.genome.neighbors(features, ...)`, which take and return model
   tables. One pandas accessor, `df.rotifer`, offers the same functions
   as methods and holds no logic of its own, so each operation is
   defined once.
7. **Models depend on nothing else in ROTIFER.** `rotifer.models`
   imports only pandas and pyarrow, never cursors, pipelines or `devel`
   code, and touches no files when imported. This requires #150, since
   importing `rotifer` creates `~/.rotifer` today. Cursors and parsers
   produce models; models never fetch data.
8. **Annotation is a function**, `annotate`, that picks its method from
   a declared table of annotators (GoF *Strategy*) instead of looking up
   a name in `devel` code. Its interface is settled in #181.
9. **Conversions to other libraries are adapters** (GoF *Adapter*):
   one module per library under `rotifer.interop`, importing that
   library only when called, each with a round-trip test (#116).
10. **Old models keep working for one deprecation period**, as set by
    ADR 0001 (in preparation under #55). `NeighborhoodDF` stays a
    DataFrame subclass and `sequence` stays a wrapper, so existing code
    and `isinstance` checks still work; their methods call the new
    functions and warn, naming their deprecation issue. Cursors keep
    returning `NeighborhoodDF` until #110 switches them to `features`.
    `MSA` is deprecated, and its conservation scores become functions on
    `sequences`.

As Fowler's *Refactoring* asks, each migration starts with tests that
fix today's behaviour and proceeds in small steps that keep them
passing.

## Alternatives considered

- **A: subclass DataFrame everywhere.** Familiar, with methods on the
  table. Rejected: results keep the type after losing required
  columns, pandas upgrades break the subclass hooks, and Rust or Polars
  cannot use the subclass.
- **B: wrap a DataFrame in a class.** Keeps rules inside one object.
  Rejected: every pandas operation must be forwarded, or users reach
  into `.df`, and every boundary needs a conversion.
- **Arrow tables or Polars as the main type.** Fastest and closest to
  Rust, but lab users and existing code work in pandas. Decision 3 keeps
  the data one step from them.
- **A schema library such as pandera.** Richer checks, but a new
  dependency without Arrow types; Arrow schemas already say what is
  needed.
- **Do nothing.** Every new model keeps needing its own conversion
  code, and the cursors, engine and Atlas build on shapes known to
  break.

## Consequences

- Easier: one way to build, check, save and convert every model; joins
  across tables through `fingerprint`; other tools read the data as it
  is; pandas upgrades no longer break the models.
- Harder: model rules are checked when tables are validated, not on
  every operation; `ndf.neighbors()` becomes
  `rotifer.genome.neighbors(ndf)` or `ndf.rotifer.neighbors()`.
- New dependency: pyarrow moves from an optional extra to a required
  dependency, which needs maintainer approval.
- Compatibility and changelog: `added` for `rotifer.models` and the
  new functions, `deprecated` for the old classes, `breaking` only when
  they are removed, each removal under its own issue in #104.
- Follow-up: one pull request per schema and its migration; `sequence`
  moves into the library (#105); cursors return models (#110); adapters
  (#116); annotation (#181).

## Validation

This decision can change scientific results.

1. **Before acceptance: prototypes** (#105). Options A, B and C are
   built for `features` and `sequences` and measured on the same two
   inputs, a few genomes saved as golden data (`test/` has none yet)
   and a sample of 1,000 genomes: time
   to build from `SeqRecord`s, `neighbors`, `compact_neighborhood`,
   filter, merge, concat, and Parquet write and read; peak memory;
   conversion to Biopython and Polars; and behaviour on the next pandas
   pre-release. Each timing is the median of at least five runs. The ADR
   stands if option C is within 10% of option A in time and memory;
   otherwise it is revised before acceptance. `fingerprint` must match
   the published refget test digests.
2. **In every migration pull request: equivalence.** The new function
   returns the same table as the old method on golden data.
   `compact_neighborhood` and the lineage column already have such
   tests; `neighbors`, `vicinity` and `sequence` file reading and
   writing get them first.

## References

- {doc}`/contributing/data-model-inventory`: current models, design
  review, interop matrix and glossary.
- Martin Fowler, *Refactoring*, 2nd edition, 2018.
- E. Gamma, R. Helm, R. Johnson, J. Vlissides, *Design Patterns*, 1994.
- [GA4GH refget](https://ga4gh.github.io/refget/) and
  [GA4GH VRS computed identifiers](https://vrs.ga4gh.org/en/latest/conventions/computed_identifiers.html).
- [pandas: extending pandas](https://pandas.pydata.org/docs/development/extending.html);
  [Apache Arrow](https://arrow.apache.org/).
- Issues #55, #96, #104, #105, #110, #116, #150, #181.
