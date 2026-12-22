# ADR 0011: Core data models

Status: Proposed

Date: 2026-12-22

Deciders: Robson F. de Souza (pending), Vinicius Castelli (pending; approved the pyarrow dependency, Decision 4)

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
  places, mostly without types, and never checked. Some columns change
  meaning silently: `plen` is a protein length for CDS rows and a
  nucleotide length for the rest; `origin` means one thing per feature
  and another per block.
- **Models do too much.** `sequence` has 52 methods and opens two NCBI
  connections each time it is created; `NeighborhoodDF` mixes data,
  analyses, text output and annotation.
- **Subclassing pandas leaks.** Every slice, merge or concat of a
  `NeighborhoodDF` still says it is one, even when its required columns
  are gone. `add_features` already broke under pandas 3.
- **Wrong dependency direction.** Library modules import unstable
  `devel/beta` code, and the model layer imports personal `devel/alpha`
  code.
- **No columnar layout**, and no model for structures, embeddings,
  families or trees.

ROTIFER's principles add constraints: instant operations, data that Rust
can read without copying, zero-effort interop, each operation defined
once, and existing scripts and notebooks must keep working through the
change.

## Decision

The design follows the GoF principle *favor object composition over
class inheritance*: data stays in plain tables, and behaviour comes from
functions outside them.

### Shape and storage

1. **Models are plain pandas DataFrames with a declared schema**
   (option C in #105). New code defines no class that subclasses a
   DataFrame or forwards pandas operations. One exception: a simple
   container that keeps related tables together and cannot be changed
   after it is made. `Alignment(sequences, column_annotations)` is one:
   `aln[rows, 40:180]` slices both tables together, `len(aln)` counts
   sequences, and it shows itself in notebooks.
2. **Schemas are declared once**, in a new package `rotifer.models`,
   as ROTIFER's own plain description of each column: name, type
   written as a word such as `"int64"` or `"string"`, meaning, whether
   it is required and whether it may be empty, plus the coordinate
   convention. ROTIFER turns these into Arrow schemas internally; users
   never receive a pyarrow object unless they ask for one through the
   Arrow adapter. Schemas are *open*: extra columns (a `pfam` or `cluster`
   column) pass through every function untouched.
3. **In memory, tables are ordinary pandas tables. When data is
   saved, checked or passed to another tool, it must match the declared
   Arrow format.** A prototype on a 1-million-row genome
   table showed that Arrow types in memory change results silently
   (`df[df.taxid != 562]` drops rows with a missing `taxid`), break
   common idioms (`if row.plen > 100`, `.values`, `np.histogram`) and
   crash `neighbors`, for little gain: pandas 3 already keeps text in
   Arrow, so memory fell only from 138 to 119 MiB, while sorting was 2×
   slower. Converting to Arrow when a table is saved, checked or handed
   to Polars, DuckDB, R or Rust costs about 10 ms per million rows.
   Functions also accept Arrow-typed input.
4. **pyarrow becomes a required dependency, kept in a few places**, so
   that it can be replaced without touching the rest of ROTIFER. Only
   three places may import it: `rotifer.models` (turning schemas into
   Arrow and checking tables), the reading and writing code in
   `rotifer.io` (Parquet and the table directory format), and the Arrow
   adapter in `rotifer.interop`. Its two current uses in
   `rotifer.pandas` and `rotifer.db.uniprot.mirror` move behind these
   places. A test reads every module's imports and fails when pyarrow
   appears anywhere else. Public functions take and return pandas
   tables and ROTIFER's own schema descriptions, never pyarrow types,
   so a replacement changes no user code. Vinicius Castelli approved
   the dependency on these conditions (2026-12-22); Robson's approval of
   this ADR is pending.

### Identity

5. **Every sequence has a fingerprint**: a short code computed from
   its letters with the GA4GH refget standard, so the same letters
   always give the same code. Technically it is the `sha512t24u` digest
   (SHA-512 cut to 24 bytes, in URL-safe base64) of the *normalised*
   sequence, written as `SQ.` plus the digest, as GA4GH VRS does. ROTIFER's normalisation: upper case, gaps (`-`, `.`) removed,
   a final `*` removed; tests cover sequences with and without `*`.
   `rotifer.models.fingerprint` computes it (about 1.5 µs per protein).
   MD5 and CRC64, which UniParc and UniProt use, are computed by
   adapters when needed, with the normalisation those databases expect
   (the existing UniProt lookup in `db/methods.py` uses upper case
   only).
6. **Columns are named by role**: `fingerprint` is the key of
   `sequences`; `protein_fingerprint` in `features` is the encoded
   protein (empty when there is none) and is computed when the genome is
   parsed, from the translation; `nucleotide_fingerprint` (optional) is
   the contig. When a GenBank record has no `translation`, the parser
   already translates the CDS and uses that; rows that carry no
   sequence (SQLite cursor rows, GFF without FASTA) leave it empty until
   a sequence cursor fills it. `query_fingerprint` and `target_fingerprint` are optional
   in `hits`. A fragment (a trimmed region or a domain) carries
   `source_fingerprint`, `start` and `end`, so it still joins to its
   protein.
7. **`molecule` is required and never empty** in `sequences`
   (`protein`, `dna`, `rna`). It is not part of the digest, so refget
   stays compatible; the key is the pair (`fingerprint`, `molecule`),
   because a protein `ACGT` and a DNA `ACGT` share a digest. Joins on
   fingerprints go through `rotifer.models.join`, which matches both.

### Model kinds

8. **`features`**: one row per genome feature, with today's
   `NeighborhoodDF` columns in today's order and new columns appended.
   As today, a spliced or joined feature is one row from its first to
   its last base, and only a feature that runs across the origin of a
   circular contig is split into two rows, each with start ≤ end and
   linked by (`assembly`, `nucleotide`, `internal_id`);
   `wraps_origin(features)` finds them. Coordinates are 1-based and
   closed (as in GenBank); `strand` is 1, -1 or 0 (unknown), and
   adapters convert to other conventions. In the schema, `query` (the
   anchor flag) keeps its name and is boolean, as is `is_fragment`;
   cursors keep writing them as 0 and 1 (Decision 19), and `conform`
   converts. `plen` keeps its name and current meaning, documented in
   the schema
   (protein length for CDS, summed length of the parts otherwise);
   `protein_length()` and `span_length()` (first to last base) give the
   two meanings separately.
9. **`neighborhoods`** extends `features` with the block columns:
   `block_id` (an integer), `is_fragment` (boolean) and `block_origin`
   (0: the block does not cross the origin; 1: it crosses it; 2: it
   covers the whole contig). `block_origin` is today's `origin` as
   `neighbors()` rewrites it per block; the per-feature `origin` the
   parser writes is replaced by `wraps_origin()`. There is no separate neighborhood
   class: a neighborhood is a features table with block columns.
10. **`sequences`** (one row per sequence: `id`, `fingerprint`,
    `molecule`, `sequence`, `description`, plus any extra columns) and
    **`column_annotations`** (per-position annotations of an
    alignment, such as a consensus or secondary structure).
11. **`hits`** (search results) use the names of the widely used m8
    table: `query_id`, `target_id`, `query_start`, `query_end`,
    `target_start`, `target_end`, plus `program` and `protein_side`,
    which the reader sets (hmmscan: the query is the protein; hmmsearch:
    the target is). Domain and full-sequence E-values stay in separate
    columns; envelope coordinates and probabilities are kept.
   `join(hits, features)` matches the protein side (`query_id` or
   `target_id`, chosen by `protein_side`) to `features.pid`, or uses the
   fingerprints when both tables have them; it raises if `protein_side`
   is missing. Today's parsers keep their current column names during
   the deprecation period; the new names come through `rotifer.io.read`,
   and each rename is a row of the migration table (Decision 20).
12. **Later kinds, same rules**: `structures` (stored by file location,
    loaded on demand), `embeddings` (an identifier table plus a numeric
    array in memory, a fixed-size list in Parquet), `families`,
    `trees` (`tree_id`, `newick`, `rooted`, `source`) and `tree_leaves`
    (`tree_id`, `leaf_label`, accession, fingerprint); an edge table
    for Rust and R waits until something needs it. Each schema's
    exact columns are reviewed in the pull request that adds it.

### Behaviour

13. **Functions are the API.** For example
    `rotifer.genome.neighbors(features, ...)`,
    `rotifer.genome.compact(neighborhoods, annotation=...)`,
    `rotifer.seq.align(sequences) -> Alignment` and
    `rotifer.models.join(hits, features)` take and return tables.
    Each function checks on entry that the columns it needs are there.
    Functions return data and never display it: showing a result is a
    separate function, and display never writes into a model table.
14. **One registry lists every operation.** The accessor `df.rotifer`
    (so `ndf.rotifer.neighbors()` works in notebooks), the command line
    and later the app and AI tools are all generated from it, so each
    operation is defined once. A table's kind is never inferred from
    `df.attrs`, which pandas drops in some operations.
15. **`rotifer.models` depends on nothing else in ROTIFER** and touches
    no files when imported (this requires #150). Cursors and parsers
    produce models; models never fetch data.
16. **Annotation is a function**, `annotate`, which looks up the
    method you ask for in a fixed list of available annotation methods
    (GoF *Strategy*). Its interface
    is settled in #181.
17. **Checking**: `conform(df, kind)` converts a table to its schema
    (filling missing flags with False) or raises `SchemaError` listing
    every problem. In tests, a shared fixture applied automatically
    validates every model a test builds; there is no runtime "strict"
    switch.
18. **Reading, writing and other tools**: `rotifer.io.read(path,
    format)` and `write(table, path, format)`, with the format always
    given. `write_tables(dir, **tables)` and `read_tables(dir)` save a
    set of tables as Parquet files plus a manifest of schema versions
    and coordinate convention; reading checks the versions and never
    guesses. The session system (#139) uses this format. Conversions to
    other libraries are adapters (GoF *Adapter*) under
    `rotifer.interop`, one module per library, each with a round-trip
    test (#116).

### Transition

19. **Two stages.** Until 1.0.0, the new models and functions are built
    and used inside ROTIFER, and anyone can call them, but users keep
    receiving and using `NeighborhoodDF`. At 1.0.0 (2027-08-31), the
    next major release, cursors return plain `features` tables and
    `NeighborhoodDF` is removed. Until then nothing a user calls today
    breaks:
    - cursors keep returning `NeighborhoodDF` and `SeqRecord`, with the
      old column order and types; new columns are only appended;
    - `NeighborhoodDF` and `sequence` keep their methods, which call the
      new functions, return the old type and types, and issue one
      `FutureWarning` per method per session that points at the user's
      own line and gives the replacement in full;
    - `NeighborhoodDF.from_features(t)` turns a new table back into the
      old class with its old types, and is removed with the class;
    - old methods that display something today, such as
      `compact_neighborhood` in Jupyter, keep doing so, by calling the
      new function and then the separate display function;
    - `MSA` is deprecated; its conservation scores become functions.
    - `sequence` follows the same date as `NeighborhoodDF`: it moves
      into the library (#105), keeps working with warnings, and is
      removed at 1.0.0. `MSA`, which nothing uses outside `seq/`,
      follows the normal rule of ADR 0001 (removed in the release after
      its warning first ships).
    - Under ADR 0001 (PR #194), these warnings name 1.0.0 as the removal
      version. Every warning, including the one that says cursor output
      will become a plain table, ships in at least one published release
      before 1.0.0. Because ADR 0001 removes pre-1.0 deprecations after
      one release, keeping `NeighborhoodDF` and `sequence` until 1.0.0 is
      an extension under its point 5, recorded with this reason in the
      Deprecated section of each release that keeps them: lab scripts and
      notebooks depend on both classes, and the cursors only switch with
      #110.

    What users notice at 1.0.0, and what they do not:

    | Stays the same | Changes |
    |---|---|
    | Column names, their order, and access by name (`ndf['pid']`, `ndf.pid`) | The type: a plain `DataFrame`, so `isinstance(x, NeighborhoodDF)` is False |
    | Filters such as `query == 1` and `is_fragment == 0`, and `.sum()` of a flag | Methods: `ndf.neighbors()` becomes `ndf.rotifer.neighbors()` or `rotifer.genome.neighbors(ndf)` |
    | `plen`, with its current meaning | `query` and `is_fragment` are stored as booleans, so `to_csv` writes `True`/`False` instead of `1`/`0`, and `~ndf.is_fragment` finally gives the expected result instead of -1 and -2 |
    | Pandas operations: merge, groupby, plotting, Parquet | New columns at the end (`protein_fingerprint` and others) |

20. **Migration is proven, not promised.** Before a method is rewired,
    an equivalence test on golden data shows the new function gives the
    same table. The migration guide is a table of old and new snippets,
    and every row is run in CI.

## Alternatives considered

- **A: subclass DataFrame everywhere.** Rejected: a table still claims
  to be a neighborhood after losing needed columns, pandas updates can
  break it, and Rust or Polars cannot use it.
- **B: wrap a DataFrame in a class.** Rejected: every pandas operation
  must be forwarded, or users reach into `.df`.
- **Arrow types in memory everywhere.** Rejected after the prototype in
  Decision 3.
- **pyarrow optional.** Rejected: without it there is no Parquet and no
  single schema object, so schemas would be declared twice.
- **Polars as the main type.** Fast and close to Rust, but lab code is
  pandas; Decision 3 keeps the data one conversion away.
- **A schema library such as pandera.** A further dependency, without
  Arrow types.
- **A switch for new output** (`model=True` or a setting). Rejected:
  `conform(ndf, 'features')` already turns any `NeighborhoodDF` into a
  valid `features` table, so there is nothing to opt into, and a setting would make one script behave
  differently on two machines.
- **Do nothing.** The cursors, engine and Atlas would build on shapes
  known to break.

## Consequences

What users write, before and after:

| Task | Today | Proposed |
|---|---|---|
| Neighborhoods | `ndf.neighbors(before=3, after=3).compact_neighborhood(annotation='pfam')` | `compact(neighbors(ndf, before=3, after=3), annotation='pfam')`, or `ndf.rotifer.neighbors(...)`; the old call still works, with a warning |
| Family | `aln = sequence(accs); aln.align(); aln.slice(...)` | `aln = align(read('fam.fa', 'fasta')); aln[:, 40:180]` |
| Hits in context | `ndf.merge(read_hmmer(f), left_on='pid', right_on='sequence')` | `join(read(f, 'hmmer'), ndf)` |
| Save and reload | pickle, or Parquet that loses the class | `write_tables('run1/', features=ndf, hits=h)`; `read_tables('run1/')` returns plain tables |

Functions are shown without their module (`rotifer.io.read`,
`rotifer.genome.neighbors`, `rotifer.genome.compact`, `rotifer.seq.align`,
`rotifer.models.join`).

- Easier: one way to build, check, save and convert every model; joins
  across tables by fingerprint; Parquet, Polars, DuckDB, R and Rust read
  saved data as it is.
- Harder: rules are checked by `conform` and tests, not on every
  operation.
- Interop, expected: full with Arrow, Parquet, Polars, DuckDB and R
  (`arrow` package); good with Biopython, which needs `molecule`;
  limited for GFF3 and GenBank *writing*, which lose the gene–mRNA
  hierarchy and qualifiers that `features` does not keep (adapters say
  so); refget/VRS for contigs, MD5/CRC64 for protein databases; trees
  through the ete3, Biopython, DendroPy and ape adapters.
- New dependency: pyarrow moves from an optional extra to required,
  isolated as Decision 4 says.
- Changelog: `added` for new modules and functions, `deprecated` for
  the old classes, `breaking` only at removal, each removal under its
  own issue in #104. `plen` is not removed at 1.0.0; replacing it with
  separate stored lengths would need its own deprecation. Release notes
  say that `to_csv` of cursor output gains columns at the end, and at
  1.0.0 that the two flags are written as `True`/`False`.
- Tests: a shared fixture validates every model a test builds, and
  gives each public function and method that takes a table, legacy
  methods included, one test with Arrow-typed input; an idiom suite pins
  everyday pandas behaviour.

## Validation

This decision can change scientific results.

1. **Before acceptance: prototypes** (#105). Options A, B and C are
   built for `features` and `sequences` and measured on a few genomes
   saved as golden data (`test/` has none yet) and on a sample of 1,000
   genomes: build from `SeqRecord`s, `neighbors`, `compact`, filter,
   merge, concat, Parquet write and read, peak memory, conversion to
   Biopython and Polars, and the next pandas pre-release. Option C is
   also run with Arrow types in memory, to confirm Decision 3. Timings are
   the median of at least five runs. The ADR stands if option C is
   within 10% of option A in time and memory. The idiom suite (missing
   values in filters, negated masks, counting genes once across
   `internal_id`) passes. Fingerprints match the published refget test
   digests.
2. **In every migration pull request: equivalence.** The new function
   returns the same table as the old method on golden data that
   includes an origin-spanning feature, spliced and joined locations,
   pseudogenes, a frameshift, a plasmid and a GFF without FASTA.

## References

- {doc}`/contributing/data-model-inventory`: current models, design
  review, interop matrix and glossary.
- Martin Fowler, *Refactoring*, 2nd edition, 2018.
- E. Gamma, R. Helm, R. Johnson, J. Vlissides, *Design Patterns*, 1994.
- [GA4GH refget](https://ga4gh.github.io/refget/) and
  [GA4GH VRS computed identifiers](https://vrs.ga4gh.org/en/latest/conventions/computed_identifiers.html).
- [pandas: extending pandas](https://pandas.pydata.org/docs/development/extending.html);
  [Apache Arrow](https://arrow.apache.org/).
- Issues #55, #96, #104, #105, #110, #116, #139, #150, #181.
