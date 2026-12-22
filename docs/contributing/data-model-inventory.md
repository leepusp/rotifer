# Data models today

This page is for anyone who will write, review or build on
{doc}`ADR 0011 </adr/0011-core-data-models>`, the decision about
ROTIFER's core data models (#105), or on the interop suite (#116). You do
not need to know pandas internals or software design jargon to read it:
each technical term is explained the first time it appears.

The page answers three questions about the code as it is now:

1. What data models does ROTIFER have, who uses them, and what goes
   wrong with them?
2. What do two standard books on software design say about these
   problems?
3. Which other tools and file formats can ROTIFER read and write?

It describes the current code and makes no decisions; the proposal is
in ADR 0011. The survey covers `release/0.2.0` at commit `86b03a2`.
Pull requests still under review that refactor modules (#163, #166,
#172, #174, #176, #132, #154, #161) are not included unless a note
says so. Paths are relative to
`lib/rotifer/`.

## Words used on this page

Data model
: The shape in which a program keeps a kind of data, for example "a
  genome is a table with one row per gene". Every function that reads
  or writes that data depends on the shape.

DataFrame
: A table in [pandas](https://pandas.pydata.org/), the Python table
  library: named columns, one row per record.

Schema
: The written list of a table's columns, with the type of each column
  and which ones may not be empty.

Subclass, wrapper
: Two ways to build a new type on top of an existing one. A subclass
  *is* the old type with extras (a `NeighborhoodDF` is a DataFrame). A
  wrapper *has* the old type inside it (a `sequence` object keeps a
  DataFrame in its `.df` attribute).

Cursor
: ROTIFER's name for an object that fetches data from one source, such
  as NCBI, UniProt or a local database, and returns it as Python
  objects.

Fingerprint
: A short code computed from a sequence's letters, so the same sequence
  always gets the same code, wherever it came from. It gives one
  identity per sequence.

Round trip
: Converting data to another tool's format and back, and checking that
  nothing changed.

Columnar layout, Apache Arrow, Parquet
: A columnar layout stores a table column by column instead of row by
  row, which makes scanning one column fast and compresses well.
  [Apache Arrow](https://arrow.apache.org/) is the standard columnar
  layout in memory, shared by pandas, Polars, DuckDB, R and Rust
  without copying; Parquet is its standard file format.

Delegator
: A cursor that asks several sources in turn and passes on only what
  each one could not find.

Golden data
: Saved inputs and expected outputs that tests compare against, so a
  change in results is noticed.

Code smell, refactoring, design pattern
: Terms from the two books in the section
  [Design review](#design-review). A *code smell* is a surface sign that
  the design has a deeper problem. A *refactoring* is a small change to
  the structure of code that keeps its behaviour. A *design pattern* is a
  named, well-tested solution to a design problem that keeps coming back.

## Summary

ROTIFER keeps its data in three home-grown models, one helper class
shared by two of them, and many plain tables.

| Model | Where | Built as | Status |
|---|---|---|---|
| `NeighborhoodDF` | `genome/data.py` | DataFrame subclass | Library. Every genome and gene-neighborhood cursor returns it. |
| `sequence` | `devel/beta/sequence.py` | Wrapper around a DataFrame | Unstable (`devel`) code, yet four library modules import it. |
| `MSA` | `seq/alignment.py` | DataFrame subclass, one column per alignment position | Library, but nothing else uses it. |
| `Annotatable` | `pipeline/__init__.py` | Helper class (a *mixin*) that `NeighborhoodDF` and `sequence` inherit | Broken, and depends on personal `devel/alpha` code. |
| Cursor and parser tables | `db/*`, `io/*`, `interval/*`, `taxonomy/*` | Plain DataFrames; the column names live in a constant in each module | Library. No shared schema. |

#105 compares three ways to build the future models. **Option A**
subclasses DataFrame. **Option B** wraps a DataFrame in a class.
**Option C** keeps a plain DataFrame, declares its schema, and adds
behaviour through functions and a pandas *accessor* (a named group of
methods, such as `df.str`, that pandas attaches to every DataFrame).
ROTIFER already uses all three: A for `NeighborhoodDF` and `MSA`, B for
`sequence`, and something close to C for every parser and most cursors.

The main findings, explained in the sections below:

- No model stores a per-sequence fingerprint. Tables are joined by accession
  strings, and the column holding them has a different name in almost
  every table.
- No schema is written down in one place, and nothing checks one.
- The models carry far more than data: database access, external
  programs, plots and analyses.
- Stable library code depends on unstable `devel` code, which is the
  wrong direction.
- Nothing uses a columnar layout such as Apache Arrow, and nothing
  writes Parquet. Structures, embeddings and protein families have no
  model at all.
- ROTIFER reads many formats but can write almost none of them.

## The models

### NeighborhoodDF: genome features

**What it holds.** One row per feature of a genome (a gene, a protein-
coding region, an RNA), with where it sits and what surrounds it. The
25 columns are in `_column_dict` (`genome/data.py:16`):
`nucleotide, start, end, strand, nlen, block_id, query, pid, type,
plen, locus, seq_type, assembly, gene, origin, topology, product, taxid,
organism, lineage, classification, feature_order, internal_id,
is_fragment, replaced`. Six columns are required (`assembly, nucleotide,
start, end, strand, type`), and rows are sorted by `assembly,
nucleotide, start, end, strand`. A *block* (`block_id`) is a stretch of
neighboring genes around a gene of interest (`query`).

**How it is built.** `genome.utils.seqrecords_to_dataframe` turns
Biopython `SeqRecord` objects (read by `genome.io.parse` or
`genome.io.gff`) into a `NeighborhoodDF`. The SQLite cursor builds one
straight from database rows (`db/sql/sqlite3.py:619`).

**What it can do.** 13 methods: `add_features`, `writer` (with
`_gi2operon`), `group_strand`, `same_strand`, `value_counts_full`,
`series_to_compact_frequency`, `select_neighbors`,
`compact_neighborhood`, `full_neighborhood`, `boundaries`, `vicinity`,
`neighbors`, `jaccard`. Inside the library, `neighbors` has three
callers outside its class; `same_strand` and `value_counts_full` are
called only by other methods of the class; `full_neighborhood`,
`jaccard` and `series_to_compact_frequency` have no callers at all
(notebooks outside the repository may still use them).

**Who uses it.** Ten library modules (`db/methods.py`, `db/parallel.py`,
`db/local/__init__.py`, `db/sql/sqlite3.py`, `db/ncbi/__init__.py`,
`db/ncbi/entrez.py`, `db/ncbi/ftp.py`, `db/ncbi/mirror.py`,
`genome/utils.py`, `taxonomy/utils.py`) plus `devel/beta/blast.py`.
Four modules in `devel/alpha` also use it; that folder holds lab
members' personal code, which this page counts but does not assess.
Tests: `test/genome/test_compact*.py`, `test/taxonomy/test_lineage.py`
and `test/taxonomy/test_lineage_equivalence.py` fix the expected output
of `compact_neighborhood` and of the lineage column. No test covers
`neighbors`, `vicinity`, `add_features`, `writer` or `jaccard`.

**What goes wrong.**

1. *The column list exists twice.* `genome/data.py:16` lists 25
   columns; `genome/utils.py:16` repeats the list without `replaced`.
   Nothing says which type each column has, and nothing checks the
   columns after a table is built.
2. *Every result claims to be a NeighborhoodDF.* pandas lets a subclass
   choose the type of its results. `NeighborhoodDF` asks for itself, so
   a selection of one column, a merge or a `pd.concat` all return a
   `NeighborhoodDF`, even when the required columns are gone (checked
   with `d[['pid']]`, `d.merge(...)` and `pd.concat([d, d])`).
3. *Data and unrelated jobs live together.* The class holds data,
   analyses (`jaccard`, `compact_neighborhood`), text output (`writer`,
   `_gi2operon`) and annotation (`Annotatable`). `jaccard` needs a
   column called `c80e3` that is not in the column list, and it imports
   `networkx` and `python-louvain`.
4. *Two methods do not work.* `writer` only works when called as
   `writer(of=...)`; the usual calls, `writer()` and
   `writer(output_format=...)`, fail with `AttributeError` because the
   attribute `_of` they need is never set.
   `add_features` fails under pandas 3; open PR #176 removes it and #181
   holds the design question.
5. *No stable identity.* A row is identified by `pid` (an NCBI protein
   accession) plus `internal_id` and `feature_order`, which are
   positions and must be recomputed whenever a row is added. The same
   protein in two genomes shares nothing but its accession.
6. *Imports go the wrong way and do too much.* `genome.data` imports
   `genome.utils`, which imports `genome.data` back inside a function.
   It also imports `rotifer.pipeline`, whose `annotate` imports
   `devel/alpha` code, and `compact_neighborhood` imports a
   `devel/alpha` module for its Jupyter display.
   Importing `rotifer` at all creates `~/.rotifer` (`__init__.py:38`,
   #150; checked with a temporary home directory).

### sequence: sequences and alignments

**What it holds.** A set of sequences, aligned or not. The table is in
`.df`, with reserved columns `id, sequence, length, type, description`.
`type` is `sequence` for real sequences; other values mark rows that
hold *annotations of alignment columns* (a consensus, a secondary
structure, a PDB or HHpred match), stored as text as long as the
alignment. Any extra column annotates whole sequences (a cluster, an
organism). The object also keeps `name`, `input_format`, `file_path`,
a `cursors` dictionary and, after `fetch_neighbors`, a `NeighborhoodDF`
in `.ndf`.

**How it is built.** From a path or a text string (read with Biopython
`SeqIO`), an open file, a list of `SeqRecord`s, a list of accessions
(downloaded through the NCBI cursor), a DataFrame or a pandas Series.

**What it can do.** 52 methods in 2,462 lines: select, slice and sort
(including by a tree, through `ete3`); cluster (MMseqs2); compute a
consensus; add HHpred, PDB, DSSP and JPred results; add and align
sequences (FAMSA and others); trim; run HH-suite searches; detect
communities; show the alignment as HTML, LaTeX or terminal text; edit it
interactively; and save it as FASTA, A3M, HMM, pickle or `SeqRecord`s.

**Who uses it.** Four library modules import it when they load:
`db/sql/sqlite3.py`, `db/local/__init__.py`, `io/dali.py` and
`interval/utils.py`. `db/uniprot/webapi/idmapping.py` names it in a
docstring. `devel/beta/blast.py` and `devel/beta/hmmer.py` use it
throughout, nine `devel/alpha` modules import it, and so does the
Snakemake script `_data/share/snakemake/rps_from_acc/scripts/fasta.py`.
Tests: `test/devel/test_coordinates.py` and `test/devel/test_hmmer.py`.
No test covers reading or writing files.

**What goes wrong.**

1. *A core model lives in unstable code.* Four library modules import
   `devel/beta`, so stable code depends on code that may change at any
   time. #105 plans to move `sequence` into the library, with a
   *deprecation shim* (a stand-in at the old import path that warns and
   forwards to the new one).
2. *One class does everything.* Every new `sequence()` creates an NCBI
   `GeneNeighborhoodCursor` and `FastaCursor`; with no local `nr`
   database, each one logs two errors and two critical messages from
   `db.local.easel`. The class also runs MMseqs2, FAMSA, HH-suite,
   DSSP and other programs.
3. *Two kinds of row share one table.* Sequences and column annotations
   are told apart only by `type`, so every operation must remember to
   filter on it (`__len__` does).
4. *Identity covers the whole set, not each sequence.* `checksum` is an
   MD5 of all sequences together. There is no per-sequence fingerprint.
   The only per-sequence checksum in the library is the CRC64 that
   `db/methods.py:544` computes to look a sequence up in UniProt; it is
   not stored in any model.
5. *Small bugs found while reading.* A sequence given as a text string
   is named `<_io.StringIO object at …>`, because the name is taken after
   the string is wrapped. `__setitem__` sets object attributes instead
   of rows.

### MSA: alignments as a character grid

**What it holds.** An alignment as a grid: one row per sequence and one
column per alignment position, grouped under three column labels
(`sequence`, `_sequence_id`, `other_information`), so a calculation can
run over a whole position at once. Methods slice, compute
hydrophobicity and consensus, and score conservation in six ways
(`seq/conservation/*`).

**Who uses it.** Nothing outside `seq/`. No tests.

**What goes wrong.** It stores the same thing as `sequence` in a
different shape. The module `seq/alignment.py` and a folder
`seq/alignment/` with the same name exist side by side, and `IO` loads
readers from the folder by path. `seq/io/fasta.py` is a broken copy of
`seq/alignment/io/fasta.py` (it uses names that are never defined). The
module turns off all Python warnings for the whole program when it is
imported (`seq/alignment.py:13`) and again in `IO.__init__` and
`MSA.__init__`.

### Annotatable: the shared annotate method

`pipeline/__init__.py` defines `annotate(target, pipeline, inplace)`.
It looks up a function named after `pipeline` (default `rpsblast`) in a
`devel/alpha` module and calls it with the object. Its `__init__` lacks
the `self` parameter, but it never runs, because neither
`NeighborhoodDF` nor `sequence` calls it; so the `results` attribute it
would create never exists (checked). Through this method the model layer
depends on personal `devel/alpha` code. If `__init__` ever ran, it
would fail with `NameError`. #105 proposes a plain
`annotate` function instead; #181 holds the design question.

### Cursor outputs

Cursors (`db/`) are where models come from. `db/methods.py` defines six
mixins, one per kind of output: `SequenceCursor`, `IPGCursor`,
`GenomeCursor`, `GenomeFeaturesCursor`, `GeneNeighborhoodCursor` and
`MappingCursor`. Most cursors inherit one of them plus one "transport"
class that decides how data is fetched (`BaseCursor`,
`SimpleParallelProcessCursor` or `SequentialDelegatorCursor`), and some
inherit three classes at once.

| Cursor class | Returns | Sources |
|---|---|---|
| `SequenceCursor` | Biopython `SeqRecord` | NCBI Entrez, NCBI (combined), UniProt web API, UniProt (combined) |
| `FastaCursor` (uses the `SequenceCursor` mixin) | `SeqRecord`, FASTA only | NCBI Entrez, NCBI (combined), UniProt; the local `easel` cursor (`db/local/easel.py`) has no mixin |
| `IPGCursor` | DataFrame: `id, ipg_source, nucleotide, start, stop, strand, pid, description, ipg_organism, strain, assembly`, plus `order, is_query, representative` | NCBI Entrez, NCBI (combined); the SQLite `IPGCursor` returns the same columns but uses the `SequenceCursor` mixin (`db/sql/sqlite3.py:698`) |
| `GenomeCursor` | `SeqRecord` (a whole annotated genome) | NCBI FTP, NCBI mirror, NCBI (combined) |
| `GenomeFeaturesCursor` | `NeighborhoodDF` | NCBI FTP, mirror, combined |
| `GeneNeighborhoodCursor` | `NeighborhoodDF` | NCBI Entrez, FTP, mirror, SQLite, combined (FTP and mirror build on a base class in `db/parallel.py`) |
| `MappingCursor` | DataFrame: `source, source_type, accession, target, target_type` | UniProt web API, mirror, SQLite, ClickHouse, combined |
| `TaxonomyCursor` (no mixin) | DataFrame: `taxid, organism, superkingdom, lineage, classification, alternative_taxids` (Entrez); other columns from UniProt and ete3 | NCBI Entrez, NCBI (combined), UniProt, ete3 |

"Combined" sources are *delegators*: they ask several sources in turn
and pass on what each one could not find. What goes wrong: the IPG
column list is copied between `db/ncbi/entrez.py:308` and
`db/sql/sqlite3.py:737`; IPG calls the end of a region `stop` where
`NeighborhoodDF` calls it `end`; taxonomy columns change with the
source; and sequence cursors return Biopython objects while every other
kind returns a table. Cursor work itself belongs to #111 and #110; it is
listed here because cursors decide which models exist.

### Parser and analysis tables

Every parser of a tool's output returns a plain DataFrame whose columns
are listed in a constant in its module.

| Table | Columns | Where |
|---|---|---|
| BLAST hits | `hit_name, query_name, hit_start, hit_end, evalue, query_coverage, query_start, query_end, iteration, bits, hit_length` (+ `query_length, hit_coverage`) | `io/blast.py:45` |
| HMMER hits | `sequence, model, start, end, evalue, cov, qstart, qend, iteration, score, talilen, qlen, estart, eend, program` | `io/hmmer.py:36` |
| HH-suite hits | `query, hit, qstart, qend, evalue, qcov, hstart, hend, aligned_cols, score, …` | `io/hhsuite.py:14` |
| Phobius regions | `sequence, domain, start, end, evalue` | `io/phobius.py:17` |
| Domain architectures | `ID, architecture, regions, evalue` | `interval/architecture.py` |
| Lineage | adds `lineage` to any table with a `classification` column | `taxonomy/utils.py:147` |
| YAML blocks | a DataFrame saved as YAML with Markdown tables, and read back | `pandas/yaml_blocks.py` |

These tables are output formats other code relies on, which
{doc}`adr` ("When an ADR is required", item 2) treats as decisions; yet
they share no schema. The same idea has many names: the protein is
`pid`, `id`, `ID`, `sequence`, `hit_name`, `query` or `accession`, and
the end of a region is `end`, `stop`, `hit_end` or `qend`. Only
`io/blast.py`, `io/hmmer.py` and `io/phobius.py` declare column types.

(design-review)=
## Design review

This section reads the findings above through two standard books:

- Martin Fowler, *Refactoring: Improving the Design of Existing Code*,
  2nd edition (2018). It names common code smells and gives, for each,
  small safe steps (refactorings) that remove it while behaviour stays
  the same, checked by tests before and after each step.
- Erich Gamma, Richard Helm, Ralph Johnson and John Vlissides
  ("Gang of Four", GoF), *Design Patterns: Elements of Reusable
  Object-Oriented Software* (1994). It catalogues 23 patterns and two
  principles: *program to an interface, not an implementation*, and
  *favor object composition over class inheritance* (build a type by
  putting objects inside it, not by inheriting from them).

Names in *italics* below are the books' own names, so readers can look
them up.

### Code smells (Fowler)

| Smell | In plain words | Where it shows | Refactoring the book gives |
|---|---|---|---|
| *Large Class* | One class does too many jobs | `sequence` (52 methods, 2,462 lines); `NeighborhoodDF` (13 methods mixing analysis, output and annotation) | *Extract Class*, *Move Function* |
| *Divergent Change* | One class changes for many unrelated reasons | `sequence` changes when NCBI access, HH-suite, plotting or file formats change | *Split Phase*, *Extract Class*, *Move Function* |
| *Shotgun Surgery* | One change forces edits in many places | Adding a column to genome features means editing two column lists and every cursor that builds one | *Move Function*, *Combine Functions into Class* (one place that defines the table) |
| *Duplicated Code* | The same code in two places | Column lists (`genome/data.py:16`, `genome/utils.py:16`); IPG columns (`entrez.py:308`, `sqlite3.py:737`); `seq/io/fasta.py` and `seq/alignment/io/fasta.py` | *Extract Function*, *Slide Statements* |
| *Primitive Obsession* | Plain strings stand in for real concepts | Protein identity is a bare accession string, with no type and no fingerprint | *Replace Primitive with Object* |
| *Data Clumps* | The same group of values always travels together | `nucleotide, start, end, strand` in genome features, IPG and hit tables, under different names | *Extract Class*, then *Introduce Parameter Object* (one shared "location" definition) |
| *Mysterious Name* | A name that does not say what it means | `pid`, `c80e3`, `talilen`; the protein column has seven names | *Rename Variable*, *Rename Field* |
| *Temporary Field* | A field set only in some cases | `NeighborhoodDF._of` (why `writer()` fails), `sequence.ndf` | *Extract Class*, *Introduce Special Case* |
| *Refused Bequest* | A subclass inherits behaviour that does not fit it | `NeighborhoodDF` inherits every DataFrame method, and results that lose the required columns still claim the type | *Replace Superclass with Delegate* |
| *Insider Trading* (1st edition: *Inappropriate Intimacy*) | Modules that know too much about each other | Library code imports `devel/beta`; the model layer imports `devel/alpha`; `genome.data` and `genome.utils` import each other | *Move Function*, *Hide Delegate* |
| *Alternative Classes with Different Interfaces* | Two classes do the same job in different ways | `sequence` and `MSA` both store alignments | *Change Function Declaration*, *Extract Superclass*, or keep one |
| *Speculative Generality* | Hooks built for needs that never came | The `Annotatable` mixin, whose `results` store is never created and whose only use is a lookup into `devel` code | *Collapse Hierarchy*, *Inline Function* |
| Dead code (the book's refactoring *Remove Dead Code*) | Code nobody calls | `full_neighborhood`, `jaccard`, `series_to_compact_frequency`; `MSA` | *Remove Dead Code* (after a deprecation period) |
| *Global Data* | A change in one place silently affects all others | `warnings.filterwarnings("ignore")` at import; creating `~/.rotifer` at import | *Encapsulate Variable*; move the side effect into an explicit call |

The book's first rule applies before any of these steps: **write tests
that fix the current behaviour first**, then change the structure in
small steps, running the tests after each one. Today the behaviour of
`neighbors`, `vicinity` and `sequence` file I/O is not fixed by any
test.

### Design patterns (GoF)

Some patterns are already in the code, under other names:

- *Chain of Responsibility*: `SequentialDelegatorCursor` asks each
  source in turn and passes on only what is still missing. The same
  idea fits the four levels of instant results (cache, Atlas, fast
  approximation, exact computation).
- *Template Method*: `BaseCursor` fixes the steps every cursor follows
  (`parse_ids`, the missing-entry registry) and lets each source fill
  in `fetchone`, `fetchall` and `getids`.
- The cursor mixins separate *what* is returned (the `methods`
  mixins) from *how* it is fetched (the transport classes). GoF would
  do this with *Bridge*, which keeps the two apart by composition;
  ROTIFER does it by inheriting both, sometimes three classes at once,
  which is harder to follow and to test.

Others match the problems above:

| Pattern | What it does | Problem it addresses |
|---|---|---|
| Composition over inheritance (principle) | Keep a DataFrame as data and add behaviour from outside | *Refused Bequest* in `NeighborhoodDF` and `MSA`: subclassing pandas makes every result claim the type |
| *Strategy* | Make a family of algorithms interchangeable behind one interface | `annotate` picks an algorithm by looking up a name in a `devel/alpha` module; a declared table of annotators would remove that dependency |
| *Adapter* | Convert one interface into another that clients expect | Interop: one converter per outside library (Biopython, Cogent3, Polars…), each tested by a round trip, keeps foreign types out of the models |
| *Builder* | Put the steps that construct a complex object in one place | Genome features are built in several places, each recomputing `internal_id` and `feature_order` |
| Like *Flyweight* | Share one object for many equal values | One identity per sequence: equal sequences share one fingerprint and are stored once (in a table, one row per fingerprint) |
| *Proxy* | Stand in for an object that is expensive to load | Large data such as structure files and PAE matrices can stay on disk or in the cloud until needed |
| *Command* | Turn an operation into an object that can be run, queued, logged or undone | "Each operation defined once" as CLI command, app action, pipeline step and AI tool |

Patterns are tools, not goals. The GoF book itself warns against
adding a pattern before the problem it solves is present; this list
only records where a known problem matches a known solution.

## Interop matrix

How to read it: **yes** means the library supports it; **devel** means
only unstable `devel/beta` code does; **partial** means a narrow or
untested path; **no** means nothing was found. "Read" is from the
outside tool into a ROTIFER object; "write" is the other way. No entry
has a round-trip test; the only round-trip tests in the repository are
in `test/pandas/` (`test_yaml_blocks.py` and `test_to_blocks.py`), for
YAML blocks and block headers.

### Libraries

| Library | Read into ROTIFER | Write from ROTIFER | Notes |
|---|---|---|---|
| Biopython `SeqIO` / `SeqRecord` | yes: `genome.io.parse` → `SeqRecord` → `NeighborhoodDF`; cursors return `SeqRecord`; devel: `sequence(list_of_SeqRecords)` | devel: `sequence.to_seqrecords` | The main bridge today. |
| Biopython `Align` / `AlignIO` | devel: `sequence` reads alignments with `SeqIO`, not `AlignIO` | devel: `sequence.to_bioalign` → `MultipleSeqAlignment` | |
| Biopython `Phylo` | partial: `tools/alignments.py` reads leaf names only | no | |
| Biopython `PDB` | devel: `sequence.add_pdb` (PDB parser, DSSP) | no | No structure model. |
| Cogent3 | no | no | #116 task (was #117). |
| scikit-bio | no | no | |
| Biotite, gemmi | no | no | |
| ete3 | partial: taxonomy (`db/local/ete3.py`, used as a source by `db/uniprot/__init__.py`); devel: ordering by a tree in `sequence.sort` | no | |
| DendroPy | no | no | |
| pandas | yes: every model is or contains a DataFrame | yes | |
| Polars | no | no | |
| Apache Arrow | no (used only internally to speed up text handling) | no | |
| DuckDB | no | no | |
| networkx | partial: `NeighborhoodDF.jaccard` builds a graph internally | no | |
| R: Bioconductor, ape | no | no | No `rpy2`, no exports aimed at R. |

### File formats

| Format | Read | Write | Notes |
|---|---|---|---|
| FASTA | yes: `SeqIO` through `genome.io`, `MSA`, cursors; devel: `sequence` | partial: `tools/domains.py:39`, `io.dalidat.dat2fasta`; devel: `sequence.to_file` | |
| GenBank | yes: `genome.io.parse` → `SeqRecord`, then `seqrecords_to_dataframe` → `NeighborhoodDF` | no | Assembly taken from `DBLINK` or the file name. |
| EMBL | partial: any `SeqIO` format passes through `genome.io.parse`; untested | no | |
| GFF3 | partial: `genome.io.gff` (BCBio) needs a `##FASTA` section and fails with `IndexError` without one | no | |
| Stockholm, Clustal | devel, untested: format name passed to `SeqIO` by `sequence` | devel: same | |
| A3M | no | devel: `sequence.to_a3m` | |
| Newick (trees) | partial: leaf names (`Phylo`), ordering (ete3, devel) | no | |
| PDB | devel: `sequence.add_pdb` | no | |
| mmCIF | no | no | |
| BLAST text (pairwise, PSI-BLAST) | yes: `io.blast.read_blast` | no | |
| BLAST tables (`-outfmt 6/7`), XML | no | no | |
| HMMER text | yes: `io.hmmer.read_hmmer` | no | |
| HMMER `tblout`, `domtblout` | no | no | |
| HH-suite `.hhr` | yes: `io.hhsuite` | no | |
| MMseqs2 (`.m8`, cluster TSV) | devel: read with `pd.read_csv` inside `sequence` | no | |
| Foldseek | no | no | |
| DaliLite | yes: `io.dalidat`, `io.dali` (the latter returns a devel `sequence`) | `io.dalidat.dat2fasta` | |
| Phobius | yes: `io.phobius` | no | |
| Parquet | no | no | |
| YAML blocks | yes: `pandas.yaml_blocks` | yes | Has round-trip tests. |

### Format detection

ROTIFER never guesses a file's format; every reader is told the format
by its caller. The only automatic choices are: decompression by file
extension (`io.open_input`, `io/fileinput.py`), the output format by
extension in `sequence.to_file` (`.pkl`, `.a3m`, `.hmm`), the HMMER
program from its header line, and the UniProt resource from the shape of
the accession.

### Dependencies

Optional extras in `pyproject.toml` cover Biopython, BCBio-GFF, pyarrow,
ete3, networkx and python-louvain. Cogent3, scikit-bio, Biotite, gemmi,
DendroPy, Polars, DuckDB and rpy2 are neither declared nor imported.
`devel` code uses `pyhmmer` and `igraph`, which are not declared.

## Gaps

- **Almost nothing can be written out.** Apart from FASTA, A3M (devel)
  and YAML blocks, ROTIFER cannot hand its tables back to other tools in
  their own formats.
- **Common tabular tool outputs have no readers:** BLAST `-outfmt 6/7`,
  HMMER `tblout` and `domtblout`, MMseqs2 and Foldseek.
- **No columnar exchange** with Arrow, Parquet, Polars or DuckDB; its
  shape depends on the layout ADR 0011 chooses.
- **Trees, structures and R** have no model in ROTIFER.
