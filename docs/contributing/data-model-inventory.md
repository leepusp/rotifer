# Data model inventory and interop matrix

For whoever writes or reviews ADR 0011 (core data models, #105) and plans
the interop suite (#116). This page records what ROTIFER's data models are
today, who uses them and what is wrong with them, and what the library can
read and write. It describes the current state and makes no decisions; the
decisions belong in ADR 0011.

The survey covers `release/0.2.0` at commit `86b03a2`. The open wave 1
pull requests (#163, #166, #172, #174, #176, #132, #154, #161) are not
included, except where a note says so. Paths are relative to
`lib/rotifer/`.

## Summary

ROTIFER has three home-grown data models, one mixin shared by two of
them, and many plain tables. #105 compares three layouts for the future
models: option A subclasses `pd.DataFrame`, option B wraps a DataFrame
in a class, and option C keeps a plain DataFrame with a declared schema
and a pandas accessor.

| Model | Where | Kind | Status |
|---|---|---|---|
| `NeighborhoodDF` | `genome/data.py` | `pd.DataFrame` subclass (option A) | Library. Central: every genome and neighborhood cursor returns it. |
| `sequence` | `devel/beta/sequence.py` | Plain class wrapping a DataFrame in `.df` (option B) | Devel, but imported by four library modules. |
| `MSA` | `seq/alignment.py` | `pd.DataFrame` subclass with a column MultiIndex | Library, no users outside its own module. |
| `Annotatable` | `pipeline/__init__.py` | Mixin used by `NeighborhoodDF` and `sequence` | Broken; imports `devel/alpha`. |
| Cursor and parser tables | `db/*`, `io/*`, `interval/*`, `taxonomy/*` | Plain `pd.DataFrame` with a column list in a constant (close to option C) | Library. Schemas live in code constants, not in a shared schema. |

Already today the code base uses all three options:
A for `NeighborhoodDF` and `MSA`, B for `sequence`, and something close
to C for every parser and most cursors.

## NeighborhoodDF

**Holds:** one row per genome feature (CDS, gene, rRNA and so on) with
its location and context. 25 columns in `_column_dict`
(`genome/data.py:16`), each tagged with a group (`nucleotide`,
`location`, `block`, `feature`, `taxonomy`):
`nucleotide, start, end, strand, nlen, block_id, query, pid, type, plen,
locus, seq_type, assembly, gene, origin, topology, product, taxid,
organism, lineage, classification, feature_order, internal_id,
is_fragment, replaced`. Required: `assembly, nucleotide, start, end,
strand, type`. Sort order: `assembly, nucleotide, start, end, strand`.

**Built by:** `genome.utils.seqrecords_to_dataframe` (from Biopython
`SeqRecord`s parsed by `genome.io.parse` or `genome.io.gff`), and
directly by the SQLite cursor (`db/sql/sqlite3.py:619`).

**Methods:** `add_features`, `writer` / `_gi2operon`, `group_strand`,
`same_strand`, `value_counts_full`, `series_to_compact_frequency`,
`select_neighbors`, `compact_neighborhood`, `full_neighborhood`,
`boundaries`, `vicinity`, `neighbors`, `jaccard`.

**Users:** ten library modules (`db/methods.py`, `db/parallel.py`,
`db/local/__init__.py`, `db/sql/sqlite3.py`, `db/ncbi/__init__.py`,
`db/ncbi/entrez.py`, `db/ncbi/ftp.py`, `db/ncbi/mirror.py`,
`genome/utils.py`, `taxonomy/utils.py`) plus `devel/beta/blast.py`.
Four modules in `devel/alpha` also use it; that folder holds lab
members' personal codebases, which this page counts but does not
assess. Tests: `test/genome/test_compact*.py`,
`test/taxonomy/test_lineage.py` and
`test/taxonomy/test_lineage_equivalence.py` pin
`compact_neighborhood` and the lineage column. No test covers
`neighbors`, `vicinity`, `add_features`, `writer` or `jaccard`.

**Problems**

1. *Schema defined twice.* `genome/data.py:16` has 25 columns;
   `genome/utils.py:16` repeats the list without `replaced`. Nothing
   declares dtypes, and nothing checks the schema after construction.
2. *Subclass drift.* `_constructor` returns `NeighborhoodDF`, so every
   slice, merge and `pd.concat` result is a `NeighborhoodDF` even when it
   no longer has the required columns (checked: `d[['pid']]`,
   `d.merge(...)` and `pd.concat([d, d])` all stay `NeighborhoodDF`).
   `_metadata` carries `filterby` and the class constant
   `NDFProperties`.
3. *Data and behaviour mixed.* Analysis (`jaccard`, `compact_neighborhood`),
   formatting (`writer`, `_gi2operon`) and annotation (`Annotatable`) live
   on the model. `jaccard` needs a `c80e3` column that is not in the schema
   and imports `networkx` and `python-louvain` (the `network` extra).
4. *Broken methods.* `writer` reads `self._of`, which is only set when
   `of=` is passed; `output_format` is a named parameter that never
   reaches `kwargs`, so `writer()` and `writer(output_format=...)` raise
   `AttributeError`.
   `add_features` fails under pandas 3 and is removed by open PR #176
   (design question moved to #181).
5. *Identity.* Rows are identified by `pid` (an NCBI protein accession)
   plus `internal_id` and `feature_order`, which are positions that must
   be recomputed after any insertion. There is no sequence fingerprint;
   the same protein in two assemblies has no shared key except its
   accession.
6. *Import coupling.* `genome.data` imports `genome.utils`, which imports
   `genome.data` back inside a function, and `rotifer.pipeline`, whose
   `annotate` imports `devel/alpha` code. `compact_neighborhood` also
   imports a `devel/alpha` module (`genome/data.py:432`) for its Jupyter
   display. Importing `rotifer` at all creates `~/.rotifer`
   (`__init__.py:38`, #150; checked with a temporary `HOME`).

## sequence

**Holds:** a collection of sequences or a multiple sequence alignment.
The table is in `.df` with reserved columns
`id, sequence, length, type, description`; `type` is `sequence` for
real rows, and other values mark annotation rows (consensus, secondary
structure, PDB, HHpred), stored as strings of alignment length in the
`sequence` column. Extra columns are row annotations. The object also
keeps `name`, `input_format`, `file_path`, a `cursors` dict and, after
`fetch_neighbors`, a `NeighborhoodDF` in `.ndf`.

**Built from:** a path or a string (parsed with `SeqIO`), a stream, a
list of `SeqRecord`s, a list of accessions (fetched through the NCBI
cursor), a DataFrame or a Series.

**Methods (52, in 2,462 lines):** filtering and slicing, sorting (by a
tree through `ete3`), clustering (MMseqs2), consensus, adding HHpred, PDB
and DSSP, JPred and new sequences, alignment (FAMSA and others), trimming,
HH-suite searches, community detection, HTML, LaTeX and terminal views,
interactive editing, and export to FASTA, A3M, HMM, pickle and
`SeqRecord`s.

**Users:** library modules `db/sql/sqlite3.py`, `db/local/__init__.py`,
`io/dali.py` and `interval/utils.py` import it at module level;
`db/uniprot/webapi/idmapping.py` documents it as a parameter;
`devel/beta/blast.py` and `devel/beta/hmmer.py` use it throughout; nine
`devel/alpha` modules import it; so does the Snakemake script
`_data/share/snakemake/rps_from_acc/scripts/fasta.py`. Tests:
`test/devel/test_coordinates.py` and `test/devel/test_hmmer.py`. No
test covers reading and writing.

**Problems**

1. *A library model lives in devel.* Four library modules import
   `devel/beta` at module level, so the stable boundary is crossed in the
   wrong direction. #105 plans to move it into the library with a
   shim.
2. *Model, cursors and tools in one class.* Every `sequence()` builds an
   NCBI `GeneNeighborhoodCursor` and `FastaCursor`; with no local `nr`
   database each construction logs two errors and two critical messages
   from `db.local.easel`. The class also shells out to MMseqs2, FAMSA,
   HH-suite, DSSP and others.
3. *Mixed row kinds.* Sequences and per-column annotations share one
   table, separated only by `type`, so every operation must filter on it
   (`__len__` does).
4. *Identity.* `checksum` is an MD5 of the sorted sequences of the whole
   object. There is no per-sequence fingerprint.
5. *Small bugs seen while reading.* A sequence given as a string gets the
   name `<_io.StringIO object at …>` (it is named after wrapping);
   the DataFrame constructor assigns to a slice of the input
   (`self.df = input_data[['id','sequence']]` then sets columns);
   `__setitem__` sets attributes instead of rows.

## MSA

**Holds:** an alignment as a DataFrame with one column per alignment
position under a column MultiIndex (`sequence`, `_sequence_id`,
`other_information`), so numpy and pandas operations work per column.
Methods include slicing, hydrophobicity, consensus and six conservation
scores (`seq/conservation/*`).

**Users:** none outside `seq/`. No tests.

**Problems:** it duplicates `sequence` with a different layout (wide
character matrix rather than one string per row). `seq/alignment.py`
and the package directory `seq/alignment/` coexist; `IO` loads readers
from it by path. `seq/io/fasta.py` is a broken copy of
`seq/alignment/io/fasta.py` (it uses undefined names). The module calls
`warnings.filterwarnings("ignore")` at import (`seq/alignment.py:13`),
and again in `IO.__init__` and `MSA.__init__`, so importing it silences
warnings for the whole process.

## Annotatable

`pipeline/__init__.py` defines a mixin with `annotate(target, pipeline,
inplace)` that looks up `pipeline` (default `rpsblast`) as a function in
a `devel/alpha` module and calls it with the object. Its `__init__`
has no `self` parameter, but it never runs: `NeighborhoodDF` and
`sequence` do not call it, so the `results` attribute it would set never
exists (checked). The model layer therefore depends on personal
`devel/alpha` code through this method. #105 proposes an `annotate`
function instead; #181 holds the design question.

## Cursor outputs

Cursors (`db/`) are the producers of models. `db/methods.py` defines
six mixins (`SequenceCursor`, `IPGCursor`, `GenomeCursor`,
`GenomeFeaturesCursor`, `GeneNeighborhoodCursor`, `MappingCursor`), and
most backends combine one with a transport base (`BaseCursor`,
`SimpleParallelProcessCursor`, `SequentialDelegatorCursor`). The table
groups cursors by class name and output.

| Cursor class | Returns | Backends |
|---|---|---|
| `SequenceCursor` | `Bio.SeqRecord` | NCBI Entrez, NCBI delegator, UniProt web API and delegator |
| `FastaCursor` (uses the `SequenceCursor` mixin) | `SeqRecord` (FASTA only) | NCBI Entrez, NCBI delegator, UniProt; easel (`db/local/easel.py`, local FASTA files) has no mixin |
| `IPGCursor` | DataFrame: `id, ipg_source, nucleotide, start, stop, strand, pid, description, ipg_organism, strain, assembly` + `order, is_query, representative` | NCBI Entrez, NCBI delegator; the SQLite `IPGCursor` returns the same columns but uses the `SequenceCursor` mixin (`db/sql/sqlite3.py:698`) |
| `GenomeCursor` | `SeqRecord` (annotated genome) | NCBI FTP, NCBI mirror, NCBI delegator |
| `GenomeFeaturesCursor` | `NeighborhoodDF` | NCBI FTP, mirror, delegator |
| `GeneNeighborhoodCursor` | `NeighborhoodDF` | NCBI Entrez, FTP, mirror, SQLite, delegator (FTP and mirror build on the base class in `db/parallel.py`) |
| `MappingCursor` | DataFrame: `source, source_type, accession, target, target_type` | UniProt web API, mirror, SQLite, ClickHouse, delegator |
| `TaxonomyCursor` (no mixin) | DataFrame: `taxid, organism, superkingdom, lineage, classification, alternative_taxids` (Entrez); other columns in UniProt and ete3 backends | NCBI Entrez, NCBI delegator, UniProt, ete3 |

Problems: the IPG column lists are copied between `db/ncbi/entrez.py:308`
and `db/sql/sqlite3.py:737`; IPG uses `stop` where `NeighborhoodDF` uses
`end`; taxonomy columns differ by backend; sequence cursors return
Biopython objects while every other kind returns a table. Cursor details
belong to #111 and #110; they are listed here because they decide which
models exist.

## Parser and analysis tables

Every parser returns a plain DataFrame with its columns in a module
constant. These are standard output schemas in the sense of
{doc}`adr` ("When an ADR is required", item 2), but no schema is shared
between them.

| Table | Columns | Where |
|---|---|---|
| BLAST hits | `hit_name, query_name, hit_start, hit_end, evalue, query_coverage, query_start, query_end, iteration, bits, hit_length` (+ `query_length, hit_coverage`) | `io/blast.py:45` |
| HMMER hits | `sequence, model, start, end, evalue, cov, qstart, qend, iteration, score, talilen, qlen, estart, eend, program`, with `DTYPES` | `io/hmmer.py:36` |
| HH-suite hits | `query, hit, qstart, qend, evalue, qcov, hstart, hend, aligned_cols, score, …` | `io/hhsuite.py:14` |
| Phobius regions | `sequence, domain, start, end, evalue` | `io/phobius.py:17` |
| Domain architectures | `ID, architecture, regions, evalue` | `interval/architecture.py` |
| Lineage | adds `lineage` to any table with `classification` | `taxonomy/utils.py:147` |
| YAML blocks | DataFrame read from and written to YAML with Markdown tables | `pandas/yaml_blocks.py` |

The same concept has different names across tables: the protein is
`pid`, `id`, `ID`, `sequence`, `hit_name`, `query` or `accession`; the
region end is `end`, `stop`, `hit_end` or `qend`. `io/blast.py`,
`io/hmmer.py` and `io/phobius.py` declare dtypes; the other tables and
both models do not.

## Cross-cutting findings for ADR 0011

1. **No universal key.** Proteins are joined by accession strings whose
   column name changes per table. No module computes a sequence
   fingerprint, so there is no "one identity per gene" yet.
2. **No shared schema.** Column lists are constants scattered across
   modules, duplicated in places, with dtypes only for three parsers,
   and never validated. No schema-check code exists yet.
3. **Models are not data-only.** Both central models own cursors,
   analyses, external tool calls and views. Decoupling (#105) touches
   most of their methods.
4. **Dependency direction is inverted.** Library modules import
   `devel/beta`; the model mixin and `compact_neighborhood` import
   `devel/alpha`.
5. **No columnar or Arrow layout.** Arrow is used only inside
   `db/uniprot/mirror.py` and `pandas/` as a speed-up; no model is
   exposed as Arrow, and nothing writes Parquet. Embeddings, structures
   (pLDDT, PAE) and family or representative storage have no model at
   all.
6. **Thin test cover.** Outside `compact_neighborhood`, lineage and the
   parsers' golden tests, the models' behaviour is not pinned:
   `NeighborhoodDF.neighbors`/`vicinity` and `sequence` I/O have no
   tests.
7. **Behaviour the current users rely on:** NeighborhoodDF construction
   from `SeqRecord`s and from SQL rows,
   `neighbors`/`vicinity`/`compact_neighborhood`, lineage, the users
   listed above, `sequence` output (FASTA, A3M) and the annotation-row
   mechanism. Pandas upgrades already cost something: `add_features`
   broke under pandas 3.

## Interop matrix

Status: **yes** means supported in the library; **devel** means only in
`devel/beta`; **partial** means a narrow or untested path; **no** means
nothing found. "Into" and "from" name the ROTIFER object. No entry has a
round-trip test; the only round-trip tests in the repository are in
`test/pandas/` (`test_yaml_blocks.py` and `test_to_blocks.py`), for
YAML blocks and block headers.

### Libraries

| Library | Read into ROTIFER | Write from ROTIFER | Notes |
|---|---|---|---|
| Biopython `SeqIO` / `SeqRecord` | yes: `genome.io.parse` → `SeqRecord` → `NeighborhoodDF`; cursors return `SeqRecord`; devel: `sequence(list_of_SeqRecords)` | devel: `sequence.to_seqrecords` | Main bridge today. |
| Biopython `Align` / `AlignIO` | devel: `sequence` parses alignments with `SeqIO`, not `AlignIO` | devel: `sequence.to_bioalign` → `MultipleSeqAlignment` | |
| Biopython `Phylo` | partial: `tools/alignments.py` reads leaf names only | no | |
| Biopython `PDB` | devel: `sequence.add_pdb` (PDB parser, DSSP) | no | No structure model. |
| Cogent3 | no | no | #116 task (was #117). |
| scikit-bio | no | no | |
| Biotite, gemmi | no | no | |
| ete3 | partial: taxonomy (`db/local/ete3.py`, registered as a backend in `db/uniprot/__init__.py`); devel: tree ordering in `sequence.sort` | no | |
| DendroPy | no | no | |
| pandas | yes: all models are or wrap DataFrames | yes | |
| Polars | no | no | |
| Arrow | no (internal speed-up only) | no | |
| DuckDB | no | no | |
| networkx | partial: `NeighborhoodDF.jaccard` builds a graph internally | no | |
| R: Bioconductor, ape | no | no | No `rpy2`, no R-oriented exports. |

### Formats

| Format | Read | Write | Notes |
|---|---|---|---|
| FASTA | yes: `SeqIO` via `genome.io`, `MSA`, cursors; devel: `sequence` | partial: `tools/domains.py:39`, `io.dalidat.dat2fasta`; devel: `sequence.to_file` | |
| GenBank | yes: `genome.io.parse` → `NeighborhoodDF` | no | Assembly from `DBLINK` or file name. |
| EMBL | partial: any `SeqIO` format passes through `genome.io.parse`; untested | no | |
| GFF3 | partial: `genome.io.gff` (BCBio) needs a `##FASTA` section and fails with `IndexError` without one | no | |
| Stockholm, Clustal | devel, untested: `SeqIO` format name passed to `sequence` | devel: `SeqIO` format name | |
| A3M | no | devel: `sequence.to_a3m` | |
| Newick | partial: leaf names (`Phylo`), ordering (ete3, devel) | no | |
| PDB | devel: `sequence.add_pdb` | no | |
| mmCIF | no | no | |
| BLAST text (pairwise, PSI-BLAST) | yes: `io.blast.read_blast` | no | |
| BLAST tabular (`-outfmt 6/7`), XML | no | no | |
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

There is none. Every reader takes its format from the caller. The only
automatic choices are compression by extension (`io.open_input`,
`io/fileinput.py`), the output format by extension in
`sequence.to_file` (`.pkl`, `.a3m`, `.hmm`), the HMMER program from its
header, and the UniProt resource from the accession string.

### Dependencies

Declared extras cover Biopython, BCBio-GFF, pyarrow, ete3, networkx and
python-louvain. None of Cogent3, scikit-bio, Biotite, gemmi, DendroPy,
Polars, DuckDB or rpy2 is declared or imported. `devel` code uses
`pyhmmer` and `igraph`, which are not declared.

## Gaps

- **Write side is almost empty.** Apart from FASTA, A3M (devel) and YAML
  blocks, ROTIFER cannot hand its tables back to other tools in their
  formats.
- **Tabular tool outputs** (BLAST `-outfmt 6/7`, HMMER `tblout` and
  `domtblout`, MMseqs2, Foldseek) have no readers.
- **Columnar interchange** (Arrow, Parquet, Polars, DuckDB) has no
  support, and its shape depends on the layout ADR 0011 chooses.
- **Trees, structures and R** have no model in ROTIFER.
