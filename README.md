<a href="https://leepusp.github.io/rotifer/"><img src="https://raw.githubusercontent.com/leepusp/rotifer/master/docs/_static/readme/hero.png" alt="The rotifer website: Genomics made easy" width="100%"></a>

# ROTIFER

Rapid Open-source Tools and Infrastructure For data Exploration and Research

ROTIFER is a toolkit for comparative genomics and the analysis of
biological sequences. It's a set of Python libraries for building
data analysis pipelines, plus command-line tools built on top of them.

## What it does

- Fetching biological data. `rotifer.db` gives NCBI, UniProt and local
  mirrors the same cursor interface. You can ask for one accession or
  thousands; the cursor batches the requests, retries failures and records
  what it could not find.
- Genomic context. `acc2operon` and `rotifer.genome` collect the genes
  around a protein and turn them into tables.
- Domains and alignments. `hmmer2table`, `hhsuite2table` and `blast2table`
  turn search output into tables, and `domain2architecture` builds domain
  architectures from them.

## Documentation

The documentation lives at <https://leepusp.github.io/rotifer/>. The
install steps below are also on its
[install page](https://leepusp.github.io/rotifer/install.html).

## Installation

ROTIFER needs Python 3.11 or newer.

<!-- docs/install.md includes the text between the install markers -->
<!-- install-start -->

### Python library only

```Bash
pip install "rotifer[all]"
```

`rotifer[all]` installs every optional dependency. To keep the install small,
pick only the groups you need instead (e.g. `rotifer[seq,db]`):

| extra | for |
|-------|-----|
| `seq` | `rotifer.seq`, `rotifer.genome` |
| `db` | `rotifer.db`, `rotifer.alchemy` |
| `viz` | `rotifer.cluster` and plots |
| `network` | neighborhood graphs in `rotifer.genome` |
| `cli` | the Python tools in `bin/` |

pip also installs the commands ported from Perl (`hmmer2table`,
`blast2table`, `rrsw`, `domain2architecture`, ...). Some of them run
external programs, such as HMMER or Phobius, that you install separately.

### Full toolset (library, command line tools and their programs)

The tools in `bin/` call external programs (BLAST, HMMER, MMseqs2, ...) that
pip cannot install. `environment.yml` installs them with conda, plus the
library in editable mode:

```Bash
git clone https://github.com/leepusp/rotifer.git
cd rotifer
conda env create -f environment.yml
conda activate rotifer
```

Then put the tools on your `PATH`, e.g. in
`$CONDA_PREFIX/etc/conda/activate.d/rotifer.sh`:

```Bash
export PATH="/path/to/rotifer/bin:$PATH"
```

<!-- install-end -->

## Examples

### Collect identical protein groups (IPGs) for many protein IDs

```python
from rotifer.db.ncbi import entrez
ic = entrez.IPGCursor(progress=True, batch_size=200)
for df in ic.fetchone([query_list]):
    if os.path.exists("ipg.tsv"):
        df.to_csv("ipg.tsv", sep="\t", index=False, mode="a", header=False)
    else:
        df.to_csv("ipg.tsv", sep="\t", index=False)
ipg = pd.read_csv('ipg.tsv',sep="\t")
```

Afterwards, check `ic.missing` for IDs that returned no IPG. You can try to
collect those with `SequenceCursor` and `ic._seqrecords_to_ipg`.

### Collect the assembly reports

```python
from rotifer.db import ncbi
assembly_reports = ncbi.assemblies(taxonomy=True)
```

### Count proteins with taxonomy, by merging IPGs with the assembly reports

```python
assembly_reports.query('assembly in @ipg.assembly.to_list()').merge(ipg, on='assembly').pid.nunique()
```

### Turn on debug logging

```python
import rotifer
rotifer.logger.setLevel(rotifer.logging.DEBUG)
```

## License

ROTIFER is distributed under the BSD 3-Clause License. See the
[license page](https://leepusp.github.io/rotifer/licensing/index.html) in
the documentation.

## Credits

Made at

<a href="https://leep.icb.usp.br">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/leepusp/rotifer/master/docs/_static/brand/psel-lockup-horizontal-reverse.svg">
  <img src="https://raw.githubusercontent.com/leepusp/rotifer/master/docs/_static/brand/psel-lockup-horizontal-color.svg" alt="psel, the Protein Structure and Evolution Laboratory, ICB, Universidade de São Paulo" height="48">
</picture>
</a>
