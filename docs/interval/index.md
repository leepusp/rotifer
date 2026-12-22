# Intervals and architectures

The `rotifer.interval` package works with sequence regions in pandas
DataFrames. For HMMER, HH-suite and architecture tables,
`rotifer.interval.utils` keeps the best non-overlapping regions of each
sequence (`filter_nonoverlapping_regions`) and joins them into Pfam-style
architectures (`architecture`), with the column names and ranking rules
of each format in `config`. Underneath, `select_regions` picks the best
non-overlapping set of regions. `domain2architecture` writes the kept
regions as a domain architecture: names joined by `+`, as in `A+B`,
with nested regions in brackets, as in `A[B]`. `architecture2table`
expands an architecture table back to one row per region. The
`domain2architecture` and `architecture2table` shell commands are
documented on the {doc}`command line tools page </cli/index>`.

## Modules

::::{grid} 1 2 2 3
:gutter: 3

:::{grid-item-card} {iconify}`tabler:layout-columns` Region selection
:link: /api/generated/rotifer.interval.architecture
:link-type: doc

Select regions, load domain tables, and build or expand domain
architectures.
:::

:::{grid-item-card} {iconify}`tabler:arrows-split` Interval utilities
:link: /api/generated/rotifer.interval.utils
:link-type: doc

Filter regions and build architectures with the `config` presets
(`hmmer`, `hhsuite`, `archtsv`), and find the gaps between regions.
:::
::::

## Quickstart

Every example runs offline with pandas and NumPy.

::::{tab-set}

:::{tab-item} Pfam architectures

Keep the best hits of each protein with the `hmmer` preset and join them
in coordinate order. `coordinates=True` adds each hit's envelope. B
overlaps A by 11 residues, below 40% of B's 51, so it is kept:

```python
import pandas as pd
import rotifer.interval.utils as riu

hits = pd.DataFrame({
    "sequence": ["p1", "p1", "p2"],
    "model": ["A", "B", "C"],
    "estart": [1, 50, 5],
    "eend": [60, 100, 80],
    "evalue": [1e-10, 1e-5, 1e-4],
})

print(riu.architecture(hits, **riu.config["hmmer"], coordinates=True).to_dict("records"))
# [{'sequence': 'p1', 'architecture': 'A+B', 'coordinates': 'A[1-60]+B[50-100]'},
#  {'sequence': 'p2', 'architecture': 'C', 'coordinates': 'C[5-80]'}]
```
:::

:::{tab-item} Select regions

A has the lowest E-value and is kept first. B overlaps A by 11
residues, more than 40% of B's 20, so the default drops B. C does not
overlap A. Raising the limit to 15 residues keeps all three:

```python
import pandas as pd
from rotifer.interval.architecture import select_regions

regions = pd.DataFrame({
    "sequence": ["p1", "p1", "p1"],
    "domain": ["A", "B", "C"],
    "start": [1, 50, 70],
    "end": [60, 69, 120],
    "evalue": [1e-10, 1e-5, 1e-3],
})

print(select_regions(regions)["domain"].tolist())
# ['A', 'C']
print(select_regions(regions, overlap=15)["domain"].tolist())
# ['A', 'B', 'C']
```
:::

:::{tab-item} Architectures

With a residue overlap limit, a region nested inside another can stay.
Here B lies inside A, and C follows both:

```python
import pandas as pd
from rotifer.interval.architecture import domain2architecture

regions = pd.DataFrame({
    "sequence": ["p1", "p1", "p1"],
    "domain": ["A", "B", "C"],
    "start": [1, 20, 70],
    "end": [60, 40, 120],
    "evalue": [1e-10, 1e-5, 1e-3],
})

architectures = domain2architecture(regions, overlap="30")
print(architectures[["ID", "architecture"]].to_dict("records"))
# [{'ID': 'p1', 'architecture': 'A[B]+C'}]
```

The result also has `regions` and `evalue` columns. Use `read_regions`
to load headerless domain tables from file names, lists, open files, or
compressed files. `architecture_table` accepts regions that are already
loaded and filtered.
:::

:::{tab-item} Gaps

`complement` merges overlapping regions before listing the gaps. The
`length` column gives each sequence length, so the trailing gap is
included:

```python
import pandas as pd
from rotifer.interval.utils import complement

regions = pd.DataFrame({
    "ID": ["s1", "s1", "s1"],
    "start": [10, 20, 50],
    "end": [30, 25, 80],
    "length": [100, 100, 100],
})

gaps = complement(regions)
print(gaps.to_dict("records"))
# [{'ID': 's1', 'start': 1, 'end': 9, 'length': 9},
#  {'ID': 's1', 'start': 31, 'end': 49, 'length': 19},
#  {'ID': 's1', 'start': 81, 'end': 100, 'length': 20}]
```
:::
::::

## Presets

`rotifer.interval.utils.config` holds the arguments of
`filter_nonoverlapping_regions` and `architecture` for common table
formats. Each preset allows 40% overlap (`maximum_overlap=0.4`). Unpack
one, overriding any key: `riu.architecture(df, **riu.config["hmmer"])`
or `riu.architecture(df, **{**riu.config["hmmer"], "maximum_overlap": 10})`.
The user's rotifer configuration can change the defaults.

```{list-table}
:class: sphinx-datatable
:header-rows: 1

* - Preset
  - reference
  - collapse
  - start / end
  - Ranking
  - Use for
* - `hmmer`
  - `sequence`
  - `model`
  - `estart` / `eend`
  - Lowest `evalue`, then longest region
  - `hmmer2table`, `rotifer.io.search` or `devel.beta.hmmer.hmmscan` output
* - `hhsuite`
  - `query`
  - `hit`
  - `qstart` / `qend`
  - Largest `sum_probs`, `probability`, `score`, then longest region
  - HH-suite tables
* - `archtsv`
  - `ID`
  - `domain`
  - `start` / `end`
  - Lowest `evalue`, then longest region
  - Expanded architecture tables
```

`maximum_overlap` below 1 is a fraction of the shorter region; from 1 up
it is a number of residues. A region inside a kept region is always
dropped.

`architecture` also takes:

```{list-table}
:header-rows: 1

* - Option
  - Effect
* - `refine`
  - Further selection passes on the regions the previous pass kept: a
    dict (or a list of dicts) with `criteria` and/or `maximum_overlap`.
* - `coordinates`
  - Also return `coordinates`, e.g. `HTH[1-120]+TPR[240-300]`.
```

## Options

The main options of `select_regions` are:

```{list-table}
:class: sphinx-datatable
:header-rows: 1

* - Option
  - Default
  - Meaning
* - `reference`
  - `'sequence'`
  - Column or columns naming the sequence of each region.
* - `domain`
  - `None`
  - Region-name column used by `ignore_overlap`. Uses `domain` when present, otherwise `model`.
* - `start`, `end`
  - `'start'`, `'end'`
  - Columns with inclusive region coordinates.
* - `criteria`
  - `None`
  - Ranking columns in precedence order, mapped to `True` for smallest first or `False` for largest first. `'region_length'` means `end - start + 1`, unless `df` already has a `region_length` column. The default is lowest `evalue`, then longest, then smallest start.
* - `by_length`
  - `False`
  - Rank longest regions first. Cannot be combined with `criteria`.
* - `overlap`
  - `0.4`
  - A float is a fraction of the shorter region, an int is a number of residues, and a string is read as written. Limits are exclusive.
* - `nested`
  - `True`
  - Allow a region inside a kept region when the overlap limit allows it. `False` always drops contained regions.
* - `ignore_overlap`
  - `()`
  - Domain names that are always kept and never drop another region. `'all'` keeps every region.
```

After the ranking criteria, ties go to the smallest start and then input
order. The result keeps all columns and the original index, sorted by
reference, numeric start, and numeric end.

## Common patterns

Override one argument of a preset without changing `config`. The
default fraction drops B here; allowing 10 shared residues keeps it:

```python
import pandas as pd
import rotifer.interval.utils as riu

regions = pd.DataFrame({
    "sequence": ["p1", "p1"],
    "model": ["A", "B"],
    "estart": [1, 52],
    "eend": [60, 71],
    "evalue": [1e-10, 1e-5],
})

print(riu.filter_nonoverlapping_regions(regions, **riu.config["hmmer"])["model"].tolist())
# ['A']
options = {**riu.config["hmmer"], "maximum_overlap": 10}
print(riu.filter_nonoverlapping_regions(regions, **options)["model"].tolist())
# ['A', 'B']
```

Rank by region length instead of E-value:

```python
import pandas as pd
from rotifer.interval.architecture import select_regions

regions = pd.DataFrame({
    "sequence": ["p1", "p1"],
    "domain": ["A", "B"],
    "start": [1, 10],
    "end": [20, 100],
    "evalue": [1e-10, 1e-5],
})

print(select_regions(regions)["domain"].tolist())
# ['A']
print(select_regions(regions, by_length=True)["domain"].tolist())
# ['B']
```

Compare a fractional limit with a residue limit. A float, or a string
with a decimal point or a negative exponent such as `'1e-2'`, is a fraction; an integer or integer string is a
number of residues:

```python
import pandas as pd
from rotifer.interval.architecture import select_regions

regions = pd.DataFrame({
    "sequence": ["p1", "p1", "p1"],
    "domain": ["A", "B", "C"],
    "start": [1, 50, 70],
    "end": [60, 69, 120],
    "evalue": [1e-10, 1e-5, 1e-3],
})

print(select_regions(regions, overlap=0.4)["domain"].tolist())
# ['A', 'C']
print(select_regions(regions, overlap="15")["domain"].tolist())
# ['A', 'B', 'C']
```

List domains in `ignore_overlap` to always keep them. They never cause
another region to be dropped either:

```python
import pandas as pd
from rotifer.interval.architecture import select_regions

regions = pd.DataFrame({
    "sequence": ["p1", "p1", "p1"],
    "domain": ["A", "B", "C"],
    "start": [1, 50, 70],
    "end": [60, 69, 120],
    "evalue": [1e-10, 1e-5, 1e-3],
})

kept = select_regions(regions, ignore_overlap=["B"])
print(kept["domain"].tolist())
# ['A', 'B', 'C']
```

Build an architecture and expand it back to one row per region:

```python
import pandas as pd
from rotifer.interval.architecture import architecture2table, domain2architecture

regions = pd.DataFrame({
    "sequence": ["p1", "p1", "p1"],
    "domain": ["A", "B", "C"],
    "start": [1, 20, 70],
    "end": [60, 40, 120],
    "evalue": [1e-10, 1e-5, 1e-3],
})

architectures = domain2architecture(regions, overlap="30")
expanded = architecture2table(architectures)
print(architectures["architecture"].tolist())
# ['A[B]+C']
print(expanded[["ID", "domain", "start", "end"]].to_dict("records"))
# [{'ID': 'p1', 'domain': 'A', 'start': 1, 'end': 60},
#  {'ID': 'p1', 'domain': 'B', 'start': 20, 'end': 40},
#  {'ID': 'p1', 'domain': 'C', 'start': 70, 'end': 120}]
```

The expanded table uses `TABLE_COLUMNS`: `ID`, `domain`, `start`, `end`,
and `evalue`.

## Pfam architectures in devel code

`rotifer.devel.beta.hmmer.add_arch_to_df` and
`rotifer.devel.alpha.epsoares.add_arch_to_df` build architectures the
same way, through `rotifer.devel.beta.hmmer.architectures`:

1. keep the best hits of each protein by E-value, then length, allowing
   40% overlap (`riu.config["hmmer"]`);
2. resolve the hits left by score, allowing `overlap_filter` (default
   0.1) of overlap.

```python
riu.architecture(hits, **riu.config["hmmer"],
                 refine={"criteria": {"score": False}, "maximum_overlap": 0.1})
```

## Future work

Robson proposed libraries for working with intervals; evaluating them
for `rotifer.interval` is tracked in
[issue #182](https://github.com/leepusp/rotifer/issues/182).
