"""Where the time goes, and what other routes to the same table cost.
usage: routes.py SIZE
Prints medians of 5 runs (seconds) for: the Python parse loop alone, the Rust
parse alone, the level 2 Rust call, the DataFrame built from its columns, and
reading the same table back from Parquet and from a TSV (BLAST tabular-like)."""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # data/ sits next to bench/
import sys, time, statistics, tempfile
sys.path.insert(0, os.path.join(ROOT, 'bench'))
import pandas as pd
import rotifer_core_proto as core
from rotifer.io import blast
from rust_blast import read_blast_level2

size = int(sys.argv[1])
f = os.path.join(ROOT, 'data', f'blast_{size}.txt')

def median(fn, runs=5):
    times = []
    for _ in range(runs):
        t = time.perf_counter(); fn(); times.append(time.perf_counter() - t)
    return round(statistics.median(times), 3)

def python_parse():
    with open(f) as handle:
        for _ in blast.parse_blast_text(handle):
            pass

columns = core.read_blast_columns(f)
table = read_blast_level2(f)
tmp = tempfile.mkdtemp()
parquet, tsv = os.path.join(tmp, 't.parquet'), os.path.join(tmp, 't.tsv')
table.to_parquet(parquet)
table.to_csv(tsv, sep='\t', index=False, header=False)
print('rows', len(table))
print('python parse_blast_text loop', median(python_parse))
print('rust parse_hsps (level 1 parse, to lists)', median(lambda: core.parse_hsps(f)))
print('rust read_blast_columns (level 2, to lists)', median(lambda: core.read_blast_columns(f)))
print('DataFrame from level 2 lists', median(lambda: pd.DataFrame(columns)))
print('parquet read', median(lambda: pd.read_parquet(parquet)), 'MB', os.path.getsize(parquet) // 2**20)
print('tsv read, pandas C engine', median(lambda: pd.read_csv(tsv, sep='\t', header=None)))
print('tsv read, pyarrow engine', median(lambda: pd.read_csv(tsv, sep='\t', header=None, engine='pyarrow')))
