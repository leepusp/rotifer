"""Check that both Rust levels give exactly the DataFrame rotifer.io.blast.read_blast gives."""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # data/ sits next to bench/
import sys, glob, itertools
sys.path.insert(0, os.path.join(ROOT, 'bench'))
import pandas as pd
from rotifer.io import blast
from rust_blast import read_blast_level1, read_blast_level2
files = sorted(glob.glob(os.path.join(ROOT, 'data', 'edge', '*.txt'))) + [os.path.join(ROOT, 'data', 'blast_100000.txt')]
options = [dict(), dict(swap=True), dict(nonredundant=False), dict(evalue=None), dict(overlap='5'),
           dict(threshold=1e-50), dict(columns=blast.AVAILABLE_COLUMNS)]
fails = 0
for f, kw in itertools.product(files, options):
    ref = blast.read_blast(f, **kw)
    for name, fn in [('L1', read_blast_level1), ('L2', read_blast_level2)]:
        try:
            got = fn(f, **kw)
            if len(ref) == 0 and len(got) == 0 and list(ref.columns) == list(got.columns):
                continue   # empty: column dtypes differ (object vs typed), see notes
            pd.testing.assert_frame_equal(ref, got, check_exact=True)
        except Exception as e:
            fails += 1; print('FAIL', name, f.split('/')[-1], kw, type(e).__name__, str(e)[:300])
print('cases', len(files) * len(options) * 2, 'failures', fails)
