"""Median wall time of RUNS calls in one process, and the process's peak RSS
(imports included; the baseline after imports is printed too).
usage: speed.py METHOD SIZE [RUNS]   (METHOD: python | level1 | level2)"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # data/ sits next to bench/
import sys, time, json, resource, statistics
sys.path.insert(0, os.path.join(ROOT, 'bench'))
method, size = sys.argv[1], int(sys.argv[2])
from rotifer.io import blast
from rust_blast import read_blast_level1, read_blast_level2
f = os.path.join(ROOT, 'data', f'blast_{size}.txt')
fn = {'python': blast.read_blast, 'level1': read_blast_level1, 'level2': read_blast_level2}[method]
base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
runs = int(sys.argv[3]) if len(sys.argv) > 3 else 5
times = []
for _ in range(runs):
    t = time.perf_counter(); df = fn(f); times.append(time.perf_counter() - t); del df
print(json.dumps(dict(method=method, size=size, median_s=round(statistics.median(times), 3),
      min_s=round(min(times), 3), runs=runs, peak_rss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024),
      baseline_rss_mb=round(base))))
