"""Time one candidate in a fresh process; print JSON {name,size,wall_s,peak_rss_mb,baseline_rss_mb}.
usage: candidates.py NAME SIZE [--profile]"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # data/ sits next to bench/
import sys, time, json, resource, random, os
D = os.path.join(ROOT, 'data')
name, size = sys.argv[1], int(sys.argv[2]); prof = "--profile" in sys.argv
import numpy as np, pandas as pd
import rotifer
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
def ndf(n, seed=3, raw=False):
    r = np.random.default_rng(seed)
    per = 10                                   # genes per block
    nb = n // per
    d = pd.DataFrame({
      'assembly': np.repeat(np.arange(nb // 50 + 1), per * 50)[:n].astype(str),
      'nucleotide': np.repeat(np.arange(nb // 5 + 1), per * 5)[:n].astype(str),
      'start': np.tile(np.arange(per) * 1000, nb)[:n], 'end': np.tile(np.arange(per) * 1000 + 900, nb)[:n],
      'strand': r.choice([1, -1], n, p=[.6, .4]), 'type': 'CDS',
      'block_id': np.repeat(np.arange(nb), per)[:n],
      'pid': ['WP_%09d.1' % i for i in range(n)],
      'plen': r.integers(80, 900, n),
      'pfam': r.choice(['AAA_9', 'HATPase_c+HisKA', 'Response_reg', 'GGDEF', None, 'EAL'], n),
      'c80e3': r.integers(0, 5000, n),
      'lineage': 'Bacteria; X', 'organism': 'Escherichia coli', 'seq_type': 'chromosome', 'classification': 'Bacteria'})
    d['query'] = (np.tile(np.arange(per), nb)[:n] == 5).astype(int)
    d['internal_id'] = np.arange(n); d['feature_order'] = np.tile(np.arange(per), nb)[:n]
    d['is_fragment'] = False; d['topology']='linear'; d['nlen']=10**6; d['taxid']=562; d['gene']=None; d['locus']=None; d['product']='x'; d['replaced']=None
    if raw:   # raw genome table: 100 genes per nucleotide, monotonic coordinates, one query per 25 genes, no blocks
        i = np.arange(n); pos = i % 100
        d['nucleotide'] = (i // 100).astype(str); d['assembly'] = (i // 10000).astype(str)
        d['start'] = pos * 1000; d['end'] = pos * 1000 + 900; d['query'] = (pos % 25 == 12).astype(int)
        d['feature_order'] = pos; d['block_id'] = 0
    from rotifer.genome.data import NeighborhoodDF
    return NeighborhoodDF(d)
def domtab(n, seed=4):
    r = np.random.default_rng(seed); ns = n // 2
    s = r.integers(1, 800, n); 
    return pd.DataFrame({'sequence': ['WP_%09d.1' % i for i in r.integers(0, ns, n)],
        'domain': ['PF%05d' % i for i in r.integers(0, 3000, n)], 'start': s, 'end': s + r.integers(30, 200, n),
        'evalue': 10 ** r.uniform(-30, -3, n)})
def seqs(n, seed=5):
    r = random.Random(seed); aa = "ACDEFGHIKLMNPQRSTVWY"
    return ["".join(r.choices(aa, k=r.randint(150, 450))) for _ in range(n)]

def make():
    from rotifer.io import blast, hmmer
    from rotifer.interval import architecture as arch, utils as iu
    if name == "blast_read":   f = D + f"/blast_{size}.txt"; return lambda: blast.read_blast(f)
    if name == "hmmer_read":   f = D + f"/hmmer_{size}.txt"; return lambda: hmmer.read_hmmer(f)
    if name == "domain2architecture": t = domtab(size); return lambda: arch.domain2architecture(t)
    if name == "filter_nonoverlapping_regions":
        t = domtab(size).rename(columns={'sequence':'sequence'}); 
        return lambda: iu.filter_nonoverlapping_regions(t, reference='sequence', start='start', end='end',
                          maximum_overlap=0.4, criteria={'evalue': True, 'region_length': False})
    if name.startswith("ndf_"):
        op = name[4:]; n = ndf(size, raw=op in ('neighbors','vicinity','to_network'))
        if op == "compact": return lambda: n.compact(annotation='pfam')
        if op == "neighbors": return lambda: n.neighbors(before=3, after=3)
        if op == "vicinity": return lambda: n.vicinity(before=3, after=3)
        if op == "to_blocks":
            from rotifer.pandas import to_blocks
            return lambda: to_blocks(n, groupby='block_id', columns=['pid','pfam','organism'], stats={'pid':'nunique'}, sortrows=False)
        if op == "to_network":
            from rotifer.pandas import to_network
            return lambda: to_network(n.neighbors(before=3, after=3), strand=False, replace={'zzz':'zzz'}) if False else to_network(n, strand=True, replace={'zzz':'zzz'})
    if name == "seq_md5":
        s = seqs(size); import hashlib
        return lambda: [hashlib.md5(x.encode()).hexdigest() for x in s]
    if name == "seq_crc64":
        s = seqs(size); from Bio.SeqUtils.CheckSum import crc64
        return lambda: [crc64(x) for x in s]
    raise SystemExit("unknown " + name)

fn = make(); base = rss()
if prof:
    import cProfile, pstats
    p = cProfile.Profile(); p.enable(); fn(); p.disable()
    pstats.Stats(p).sort_stats("tottime").print_stats(12); sys.exit()
t = time.perf_counter(); out = fn(); wall = time.perf_counter() - t
print(json.dumps(dict(name=name, size=size, wall_s=round(wall, 2), peak_rss_mb=round(rss()), baseline_rss_mb=round(base),
      rows_out=len(out) if hasattr(out, '__len__') else None)))
