#!/usr/bin/env python3
"""Tests for the one rule that builds Pfam architectures from hmmscan hits.

rotifer.devel.beta.hmmer.add_arch_to_df and
rotifer.devel.alpha.epsoares.add_arch_to_df used to build architectures
in two ways (one E-value pass at overlap_filter, or an E-value pass at
40% followed by a per-protein score pass written in Python); #174 makes
both call rotifer.devel.beta.hmmer.architectures.

What has to hold, and why:

  * architectures() is riu.architecture with the hmmer preset and a score
    pass at overlap_filter: the same as running the two filters by hand
  * the second pass matches the former per-protein loop
    (``_old_score_pass`` below) except where that loop measured lengths
    as end - start, one short for inclusive coordinates, so only hits
    close to the overlap limit may differ
  * both add_arch_to_df give the same columns for the same hits, with or
    without coordinates and per-source columns
  * neither modifies the caller's table, and epsoares with
    run_hmmscan=False no longer renames the caller's columns
  * proteins with no hit left get NaN, an empty hit table gives NaN
    columns, and the order of the hits does not change the result
    (hmmscan's workers return them in any order)
  * end to end: a real pyhmmer scan of a synthetic HMM gives the same
    architectures through both functions

Run under pytest (needs pyhmmer): PYTHONPATH=lib pytest test/devel/test_add_arch.py
"""

import numpy as np
import pandas as pd
import pytest

ph = pytest.importorskip('pyhmmer')

import rotifer.interval.utils as riu
import rotifer.devel.beta.hmmer as rdbh
import rotifer.devel.beta.sequence as rdbs
from rotifer.devel.alpha import epsoares as rdae

AMINO = 'ACDEFGHIKLMNPQRSTVWY'
SCAN = dict(workers=1, cpus_per_worker=1)


def _hits(seed, proteins=80):
    '''hmmscan-like hits with overlapping envelopes and two HMM files.'''
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(proteins):
        length = 600
        for _ in range(rng.integers(1, 7)):
            center, width = rng.integers(1, length), rng.integers(30, 150)
            for _ in range(rng.integers(1, 4)):
                start = max(1, center + rng.integers(-20, 21))
                log_e = -rng.uniform(1, 30)
                rows.append((f'p{p}', f'PF{rng.integers(0, 40):05d}', start,
                             start + width + rng.integers(-15, 16), 10.0 ** log_e,
                             -3 * log_e + rng.normal(0, 8) + 20,
                             rng.choice(['/db/pfam/Pfam-A.hmm', '/db/cdd/CDD.hmm'])))
    return pd.DataFrame(rows, columns=['sequence', 'model', 'estart', 'eend', 'evalue', 'score', 'source'])


def _proteins(hits):
    ids = sorted(hits.sequence.unique()) + ['nohit']
    return pd.DataFrame({'pid': ids, 'other': range(len(ids))})


def _old_score_pass(h, overlap_filter):
    '''The former epsoares second pass, one protein at a time.'''
    out = []
    for _, df in h.groupby('sequence', sort=False):
        df = df.sort_values('score', ascending=False).reset_index(drop=True)
        starts, ends = df.estart.to_numpy(), df.eend.to_numpy()
        lengths = ends - starts
        keep = np.ones(len(df), dtype=bool)
        for i in range(len(df)):
            if not keep[i]:
                continue
            ov = np.maximum(0, np.minimum(ends[i], ends) - np.maximum(starts[i], starts))
            ml = np.minimum(lengths[i], lengths)
            frac = np.zeros_like(ov, dtype=float)
            frac[ml > 0] = ov[ml > 0] / ml[ml > 0]
            mask = frac > overlap_filter
            mask[:i + 1] = False
            keep[mask] = False
        out.append(df[keep])
    return pd.concat(out, ignore_index=True)


@pytest.mark.parametrize('seed', range(4))
@pytest.mark.parametrize('overlap', [0.1, 0.3, 10])
def test_architectures_is_two_filters(seed, overlap):
    hits = _hits(seed)
    hmmer = riu.config['hmmer']
    first = riu.filter_nonoverlapping_regions(hits, **hmmer)
    second = riu.filter_nonoverlapping_regions(
        first, **{**hmmer, 'criteria': {'score': False}, 'maximum_overlap': overlap})
    expected = second.groupby('sequence').model.agg('+'.join)
    got = rdbh.architectures(hits, overlap_filter=overlap).set_index('sequence').architecture
    pd.testing.assert_series_equal(got, expected, check_names=False)


@pytest.mark.parametrize('seed', range(4))
def test_score_pass_matches_former_loop_away_from_the_limit(seed):
    '''
    Where the former loop and the new pass disagree, the overlap is within
    one residue of the limit: the only difference is end - start versus
    end - start + 1.
    '''
    hits = _hits(seed)
    first = riu.filter_nonoverlapping_regions(hits, **riu.config['hmmer'])
    old = _old_score_pass(first, 0.1).sort_values(['sequence', 'estart']).groupby('sequence').model.agg('+'.join)
    new = rdbh.architectures(hits).set_index('sequence').architecture
    differ = old.index[old != new.reindex(old.index)]
    assert len(differ) <= 0.05 * len(old)
    for protein in differ:
        rows = first[first.sequence == protein]
        s, e = rows.estart.to_numpy(), rows.eend.to_numpy()
        shared = np.minimum.outer(e, e) - np.maximum.outer(s, s) + 1
        length = e - s + 1
        limit = 0.1 * np.minimum.outer(length, length)
        near = np.abs(shared - limit) <= 2
        np.fill_diagonal(near, False)
        assert near.any(), protein


def test_filter_models_overlaps_keeps_its_output():
    '''One protein in, kept hits by decreasing score with a 0..n-1 index out.'''
    hits = pd.DataFrame({'estart': [1, 50, 55, 200], 'eend': [100, 150, 140, 260],
                         'score': [30.0, 80.0, 20.0, 50.0], 'model': list('ABCD')})
    out = rdae.filter_models_overlaps(hits, overlap_filter=0.1)
    assert out.model.tolist() == ['B', 'D']
    assert out.index.tolist() == [0, 1]
    assert rdae.filter_models_overlaps(hits.iloc[:0]).empty


@pytest.mark.parametrize('by_source', [False, True])
@pytest.mark.parametrize('coordinates', [False, True])
def test_both_functions_agree(by_source, coordinates):
    hits = _hits(11)
    proteins = _proteins(hits)
    beta = rdbh.add_arch_to_df(proteins, name='pfam', hits=hits, build_arch_by_source=by_source,
                               add_coordinates=coordinates)
    alpha = rdae.add_arch_to_df(proteins.merge(hits, left_on='pid', right_on='sequence', how='left'),
                                run_hmmscan=False, build_arch_by_source=by_source, add_coordinates=coordinates)
    new = [c for c in beta.columns if c not in proteins.columns]
    expected = 4 if by_source and coordinates else 2 if by_source or coordinates else 1
    assert len(new) == expected
    alpha = alpha.drop_duplicates('pid').set_index('pid')[new]
    pd.testing.assert_frame_equal(beta.set_index('pid')[new], alpha.loc[beta.pid])
    assert beta.set_index('pid').loc['nohit', new].isna().all()


def test_columns_and_values():
    hits = pd.DataFrame({'sequence': ['p1', 'p1', 'p1', 'p2'], 'model': ['A', 'B', 'C', 'D'],
                         'estart': [1, 58, 120, 10], 'eend': [60, 110, 200, 90],
                         'evalue': [1e-20, 1e-5, 1e-8, 0.5], 'score': [80.0, 30.0, 50.0, 2.0],
                         'source': '/x/Pfam-A.hmm'})
    df = pd.DataFrame({'pid': ['p1', 'p2']})
    out = rdbh.add_arch_to_df(df, hits=hits, add_coordinates=True)
    assert out.archtecture.tolist()[0] == 'A+B+C'
    assert out.archtecture_coord.tolist()[0] == 'A[1-60]+B[58-110]+C[120-200]'
    assert out.archtecture.isna().tolist() == [False, True]   # D fails the E-value filter
    out = rdbh.add_arch_to_df(df, hits=hits, build_arch_by_source=True, name='arch')
    assert out['arch_Pfam-A.hmm'].tolist()[0] == 'A+B+C'


def test_unrenamed_hits():
    '''hits straight from hmmscan(rename=False) are renamed, not modified.'''
    hits = _hits(2).rename(columns={'sequence': 'aln_target_name', 'model': 'aln_hmm_name',
                                    'evalue': 'i_evalue', 'estart': 'env_from', 'eend': 'env_to'})
    copy = hits.copy()
    proteins = _proteins(_hits(2))
    out = rdbh.add_arch_to_df(proteins, hits=hits)
    pd.testing.assert_frame_equal(hits, copy)
    ref = rdbh.add_arch_to_df(proteins, hits=_hits(2))
    pd.testing.assert_frame_equal(out, ref)


def test_hit_order_does_not_matter():
    hits = _hits(5)
    proteins = _proteins(hits)
    a = rdbh.add_arch_to_df(proteins, hits=hits, add_coordinates=True)
    b = rdbh.add_arch_to_df(proteins, hits=hits.sample(frac=1, random_state=1), add_coordinates=True)
    pd.testing.assert_frame_equal(a, b)


def test_inplace_and_no_side_effects():
    hits = _hits(6)
    proteins = _proteins(hits)
    copy = proteins.copy()
    out = rdbh.add_arch_to_df(proteins, hits=hits)
    pd.testing.assert_frame_equal(proteins, copy)
    assert rdbh.add_arch_to_df(proteins, hits=hits, inplace=True) is None
    pd.testing.assert_series_equal(proteins.archtecture, out.archtecture)


def test_epsoares_run_hmmscan_false_keeps_caller_columns():
    '''It used to rename the caller's aln_target_name, env_from, ... columns.'''
    hits = _hits(7).rename(columns={'model': 'aln_hmm_name', 'evalue': 'i_evalue',
                                    'estart': 'env_from', 'eend': 'env_to'})
    hits['pid'] = hits['sequence']
    columns = list(hits.columns)
    out = rdae.add_arch_to_df(hits, run_hmmscan=False, add_coordinates=False)
    assert list(hits.columns) == columns
    assert list(out.columns) == columns + ['pfam']
    assert rdae.add_arch_to_df(hits, run_hmmscan=False, inplace=True) is None
    assert list(hits.columns) == columns + ['pfam', 'pfam_coord']


@pytest.mark.parametrize('by_source', [False, True])
def test_no_hits_left(by_source, caplog):
    hits = _hits(3)
    proteins = _proteins(hits)
    out = rdbh.add_arch_to_df(proteins, hits=hits, evalue_filter=1e-40, add_coordinates=True,
                              build_arch_by_source=by_source)
    if not by_source:
        assert out.archtecture.isna().all() and out.archtecture_coord.isna().all()
    assert len(out) == len(proteins)
    empty = rdbh.add_arch_to_df(proteins, hits=hits.iloc[:0])
    assert empty.archtecture.isna().all()


# End to end, with a real scan

def _protein_family():
    '''Eight mutated copies of a random 120-residue domain, aligned.'''
    rng = np.random.default_rng(174)
    base = rng.choice(list(AMINO), 120)
    rows = []
    for i in range(8):
        seq = base.copy()
        mutate = rng.random(120) < 0.15
        seq[mutate] = rng.choice(list(AMINO), mutate.sum())
        rows.append((f'fam{i}', ''.join(seq)))
    return base, ''.join(f'>{n}\n{s}\n' for n, s in rows)


@pytest.fixture(scope='module')
def scan(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('arch')
    base, family = _protein_family()
    hmm = tmp / 'synthetic.hmm'
    rdbh.hmmbuild(rdbs.sequence(family), hmm_name='synthetic', save=str(hmm))
    # Pressed, like Pfam-A.hmm: epsoares.hmmscan cannot read unpressed files
    with ph.plan7.HMMFile(str(hmm)) as hmm_file:
        ph.hmmer.hmmpress(hmm_file, str(hmm))
    rng = np.random.default_rng(1)
    linker = lambda n: ''.join(rng.choice(list(AMINO), n))
    domain = ''.join(base)
    proteins = {'one': linker(40) + domain + linker(40),
                'two': linker(20) + domain + linker(30) + domain + linker(20),
                'none': linker(200)}
    fasta = tmp / 'proteins.fa'
    fasta.write_text(''.join(f'>{n}\n{s}\n' for n, s in proteins.items()))
    return dict(hmm=str(hmm), fasta=str(fasta), ids=list(proteins))


def test_end_to_end_both_functions(scan):
    df = pd.DataFrame({'pid': scan['ids']})
    beta = rdbh.add_arch_to_df(df, file=scan['fasta'], models_path=[scan['hmm']], name='pfam',
                               add_coordinates=True, **SCAN)
    alpha = rdae.add_arch_to_df(df, file=scan['fasta'], models_path=[scan['hmm']], **SCAN)
    assert beta.pfam.tolist()[:2] == ['synthetic', 'synthetic+synthetic']
    assert pd.isna(beta.pfam.tolist()[2])
    pd.testing.assert_frame_equal(beta, alpha)
