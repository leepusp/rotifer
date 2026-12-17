"""
rotifer.interval.utils against its pre-#174 code, for every way the code
base calls it, and the new architecture options.

What has to hold, and why:

- Every call of ``filter_nonoverlapping_regions`` and ``architecture`` in
  lib/ keeps the regions and architectures it got before #174. The calls
  are listed in ``CALLS`` with the file that makes them; each runs on
  seeded tables and is compared with ``_reference_utils``, a copy of the
  old code. The tables have no complete ties (the old code broke them by
  sort order, the new code by the smallest start), and the old index is
  dropped (the new code keeps the input labels).
- The filter and ``architecture`` together give the same architecture
  strings as before, also on proteins with hundreds of domains.
- ``refine`` runs further passes on what the previous pass kept, the same
  as calling the filter again; ``coordinates`` writes each region as
  ``name[start-end]``.
- Missing references, empty tables and bad arguments give an empty result
  or a clear error, never a crash in the middle.

Run under pytest: PYTHONPATH=lib pytest test/interval/test_callsites.py
"""

import numpy as np
import pandas as pd
import pytest

import rotifer.interval.utils as riu
import _reference_utils as old

def _hmmscan(seed, proteins=60, repeat=None):
    """
    hmmscan-like hits: 1 to 8 domains per protein, each hit by 1 to 4
    models with nearby envelopes, so hits overlap a lot. E-values and
    scores are continuous (no ties); score falls as E-value rises, with
    noise, as in real searches. ``repeat`` adds a protein with that many
    tandem domains.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(proteins):
        domains = repeat if (repeat and p == 0) else rng.integers(1, 9)
        length = max(300, domains * 60)
        for _ in range(domains):
            center, width = rng.integers(1, length), rng.integers(30, 150)
            for _ in range(rng.integers(1, 5)):
                start = max(1, center + rng.integers(-20, 21))
                log_e = -rng.uniform(1, 30)
                rows.append((f'p{p}', f'PF{rng.integers(0, 40):05d}', start, start + width + rng.integers(-15, 16),
                             10.0 ** log_e, -3 * log_e + rng.normal(0, 8) + 20))
    return pd.DataFrame(rows, columns=['sequence', 'model', 'estart', 'eend', 'evalue', 'score'])

def _hhsuite(seed):
    """HH-suite-like hits (query, hit, qstart, qend, sum_probs, probability, score)."""
    df = _hmmscan(seed).rename(columns={'sequence': 'query', 'model': 'hit', 'estart': 'qstart', 'eend': 'qend'})
    rng = np.random.default_rng(seed + 1000)
    df['probability'] = rng.uniform(20, 100, len(df))
    df['sum_probs'] = rng.uniform(1, 200, len(df))
    return df.drop(columns='evalue')

def _archtsv(seed):
    """Expanded architecture table (ID, domain, start, end, evalue)."""
    return _hmmscan(seed).rename(columns={'sequence': 'ID', 'model': 'domain', 'estart': 'start', 'eend': 'end'})

def _segments(seed):
    """
    Alignment segments ranked by length alone, as in gian_func.py:3948:
    all rows share one reference, and lengths are unique, so the ranking
    has no ties.
    """
    rng = np.random.default_rng(seed)
    widths = rng.permutation(np.arange(20, 400))[:150]
    starts = rng.integers(1, 600, len(widths))
    return pd.DataFrame({'fake_name': 'fake', 'segment': [f's{i}' for i in range(len(widths))],
                         'aln_start': starts, 'aln_end': starts + widths - 1})

CALLS = {
    # epsoares.py (hmmscan, hmmsearch filters), trsantos.py:530
    'hmmer preset': (_hmmscan, dict(riu.config['hmmer'])),
    # devel.beta.hmmer.add_arch_to_df before #174
    'hmmer preset, overlap 0.1': (_hmmscan, {**riu.config['hmmer'], 'maximum_overlap': 0.1}),
    'hmmer preset, overlap 10 residues': (_hmmscan, {**riu.config['hmmer'], 'maximum_overlap': 10}),
    # gian_func.py:471, devel/beta/blast.py:536, rodolfo.py:536
    'hhsuite preset': (_hhsuite, dict(riu.config['hhsuite'])),
    'default (HH-suite) columns': (_hhsuite, {}),
    # gian_func.py:1464
    'archtsv preset, overlap 0.4': (_archtsv, {**riu.config['archtsv'], 'maximum_overlap': 0.4}),
    # gian_func.py:3948
    'length only, custom columns': (_segments, dict(reference='fake_name', start='aln_start', end='aln_end',
                                                    criteria={'region_length': False})),
}

def _filter_args(kwargs):
    return {k: v for k, v in kwargs.items() if k != 'collapse'}

def _old_filter(df, kwargs):
    kwargs = _filter_args(kwargs)
    if isinstance(kwargs.get('reference'), str):
        kwargs['reference'] = [kwargs['reference']]
    return old.filter_nonoverlapping_regions(df, **kwargs).reset_index(drop=True)

@pytest.mark.parametrize('seed', range(8))
@pytest.mark.parametrize('call', list(CALLS))
def test_filter_matches_old_code(call, seed):
    """Each call pattern keeps the same rows as before #174."""
    build, kwargs = CALLS[call]
    df = build(seed)
    new = riu.filter_nonoverlapping_regions(df, **kwargs)
    pd.testing.assert_frame_equal(new.reset_index(drop=True), _old_filter(df, kwargs))

@pytest.mark.parametrize('seed', range(8))
@pytest.mark.parametrize('call', [name for name, (_, kw) in CALLS.items() if 'collapse' in kw])
def test_architecture_matches_old_code(call, seed):
    """Filter plus architecture: the same strings as before #174."""
    build, kwargs = CALLS[call]
    df = build(seed)
    pd.testing.assert_frame_equal(riu.architecture(df, **kwargs), old.architecture(df, **kwargs))

@pytest.mark.parametrize('overlap', [0.1, 0.4, 10])
def test_architecture_matches_old_code_with_many_domains(overlap):
    """A protein with 300 tandem domains among ordinary ones."""
    df = _hmmscan(7, proteins=40, repeat=300)
    kwargs = {**riu.config['hmmer'], 'maximum_overlap': overlap}
    pd.testing.assert_frame_equal(riu.architecture(df, **kwargs), old.architecture(df, **kwargs))

def test_filter_keeps_index_labels_and_columns():
    df = _hmmscan(3)
    df.index = df.index * 10 + 5
    out = riu.filter_nonoverlapping_regions(df, **riu.config['hmmer'])
    assert set(out.index) <= set(df.index)
    assert list(out.columns) == list(df.columns)
    pd.testing.assert_frame_equal(out, df.loc[out.index])

def test_input_not_modified():
    df = _hmmscan(4)
    copy = df.copy()
    riu.architecture(df, **riu.config['hmmer'], refine={'criteria': {'score': False}}, coordinates=True)
    pd.testing.assert_frame_equal(df, copy)

@pytest.mark.parametrize('seed', range(5))
def test_refine_is_a_second_filter(seed):
    """refine selects again among the regions the first pass kept."""
    df = _hmmscan(seed)
    hmmer = riu.config['hmmer']
    first = riu.filter_nonoverlapping_regions(df, **hmmer)
    second = riu.filter_nonoverlapping_regions(first, **{**hmmer, 'criteria': {'score': False}, 'maximum_overlap': 0.1})
    expected = old.architecture(second, **{**hmmer, 'maximum_overlap': 0.1})
    got = riu.architecture(df, **hmmer, refine={'criteria': {'score': False}, 'maximum_overlap': 0.1})
    pd.testing.assert_frame_equal(got, expected)

def test_refine_list_runs_in_order_and_keeps_missing_keys():
    df = _hmmscan(5)
    hmmer = riu.config['hmmer']
    one = riu.architecture(df, **hmmer, refine=[{'criteria': {'score': False}}, {'maximum_overlap': 5}])
    first = riu.filter_nonoverlapping_regions(df, **hmmer)
    first = riu.filter_nonoverlapping_regions(first, **{**hmmer, 'criteria': {'score': False}})
    two = riu.architecture(first, **{**hmmer, 'maximum_overlap': 5})
    pd.testing.assert_frame_equal(one, two)

def test_coordinates():
    df = pd.DataFrame({'sequence': ['p1', 'p1', 'p2'], 'model': ['HTH', 'TPR', 'Kinase'],
                       'estart': [1.0, 240.0, 5.0], 'eend': [120.0, 300.0, 280.0], 'evalue': [1e-9, 1e-5, 1e-20]})
    out = riu.architecture(df, **riu.config['hmmer'], coordinates=True)
    assert out.to_dict('list') == {'sequence': ['p1', 'p2'], 'architecture': ['HTH+TPR', 'Kinase'],
                                   'coordinates': ['HTH[1-120]+TPR[240-300]', 'Kinase[5-280]']}

def test_coordinates_from_text_columns():
    """Tables read as text (dtype=str) give the same strings."""
    df = pd.DataFrame({'sequence': ['p1', 'p1'], 'model': ['A', 'B'], 'estart': ['1', '50'],
                       'eend': ['40', '90'], 'evalue': ['1e-9', '1e-5']})
    out = riu.architecture(df, **riu.config['hmmer'], coordinates=True)
    assert out['coordinates'].tolist() == ['A[1-40]+B[50-90]']

def test_several_reference_columns():
    df = _hmmscan(6)
    df['strain'] = np.where(df.index % 3 == 0, 'x', 'y')
    kwargs = {**riu.config['hmmer'], 'reference': ['strain', 'sequence']}
    pd.testing.assert_frame_equal(riu.architecture(df, **kwargs), old.architecture(df, **kwargs))

def test_missing_reference_rows_are_left_out():
    """As groupby does: rows with no sequence name belong to no architecture."""
    df = _hmmscan(8)
    df.loc[df.index % 5 == 0, 'sequence'] = None
    out = riu.architecture(df, **riu.config['hmmer'])
    assert out['sequence'].notna().all()
    pd.testing.assert_frame_equal(out, old.architecture(df.dropna(subset=['sequence']), **riu.config['hmmer']))

@pytest.mark.parametrize('coordinates', [False, True])
def test_empty_input(coordinates):
    df = _hmmscan(1).iloc[:0]
    out = riu.architecture(df, **riu.config['hmmer'], coordinates=coordinates,
                           refine={'criteria': {'score': False}})
    columns = ['sequence', 'architecture'] + (['coordinates'] if coordinates else [])
    assert out.empty and list(out.columns) == columns

def test_only_missing_references():
    df = _hmmscan(1)
    df['sequence'] = None
    out = riu.architecture(df, **riu.config['hmmer'])
    assert out.empty and list(out.columns) == ['sequence', 'architecture']

def test_numeric_region_names():
    df = pd.DataFrame({'sequence': ['p1', 'p1'], 'model': [7, 12], 'estart': [1, 50],
                       'eend': [40, 90], 'evalue': [1e-9, 1e-5]})
    assert riu.architecture(df, **riu.config['hmmer'])['architecture'].tolist() == ['7+12']

@pytest.mark.parametrize('refine, error', [
    ('score', TypeError),
    ([{'criteria': {'score': False}}, 3], TypeError),
    ({'overlap': 0.1}, ValueError),
])
def test_bad_refine(refine, error):
    with pytest.raises(error):
        riu.architecture(_hmmscan(1), **riu.config['hmmer'], refine=refine)

def test_missing_columns():
    df = _hmmscan(1)
    with pytest.raises(KeyError):
        riu.architecture(df, **{**riu.config['hmmer'], 'collapse': 'domain'})
    with pytest.raises(KeyError):
        riu.architecture(df, **riu.config['hmmer'], refine={'criteria': {'probability': False}})
