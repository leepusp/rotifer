"""
Reference copy of rotifer.interval.utils.filter_nonoverlapping_regions and
architecture as they were before #174 (release/0.2.0), to check the new
code against. Only the docstrings and a log call were removed, and
``inplace=True`` calls (deprecated in pandas 3.1) were rewritten as
assignments.

Known differences, checked separately in test_callsites.py: the old
filter resets the index, breaks complete ties by sort order instead of the
smallest start, and fails when the criteria have no region_length and the
overlap is a fraction.
"""

from collections import OrderedDict

import numpy as np
import pandas as pd

config = {
    'default': {
        'reference': ['query'],
        'collapse': 'hit',
        'start': 'qstart',
        'end': 'qend',
        'maximum_overlap': 0.4,
        'criteria': OrderedDict({'sum_probs':False, 'probability':False, 'score':False, 'region_length':False}),
    },
}

def architecture(df,
        reference       = config['default']['reference'],
        collapse        = config['default']['collapse'],
        start           = config['default']['start'],
        end             = config['default']['end'],
        maximum_overlap = config['default']['maximum_overlap'],
        criteria        = config['default']['criteria'],
    ):
    arch = filter_nonoverlapping_regions(df, reference=reference, start=start, end=end, maximum_overlap=maximum_overlap, criteria=criteria)
    arch = arch.sort_values([*reference, start, end], ascending=True)
    arch = arch.groupby(reference).agg(architecture=(collapse,lambda x: "+".join([ str(y) for y in x ]))).reset_index()
    return arch

def filter_nonoverlapping_regions(df,
        reference       = config['default']['reference'],
        start           = config['default']['start'],
        end             = config['default']['end'],
        maximum_overlap = config['default']['maximum_overlap'],
        criteria        = config['default']['criteria'],
        *args, **kwargs
    ):
    from copy import deepcopy

    # Process arguments and select columns for analysis
    if not isinstance(criteria,OrderedDict):
        criteria = OrderedDict(criteria)
    if not isinstance(reference,list):
        reference = [ reference ]

    # Copy and sort the dataframe
    # Sort row priority: best rows must appear first
    crit = list(criteria.keys())
    clean = deepcopy(df)
    remove = False
    if 'region_length' in crit and 'region_length' not in clean.columns:
        clean['region_length'] = clean[end] - clean[start] + 1
        remove = True
    clean = clean.sort_values(reference + crit, ascending=len(reference)*[True] + [ criteria[x] for x in crit ])
    clean = clean.reset_index(drop=True)

    # Remove non-optimal layers
    keep = pd.Series([ pd.NA ] * len(clean), index=clean.index.copy(), dtype="boolean")
    while keep.isna().any():
        best = clean.loc[keep.isna()].drop_duplicates(reference)
        keep.loc[best.index] = True
        best = clean.loc[keep == True]
        worst = clean.loc[keep.isna()].reset_index(drop=False).rename({'index':'_oid'}, axis=1)
        worst = best.merge(worst, on=reference, how='inner')
        overlap  = np.minimum(worst[f'{end}_x'],   worst[f'{end}_y'])
        overlap -= np.maximum(worst[f'{start}_x'], worst[f'{start}_y'])
        overlap += 1
        maxoverlap = maximum_overlap
        if maxoverlap < 1:
            maxoverlap = np.floor(maxoverlap * np.minimum(worst.region_length_x, worst.region_length_y))
        overlap = (overlap > maxoverlap)
        overlap = overlap | ((worst[f'{start}_x'] <= worst[f'{start}_y']) & (worst[f'{end}_x'] >= worst[f'{end}_y']))
        worst = worst[overlap]._oid.unique().tolist()
        keep.loc[worst] = False

    # Remove region_length and return
    if remove:
        clean = clean.drop('region_length', axis=1)
    clean = clean.loc[keep].copy()
    clean = clean.sort_values(reference + [start,end], ascending=(len(reference)+2)*[True])
    return clean
