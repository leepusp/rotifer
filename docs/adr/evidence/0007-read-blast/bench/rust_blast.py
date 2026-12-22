"""Wrappers that plug the Rust prototype into rotifer.io.blast, for testing only."""
import pandas as pd
import rotifer_core_proto as core
from rotifer.io import blast

def parse_blast_text_rust(handle):
    """Level 1: drop-in for blast.parse_blast_text, parsing done in Rust."""
    c = core.parse_hsps(handle.name)
    report = hit = None
    for i in range(len(c['report'])):
        if report is None or c['report'][i] != rid:
            if report is not None:
                yield report
            rid = c['report'][i]
            report = {'query_name': c['query_name'][i], 'query_description': c['query_description'][i],
                      'query_length': c['query_length'][i], 'hits': []}
            hit = None
        if hit is None or c['hit'][i] != c['hit'][i-1]:
            hit = {'name': c['hit_name'][i], 'description': c['hit_description'][i], 'length': c['hit_length'][i], 'hsps': []}
            report['hits'].append(hit)
        hit['hsps'].append({k: c[k][i] for k in ('bits', 'evalue', 'query_start', 'query_end', 'hit_start', 'hit_end')})
    if report is not None:
        yield report

def read_blast_level1(path, **kw):
    original = blast.parse_blast_text
    blast.parse_blast_text = parse_blast_text_rust
    try:
        return blast.read_blast(path, **kw)
    finally:
        blast.parse_blast_text = original

def read_blast_level2(path, columns=blast.COLUMNS, swap=False, evalue=10, threshold=0.01,
                      overlap='0.4', nonredundant=True):
    """Level 2: whole default path of blast.read_blast in Rust."""
    c = core.read_blast_columns(path, evalue=None if evalue is None else float(evalue), threshold=float(threshold),
                                overlap=str(overlap), nonredundant=nonredundant, filename=path)
    if not c['hit_name']:
        # No rows: build the frame as read_blast does, so the dtypes match.
        df = pd.DataFrame([], columns=blast.AVAILABLE_COLUMNS)
        for column in df.columns:
            if column in blast.DTYPES:
                df[column] = pd.to_numeric(df[column], errors='coerce')
    else:
        df = pd.DataFrame(c)
    if swap:
        df = df.rename(columns={**{f'query_{x}': f'hit_{x}' for x in blast._SWAPPED},
                                **{f'hit_{x}': f'query_{x}' for x in blast._SWAPPED}})
    return df[list(columns)]
