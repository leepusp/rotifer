"""The operations ROTIFER measures and the synthetic inputs they run on.

This module knows nothing about the benchmark runner, so the runner can be
replaced and ``test/test_benchmarks.py`` can check every workload without it.
Inputs depend only on the size, so every ROTIFER version gets the same ones.
"""

import os
import random
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class Workload:
    """One operation of the hot list.

    Attributes
    ----------
    make_input : callable
        ``make_input(size, directory)`` returns the input of `run`. A workload
        that reads a file writes it in `directory`, or reuses it.
    run : callable
        ``run(input)`` is the measured call. It must not change its input.
    rows : callable
        ``rows(size)`` is the number of rows `run` returns, so that a fast
        wrong answer fails.
    """

    make_input: Callable[[int, Path], Any]
    run: Callable[[Any], pd.DataFrame]
    rows: Callable[[int], int]


def blast_report(size, directory):
    """Write a BLASTP text report with `size` HSPs and return its path."""
    path = directory / f"blast-{size}.txt"
    if path.exists():
        return str(path)
    rnd = random.Random(1)
    # Written under another name first: an interrupted run leaves no partial input
    with tempfile.NamedTemporaryFile("w", dir=directory, delete=False) as out:
        out.write("BLASTP 2.16.0+\n\n\nDatabase: db.faa\n\n\n\n")
        for first in range(0, size, 20):
            out.write(f"Query= WP_{first:09d}.1 hypothetical protein\n\nLength=900\n\n")
            for hit in range(first, min(first + 20, size)):
                out.write(_blast_hit(hit, rnd))
            out.write("\nLambda      K        H\n   0.311    0.123    0.322\n\n\n")
    os.replace(out.name, path)
    return str(path)


def _blast_hit(number, rnd):
    evalue = 10 ** rnd.uniform(-60, -4)
    lines = [
        f">HIT_{number:09d}.1 some hit protein [Escherichia coli]\nLength=800\n\n"
        f" Score = {rnd.uniform(50, 400):.1f} bits (300),  Expect = {evalue:.0e}, "
        "Method: Compositional matrix adjust.\n"
        " Identities = 60/60 (100%), Positives = 60/60 (100%), Gaps = 0/60 (0%)\n\n"
    ]
    query, hit = rnd.randint(1, 800), rnd.randint(1, 700)
    for offset in (0, 30):
        residues = "".join(rnd.choices(AMINO_ACIDS, k=30))
        q, h = query + offset, hit + offset
        lines.append(
            f"Query  {q:<4d} {residues}  {q + 29}\n"
            f"            {residues}\n"
            f"Sbjct  {h:<4d} {residues}  {h + 29}\n\n"
        )
    return "".join(lines)


def domain_table(size, directory):
    """Return `size` domain hits, two per sequence, that do not overlap."""
    rng = np.random.default_rng(2)
    start = np.tile([1, 301], size // 2 + 1)[:size] + rng.integers(0, 50, size)
    return pd.DataFrame({
        "sequence": [f"WP_{i // 2:09d}.1" for i in range(size)],
        "domain": [f"PF{i:05d}" for i in rng.integers(0, 3000, size)],
        "start": start,
        "end": start + rng.integers(50, 200, size),
        "evalue": 10.0 ** rng.uniform(-30, -4, size),
    })


def neighborhood_table(size, directory):
    """Return a NeighborhoodDF of `size` genes in blocks of ten."""
    from rotifer.genome.data import NeighborhoodDF

    rng = np.random.default_rng(3)
    row = np.arange(size)
    position = row % 10
    return NeighborhoodDF(pd.DataFrame({
        "nucleotide": [f"NC_{i // 50:06d}.1" for i in row],
        "start": position * 1000 + 1,
        "end": position * 1000 + 900,
        "strand": rng.choice([1, -1], size, p=[0.6, 0.4]),
        "nlen": 1_000_000,
        "block_id": row // 10,
        "query": (position == 0).astype(int),
        "pid": [f"WP_{i:09d}.1" for i in row],
        "type": "CDS",
        "plen": 299,
        "locus": [f"L_{i:09d}" for i in row],
        "seq_type": "chromosome",
        "assembly": [f"GCF_{i // 1000:09d}.1" for i in row],
        "gene": None,
        "origin": "synthetic",
        "topology": "linear",
        "product": "hypothetical protein",
        "taxid": 562,
        "organism": "Escherichia coli",
        "lineage": "Bacteria",
        "classification": "Bacteria",
        "feature_order": position,
        "internal_id": row,
        "is_fragment": 0,
        "replaced": None,
        "pfam": rng.choice(["AAA_9", "HATPase_c+HisKA", "GGDEF", "EAL", None], size),
    }))


def _read_blast(path):
    from rotifer.io.blast import read_blast

    return read_blast(path)


def _domain2architecture(table):
    from rotifer.interval.architecture import domain2architecture

    return domain2architecture(table)


def _compact(table):
    return table.compact(annotation="pfam")


WORKLOADS = {
    "read_blast": Workload(blast_report, _read_blast, rows=lambda size: size),
    "domain2architecture": Workload(
        domain_table, _domain2architecture, rows=lambda size: (size + 1) // 2),
    "compact": Workload(neighborhood_table, _compact, rows=lambda size: (size + 9) // 10),
}
