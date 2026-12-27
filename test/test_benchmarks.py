"""Every benchmark workload runs and returns the expected rows (#114).

No timing here: this keeps benchmarks/ working between benchmark runs.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks"))
from rotifer_bench.workloads import WORKLOADS  # noqa: E402

SIZE = 105  # not a multiple of the block sizes, so partial blocks are covered


@pytest.mark.parametrize("name", WORKLOADS)
def test_workload_returns_the_expected_rows(name, tmp_path):
    workload = WORKLOADS[name]
    result = workload.run(workload.make_input(SIZE, tmp_path))
    assert len(result) == workload.rows(SIZE)


def test_input_files_are_reproducible(tmp_path):
    make_input = WORKLOADS["read_blast"].make_input
    copies = []
    for name in ("a", "b"):
        (tmp_path / name).mkdir()
        copies.append(Path(make_input(SIZE, tmp_path / name)).read_bytes())
    assert copies[0] == copies[1]
