"""asv adapter: the only module that knows how asv finds and runs benchmarks."""

import os
from pathlib import Path

from .workloads import WORKLOADS


class HotList:
    """Time and peak memory of every workload at every size."""

    param_names = ["workload", "size"]
    params = [
        list(WORKLOADS),
        [int(n) for n in os.environ.get("ROTIFER_BENCH_SIZES", "10000,100000,1000000").split(",")],
    ]
    # One timed call in each of ten fresh processes. asv's significance test
    # cannot reject with fewer than seven samples on each side.
    rounds = 10
    repeat = 1
    number = 1
    warmup_time = 0

    def setup(self, name, size):
        directory = Path(os.environ["ROTIFER_BENCH_INPUTS"])
        self.workload = WORKLOADS[name]
        # A small untimed call, so imports are not part of the measurement
        small = self.workload.make_input(100, directory)
        self.workload.run(small)
        self.input = self.workload.make_input(size, directory)

    def time_run(self, name, size):
        self.workload.run(self.input)

    def peakmem_run(self, name, size):
        self.workload.run(self.input)
