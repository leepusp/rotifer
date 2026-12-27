# Benchmarks

For anyone who claims that a change makes ROTIFER faster or lighter, and for reviewers of that claim. MUST, SHOULD and MAY are used as defined in [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119).

A benchmark here answers one question: **is version B faster or slower than version A on this operation, and by how much?** Both versions are measured in the same job, on the same machine, in turns. The full sizes run on a node of the laboratory's cluster. Development machines and CI only check that the benchmarks still work.

## Running a comparison

Once, in an environment of its own:

```console
pip install -r benchmarks/requirements.txt
```

Then, from the root of a checkout, with that environment active:

```console
sbatch benchmarks/run.sh BASE HEAD RESULTS_DIR     # on a Slurm cluster
bash benchmarks/run.sh BASE HEAD RESULTS_DIR       # on any Linux machine
```

- `BASE` and `HEAD` are commits, branches or tags. The oldest version that can be measured is the first one with a `pyproject.toml`.
- `RESULTS_DIR` MUST be a directory that outlives the job.
- Site options, such as the partition, go on the `sbatch` command line, not in the script.
- Python 3.13 MUST be available on the machine.
- `ROTIFER_BENCH_SIZES=1000` in front of the command gives a trial run of a few minutes. Its numbers MUST NOT be quoted.
- On a node without internet access, fill a directory beforehand with `pip wheel -w WHEELS -r benchmarks/constraints.txt 'setuptools>=77' wheel pip asv_runner pympler`, using the same Python version, and set `PIP_NO_INDEX=1 PIP_FIND_LINKS=WHEELS`.

Before trusting a machine, and after any change to it, give the same commit as `BASE` and `HEAD`. The code is identical, so every difference is noise. If any row is marked as changed, the machine is too noisy for the 10% threshold.

## Reading and quoting a result

The job ends with a table of both versions, their ratio, and `+` or `-` on the rows that changed. The same table, the commits and the machine description are saved in a `.txt` file in `RESULTS_DIR`, next to asv's JSON files, which hold every sample.

A row is marked only when the medians differ by more than 10% **and** the samples pass a Mann-Whitney U test at p < 0.002. The value after `±` is half the interquartile range, not a confidence interval. The 99% confidence interval of each median is in the JSON files.

A speed claim in a pull request, a changelog or a page MUST give:

- both commits, the operation and the input size;
- both absolute times, not only the ratio;
- the range of the ratio, from the ends of the two confidence intervals: lowest base over highest head, to highest base over lowest head;
- the CPU model.

Numbers from different machines, or from different jobs, MUST NOT be divided by each other. To compare with an old release, measure it again in the same job. ROTIFER's long-term speed goals are measured against v0.2.0.

## How it is built

```text
benchmarks/
├── run.sh                 one job: scratch space, both versions, results
├── asv.conf.json          how asv builds each version
├── constraints.txt        the exact dependencies both versions get
├── requirements.txt       the runner, asv
└── rotifer_bench/
    ├── workloads.py       operations and synthetic inputs; does not know asv
    └── bench_hot_list.py  the adapter: the only code that knows asv
```

[asv](https://asv.readthedocs.io/) builds each version, takes the samples, stores them and compares them. [NumPy uses it](https://numpy.org/devdocs/benchmarking.html) for the same job. It is not a dependency of the `rotifer` package. Replacing it means replacing the adapter, the configuration and one command in `run.sh`.

{ghsrc}`test/test_benchmarks.py` runs every workload on a tiny input, without asv, and checks the number of rows it returns. A benchmark that breaks, or an operation that gets fast by losing rows, fails the normal test suite.

### Adding an operation

Add one `Workload` to `WORKLOADS` in {ghsrc}`benchmarks/rotifer_bench/workloads.py`. The timing, memory and test cases follow from it.

- The input MUST be synthetic or public, and MUST depend only on the size.
- `run` MUST NOT change its input.
- One call at the smallest size SHOULD take at least 10 ms, so that the clock and the call itself do not matter.

The first operations come from a survey of release 0.2.0 at 1 million rows: reading BLAST reports (about 25 s), building domain architectures (47 s) and compacting neighborhoods (7 s). The next candidates from that survey are `to_blocks` (251 s) and `read_hmmer` (11 s).

## Why it is built this way

| Decision | Reason |
| --- | --- |
| Compare two versions in one job, taking turns (`--interleave-rounds`) | Laaber et al. ran both versions on the same cloud instances in random order and could detect slowdowns of 10% or less [1]. Taking turns also spreads slow drifts, such as heat and frequency changes, over both versions [2]. |
| Ten samples, each one call in a fresh process | Different runs of the same program settle at different speeds, so one process is not representative [3]. Repetition is needed most at the level where the variation arises [4]. One sample per process also keeps the samples independent, which the test assumes. asv's test cannot reach p < 0.002 with fewer than seven samples per side. |
| Median, quantile intervals and a rank test | Timings are not normally distributed, and normality must not be assumed [5]. The minimum is a good estimator of the noise-free time [6], but it hides the variation that users see. |
| Report the size of the change with its range, not only "significant" | Kalibera and Jones recommend an interval for the size of the effect in every result [4]. |
| Imports happen before the clock starts | They would dominate small inputs and are not the operation. No other warm-up is assumed: many programs on virtual machines with a JIT never reach a steady state [7]. |
| A whole node (`--exclusive`) | Programs that share caches and memory bandwidth slow each other down: 22% in the experiment of Beyer et al., and 53% for two on one physical core [8]. |
| One thread by default | It separates the cost of the operation from how well it scales. When ROTIFER has parallel operations, every speed-up must say which one-thread version it is measured against [5]. |
| Inputs and environments on the node's own disk or memory, results on permanent storage | The network file system is shared with other jobs, so timing it measures them too. Results are small and written between measurements, so nothing has to be copied when a job ends or is killed. |
| The noise check with identical code | Details that look harmless, such as the size of the environment variables, have changed measured speed by about 33% [9]. They cannot all be controlled, so the noise is measured instead. |
| Exact dependency versions, and a machine description in every result | Software versions influence results and must be reported [10]. So must the full experimental setup [5]. |
| Three sizes, ten times apart | Scalability should be measured systematically, by varying the size of the input [10]. An operation that is fast on small inputs can still be unusable on a genome collection. |
| Synthetic inputs, for now | They are reproducible at any size and can be published. They must resemble real data to be meaningful [10], so public BLAST and genome files are the next inputs to add. |

### Known limits

- CPU frequency and turbo cannot be fixed without administrator rights, so `run.sh` only records the frequency governor.
- Peak memory is a single reading of the whole process, imports included. It misses memory that was swapped out and memory of child processes [8].
- Two versions compared this way always share the same dependencies. The effect of a new pandas version needs a separate run with other constraints.

## Not built yet

- **A speed check on pull requests.** CI cannot reach the cluster, and its machines are shared. The likely form is the same comparison on small inputs inside one CI job, as advice and not as a merge requirement. A fixed 10% threshold on noisy tests produced so many false alarms at MongoDB that the team replaced it [11].
- **A public results page.** asv can generate one from the stored results.
- **Speed over time.** This needs a series of results from one machine. Change point detection is the established method [11].

## References

1. C. Laaber, J. Scheuner, P. Leitner. [Software microbenchmarking in the cloud. How bad is it really?](https://link.springer.com/article/10.1007/s10664-019-09681-1) *Empirical Software Engineering*, 2019.
2. asv documentation. [Tuning timing measurements](https://asv.readthedocs.io/en/stable/tuning.html).
3. A. Georges, D. Buytaert, L. Eeckhout. [Statistically rigorous Java performance evaluation](https://dri.es/files/oopsla07-georges.pdf). *OOPSLA*, 2007.
4. T. Kalibera, R. Jones. [Rigorous benchmarking in reasonable time](https://kar.kent.ac.uk/id/document/3127886). *ISMM*, 2013.
5. T. Hoefler, R. Belli. [Scientific benchmarking of parallel computing systems](https://scispace.com/pdf/scientific-benchmarking-of-parallel-computing-systems-twelve-sup1v94j8i.pdf). *SC*, 2015.
6. J. Chen, J. Revels. [Robust benchmarking in noisy environments](https://arxiv.org/abs/1608.04295). 2016.
7. E. Barrett, C. F. Bolz-Tereick, R. Killick, S. Mount, L. Tratt. [Virtual machine warmup blows hot and cold](https://arxiv.org/abs/1602.00602). *OOPSLA*, 2017.
8. D. Beyer, S. Löwe, P. Wendler. [Reliable benchmarking: requirements and solutions](https://link.springer.com/article/10.1007/s10009-017-0469-y). *International Journal on Software Tools for Technology Transfer*, 2019.
9. T. Mytkowicz, A. Diwan, M. Hauswirth, P. F. Sweeney. [Producing wrong data without doing anything obviously wrong!](https://huang.isis.vanderbilt.edu/cs8395/readings/producing-wrong-data.pdf) *ASPLOS*, 2009.
10. L. M. Weber et al. [Essential guidelines for computational method benchmarking](https://pmc.ncbi.nlm.nih.gov/articles/PMC6584985). *Genome Biology*, 2019.
11. D. Daly et al. [The use of change point detection to identify software performance regressions in a continuous integration system](https://arxiv.org/abs/2003.00584). *ICPE*, 2020.
