#!/usr/bin/env bash
#SBATCH --job-name=rotifer-bench
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=04:00:00
#
# Compare two ROTIFER versions on one machine.
#
#   sbatch [site options] benchmarks/run.sh BASE HEAD RESULTS_DIR
#   bash benchmarks/run.sh BASE HEAD RESULTS_DIR      # without Slurm
#
# Run it from the root of a checkout, with asv on PATH
# (pip install -r benchmarks/requirements.txt). The benchmarks used are the
# ones committed there. Give the same commit twice to measure the noise.
# RESULTS_DIR must outlive the job. Everything else goes to a scratch
# directory under TMPDIR and is deleted.
# Guide: docs/contributing/benchmarks.md
set -euo pipefail

[ $# -eq 3 ] || { echo "usage: run.sh BASE HEAD RESULTS_DIR" >&2; exit 2; }
command -v asv >/dev/null || { echo "run.sh: asv is not on PATH" >&2; exit 2; }
base=$(git rev-parse --verify "$1^{commit}")
head=$(git rev-parse --verify "$2^{commit}")
mkdir -p "$3"
results=$(realpath "$3")
source=$(git rev-parse --show-toplevel)

scratch=$(mktemp -d "${TMPDIR:-/tmp}/rotifer-bench.XXXXXX")
trap 'rm -rf "$scratch"' EXIT
repo=$scratch/repo
git clone --quiet --shared "$source" "$repo"
suite=$(git -C "$repo" rev-parse HEAD)

# The same commit twice is a noise check: an empty commit gives the second
# side its own hash and identical code.
if [ "$base" = "$head" ]; then
    head=$(git -C "$repo" -c user.name=bench -c user.email=bench@localhost \
        commit-tree -p "$base" -m "Same code as $base" "$base^{tree}")
fi
# asv clones the repository again, and clones only carry what a ref reaches
git -C "$repo" branch bench-base "$base"
git -C "$repo" branch bench-head "$head"

# Results are small files written between measurements, straight to the
# directory that outlives the job, so a killed job keeps what it finished.
ln -s "$results" "$repo/benchmarks/results"
mkdir "$scratch/inputs" "$scratch/home"
export ROTIFER_BENCH_INPUTS=$scratch/inputs
export HOME=$scratch/home      # asv and rotifer both write to the home directory
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1

# Results are filed under the CPU model: it says which results are comparable
# and does not publish a host name.
machine=$(LC_ALL=C lscpu | sed -n 's/^Model name: *//p' | head -n 1 | tr -cs 'A-Za-z0-9\n' '-')
cd "$repo/benchmarks"
asv machine --yes --machine "$machine" >/dev/null

record() {
    echo "== $1"
    date -u +%FT%TZ
    cat /proc/loadavg
}
{
    record start
    echo "suite $suite base $base head $head"
    uname -srm
    LC_ALL=C lscpu
    free -b
    cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo "governor unknown"
} > "$results/$machine-$base-$head.txt"

printf '%s\n' "$base" "$head" |
    asv run HASHFILE:- --machine "$machine" --interleave-rounds --record-samples --show-stderr ${ASV_ARGS:-}
record end >> "$results/$machine-$base-$head.txt"

asv compare "$base" "$head" --machine "$machine" --factor 1.1 |
    tee -a "$results/$machine-$base-$head.txt"
