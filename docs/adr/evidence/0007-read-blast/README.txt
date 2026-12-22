Evidence for ADR 0007 (docs/adr/0007-rust-as-the-low-level-language.md)
========================================================================

Throwaway prototype, kept only so reviewers can check and reproduce the
numbers in the ADR while it is reviewed. It is not part of the rotifer
package: nothing imports it, and neither the package build nor CI builds
it. It is removed from the tree before the ADR's pull request merges,
and the ADR then links the commit that holds it.

rust/    PyO3 extension "rotifer_core_proto": rotifer.io.blast.read_blast
         in Rust. parse_hsps = level 1 (parsing loop only);
         read_blast_columns = level 2 (default path, one uncompressed file).
bench/   gen_data.py     deterministic lab-scale inputs
         candidates.py   hot-spot survey, one operation per process
         rust_blast.py   wrappers that plug both levels into rotifer.io.blast
         edge_cases.py   hand-written corner-case reports
         equivalence.py  exact DataFrame comparison, Python vs Rust
         speed.py        median wall time and peak RSS
         routes.py       time split, Rust parse alone, Parquet and TSV reads

All inputs are synthetic (gen_data.py). A real port also needs real
blastp and rpsblast reports (ADR 0007, decision 5).

Reproduce (from this directory, with a release/0.2.0 checkout of rotifer):

    python3 -m venv venv
    venv/bin/pip install -e '../../../..[all]' maturin
    mkdir -p data
    for n in 100000 300000 1000000; do
        venv/bin/python bench/gen_data.py blast data/blast_$n.txt $n
    done
    venv/bin/pip install ./rust
    venv/bin/python bench/edge_cases.py
    venv/bin/python bench/equivalence.py              # expect: failures 0
    venv/bin/python bench/speed.py python 1000000 3
    venv/bin/python bench/speed.py level1 1000000 5
    venv/bin/python bench/speed.py level2 1000000 5
    venv/bin/python bench/routes.py 1000000
    venv/bin/python bench/candidates.py blast_read 1000000   # other survey entries: see make()

Measured on 2026-12-22: Python 3.13, pandas 3.1.2, rustc 1.97.0,
PyO3 0.30.1, regex 1.13.2, maturin 1.16.0, 4-core Linux container.
