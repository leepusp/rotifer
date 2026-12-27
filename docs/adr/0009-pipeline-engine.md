# ADR 0009: Pipelines as typed graphs with three identities

Status: Proposed

Date: 2026-12-27

Deciders: (filled in on approval)

Issue: #96 (related: #97, #183)

PR: (filled in when opened)

## Context

A *pipeline* is several operations where the result of one feeds the
next: fetch the genes around a list of proteins, add taxonomy, annotate
domains, group the results. ROTIFER's plan depends on pipelines that can
be saved, rerun, cited with a DOI and, from v1.0.0, made faster
automatically (#183). ROTIFER has none of this today.

- **Three workflows exist** in `share/rotifer/snakemake`:
  `neighborhood`, `rps` and `rps_from_acc`. All three do the same thing
  by hand: cut the input into batches, run the same steps on each batch
  and join the results. The batch size is a user setting, results travel
  as pickle files in a shared folder, and database paths are fixed to one
  site.
- **They cannot serve as a reference as they are.** `rps_from_acc` has a
  malformed rule header (`rule rpsblast_ profiledb:`), and two of them
  call programs that are not in the repository.
- **Nothing records what was run.** There is no record of tool or
  database versions, so a result cannot be checked later.
- **Project rules:** no Snakemake; servers are clouds, so no step may
  assume a shared folder; external tools stay behind ROTIFER's own
  interface; the simplest design that solves the problem.

Issue #96 proposes wrapping SciNexus, the library extracted from Cogent3
in 2026. It was tested for this ADR (see Alternatives).

This ADR does not cover how AlphaFold predictions are run (ADR 0003),
where results are stored (ADR 0005), or how the optimizer works (#183).

## Decision

### The pipeline

1. **A pipeline is a fixed graph of operations.** Each step names an
   operation from ADR 0008 with its version and options, and says which
   input or earlier step feeds each of its tables:

   ```python
   p = Pipeline()
   proteins = p.input("proteins", kind="sequences")
   hits = p.step("hits.search", proteins, database="pfam", evalue=1e-3)
   arch = p.step("domains.to-architecture", hits)
   p.output("architectures", arch)
   ```

   (`hits.search` is an example; the operations themselves come with
   #97.) Users write Python. Loops and conditions run while the graph is
   being built, and the finished graph does not change. A choice that
   depends on a result is made by running one pipeline, looking at it and
   building the next.
2. **Links are checked when they are made.** A step that expects `hits`
   cannot be given `features`. `neighborhoods` is accepted where
   `features` is expected, because ADR 0011 defines it as an extension.
   Only operations with effect `"pure"` or `"reads"` can be steps. When
   the pipeline runs, `conform` (ADR 0011) checks each table's columns.
3. **A saved pipeline is a JSON file**, holding the graph and nothing
   that can run by itself. Loading one never executes code from the file:
   it can only name operations that are installed.

### Three identities

4. **Method, plan and run are different things and get different IDs.**

   | | Question it answers | ID made from |
   | --- | --- | --- |
   | **Method** | What was asked? | The graph: operations, their versions, and options that differ from the defaults |
   | **Plan** | How exactly is it computed? | The method ID, plus for each step the implementation chosen, the external tool versions and the reference data release |
   | **Run** | What happened this time? | A random identifier (UUID), given at the start |

   Method and plan IDs are fingerprints: the same content always gives
   the same ID, on any machine. A run is an event, not content. Running
   the same plan twice gives two runs, so its ID is random, and its
   record says which plan it followed, with the fingerprints of its
   inputs and outputs. Two runs *agree* when their output fingerprints
   are equal.
5. **How a fingerprint is made.** The description is written as canonical
   JSON (RFC 8785, one fixed way to write the same JSON) and hashed with
   the digest ADR 0011 already uses, with the prefix `RM.` for methods and
   `RP.` for plans. A step's fingerprint includes those of the steps
   before it, so labels and the order in which steps were added do not
   matter. Options are first converted to their declared type, so `1` and
   `1.0` are the same E-value.
6. **Tables get a content fingerprint too.** It covers the kind, the
   column names and the values, in order, and is defined in
   `rotifer.models` next to the sequence fingerprint. It must not hash
   Arrow or Parquet bytes directly: in a test, the same table reversed
   twice gave a different hash. Hashing itself is cheap, 0.12 s for
   1 million rows and 6 columns.

### Running

7. **Finished steps are never repeated.** Each step result is stored
   under a key made of the step's operation, version, options and chosen
   implementation, its tool and reference data versions, and the content
   fingerprints of its input tables. If the key is in the store, the
   result is reused. Because the key uses the *content* of the inputs, a
   change upstream that gives the same table again stops there, and later
   steps are reused. An interrupted run continues by being started again.
8. **Batches belong to the engine, not to the user.** An operation is
   marked `splittable=True` when running it on parts of its first table
   and joining the parts gives the same table as running it once. The
   engine then chooses the batches, and the batch size is written in the
   run record but is not part of the method or the plan. A shared test
   runs every such operation whole and in parts and compares. Clustering
   is not splittable, and neither is a step that numbers its results from
   1 in each part.
9. **External versions are named before the run.** An operation declares
   the `tools` and `reference_data` it uses, such as `hmmer` and `pfam`.
   Planning finds the installed versions through the tool manager (#159)
   and puts them in the plan. A live source without releases, such as
   NCBI, gets the date of the stored copy that is used; asking for today's
   data makes a new plan.
10. **Failure is visible.** When a step fails the run fails, naming the
    step and the batch, and finished batches stay stored. The engine never
    returns a partial result as if it were complete. An identifier that a
    database does not have is not a failure: the operation returns it in
    its result as missing. Repeating network requests is the cursors' job
    (ADR 0004). The engine may resend a job that a machine lost, which is
    safe because of point 7.
11. **Two small interfaces separate the engine from the machine.** A
    *store* saves and returns results by key. An *executor* takes a job
    and reports when it ends. A job is a small JSON description plus the
    address of the store, never a path in a shared folder. The first
    versions use a local folder and local processes. Slurm, SGE and PBS
    come with #119, cloud batch and S3 with #120, and ADR 0005 chooses
    the storage.

### Publishing and optimizing

12. **Published runs use RO-Crate.** `rotifer publish` packs the pipeline
    file, the plan, the run record and the outputs in the *Provenance Run
    Crate* profile. It uploads them as a draft to the user's own Zenodo
    account and publishes only after the user confirms, because a DOI is
    permanent. `rotifer run doi:...` fetches the pipeline, runs it with the
    recorded plan and reports whether the outputs agree. If an operation
    version or a plugin is missing, it stops and names the ROTIFER
    version or plugin that has it. `--today` makes a new plan with current
    data and shows what changed. This part ships in v0.7.0.
13. **The optimizer has a place, and no code yet.** The method says what,
    the plan says how, so an optimizer only ever changes the plan. Until
    #183, every operation has one implementation, called `reference`, and
    planning picks it. #183 decides how other implementations are added
    and how they are checked against the reference.

### Size and dependencies

14. **The engine is ROTIFER's own code, and small.** It lives in
    `rotifer.engine` (`rotifer.pipeline` is the legacy module that #97
    removes) and has four parts: graph, planner, runner, record. Step
    order comes from `graphlib` and local parallel work from
    `concurrent.futures`, both in the standard library. No new dependency
    is needed.
15. **SciNexus is supported at the edge.** An adapter in
    `rotifer.interop` turns a ROTIFER operation into a SciNexus app, so
    that it works inside Cogent3 pipelines. This is already a task in
    #116. The engine does not import it.

## Alternatives considered

**SciNexus as the core.** It is well made and close in spirit: typed
steps, parallel runs, automatic logs, BSD licence, years of use inside
Cogent3. Version 2026.12.18 was installed and tested:

| ROTIFER needs | What SciNexus does |
| --- | --- |
| Steps that branch and join | Joins apps in a line with `+`; each step receives one value, its first argument; the other arguments are fixed when the app is created, so a step cannot take two results |
| Telling `features` from `hits` | Both are DataFrames. With plain `DataFrame` types it cannot see a difference; with ADR 0011's `Annotated` types, or `NewType`, it rejected even a correct link |
| Failure is visible | A failed step returns a `NotCompleted` value instead of raising an error |
| Fingerprints for methods and plans | Logs options and output checksums; none found |
| Slurm and cloud | Processes, threads, loky and MPI only |

The graph, the kinds, the IDs, the store and the executors would still be
ours, with a layer in between to hide it. As a separate package it dates
from April 2026, so its interface may still move. If it gains graphs and
custom type checks, point 11 is where it could come in.

**Other engines.**

- *redun* is the closest match: Python functions, cached results,
  recorded history, AWS Batch. It installs AWS, SQLAlchemy and terminal
  interface packages for everyone, builds its graphs while running, so
  there is no complete method to fingerprint beforehand, and by default
  notices code changes only in the task function, not in its helpers.
- *Pydra* has typed tasks and hashed inputs, but keeps results in working
  folders inside a cache folder. Its newest stable release on PyPI is
  from November 2024; 1.0 is still in alpha.
- *Hamilton* builds the graph by matching parameter names to function
  names. That works for one project's features, but the same ROTIFER
  operation must appear twice in a pipeline with different inputs.
- *Common Workflow Language* and other file-based managers pass files
  between command-line programs. Each small step would start a program
  and write and read its tables. CWL remains a possible export format.

**A graph that changes while running.** The SciPipe authors argue that
complex workflows need scheduling that depends on results. None of the
three legacy workflows does: only the number of batches varies, which
point 8 handles. A fixed graph can be checked, fingerprinted and
optimized before it starts.

**Hashing the source code instead of declared versions.** It needs no
discipline, but a change in a comment invalidates everything, a change in
a helper is missed, and moving a function to Rust would change every ID.
ADR 0008 (point 4) covers the weak side, a forgotten version, with a
test.

**Using the ROTIFER release as the version.** Safe, but monthly releases
would empty the cache every month.

**One ID for everything.** It could not say "same question, newer data",
which is exactly what `--today` reports.

**A fingerprint as the run ID.** It would be known only at the end, and
two identical runs on different days could not be told apart if the time
were left out.

**Do nothing.** #97, #183 and publishing have nothing to build on.

## What the literature says, and where it does not fit

- **Caching.** *Build systems à la carte* splits such systems into a part
  that orders tasks and a part that decides what to redo. Point 7 is
  their *constructive trace* (store the result under the fingerprints of
  its direct inputs), which keeps *early cutoff*: work stops when a
  result comes out unchanged. The other common choice, hashing the whole
  recipe from the raw inputs, is what the Snakemake paper describes. It
  can name a result before anything runs, but it loses early cutoff and
  needs every task to be deterministic.
- **Method and plan.** Volcano, a classic database optimizer design,
  separates a logical algebra (what) from a physical one (how), and
  Halide separates an algorithm from its schedule, so that changing the
  schedule cannot change the result. Points 4 and 13 follow both. The
  analogy has a limit: databases and Halide replace steps by provably
  equal ones, while a faster biological search can miss hits. So ROTIFER
  must check equality by running both, which is the subject of #183.
- **Plan and run.** Provenance research separates *prospective*
  provenance (the recipe) from *retrospective* provenance (what
  happened). The Workflow Run RO-Crate profiles store both, and six
  workflow systems already write them (point 12). Their authors note
  that a crate alone does not guarantee that a workflow can be run again.
- **Same plan, different numbers.** The Nextflow authors showed three
  analyses giving different results on different platforms, and used
  containers to stabilise them. So a run record includes the platform,
  and equality between machines is checked and reported, not assumed.
  Exact reruns should use the release container (#101).

## Consequences

- Users get saved, checkable, resumable pipelines, and stop choosing
  batch sizes.
- We maintain an engine. It stays small only if it stays out of
  scheduling clusters, storage formats and optimization, which have their
  own issues.
- Some workflows need two pipelines, because the graph is fixed.
- The scientific value of an ID depends on honest version numbers. The
  test in ADR 0008 is therefore not optional.
- Results and their records are separate, unlike in QIIME 2, where
  provenance travels inside the result file. `write_tables` (ADR 0011)
  adds the run ID to its manifest, so that a saved table can be traced.
- **Order of work.** #96 is set for v0.7.0, but #97 needs the engine in
  v0.5.0. Proposal: points 1 to 11 ship in v0.4.0, point 12 in v0.7.0.
- Depends on ADR 0008 (operations) and ADR 0011 (table kinds). Point 6
  adds a table fingerprint to `rotifer.models`, which ADR 0011 does not
  mention yet.
- Compatibility: nothing existing changes. #97 retires the three
  workflows and `rotifer.pipeline` under ADR 0001.
- Changelog: none for the ADR; `added` with the implementation.

## Validation

- **Legacy pipelines (#97).** Reference outputs are saved from working
  installations of the old workflows before they are removed, and the new
  versions must give the same tables. Where no old output can be
  produced, the difference is documented and a person reviews it.
- **Splitting.** Every splittable operation gives the same table whole
  and in batches of 1, 7 and all rows.
- **Identity.** Saved example pipelines keep their method and plan IDs
  across Python 3.11 to 3.13 and across operating systems. Changing a
  label or the order of steps does not change them; changing an option
  does.
- **Resuming.** A run stopped half way and started again gives the same
  outputs and repeats no finished batch.
- **No shared folder.** A test runs each job in an empty folder with
  access only to the store.

## References

- A. Mokhov, N. Mitchell, S. Peyton Jones, [Build systems à la
  carte](https://www.microsoft.com/en-us/research/uploads/prod/2018/03/build-systems-a-la-carte.pdf),
  2018 (sections 2.3, 3.4, 4.2)
- G. Graefe, W. J. McKenna, [The Volcano optimizer
  generator](https://www.csd.uoc.gr/~hy460/pdf/P209.pdf), 1993
- J. Ragan-Kelley et al.,
  [Halide](https://people.csail.mit.edu/jrk/halide-pldi13.pdf), PLDI, 2013
- S. Leo et al., [Recording provenance of workflow runs with
  RO-Crate](https://arxiv.org/abs/2312.07852), *PLOS ONE*, 2024
- P. Di Tommaso et al., [Nextflow enables reproducible computational
  workflows](https://www.nature.com/articles/nbt.3820), *Nature
  Biotechnology*, 2017
  ([authors' summary](https://seqera.io/blog/nextflow-nature-biotech-paper/))
- F. Mölder et al., [Sustainable data analysis with
  Snakemake](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114187),
  *F1000Research*, 2021
- S. Lampa et al., [SciPipe](https://pubmed.ncbi.nlm.nih.gov/31029061/),
  *GigaScience*, 2019
- M. R. Crusoe et al., [Methods included: standardizing computational
  reuse and portability with the Common Workflow
  Language](https://arxiv.org/abs/2105.07028), *CACM*, 2022
- E. Bolyen et al., [QIIME
  2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7015180), *Nature
  Biotechnology*, 2019
- [RFC 8785, JSON Canonicalization
  Scheme](https://www.rfc-editor.org/rfc/rfc8785)
- [Zenodo, DOI
  versioning](https://support.zenodo.org/help/en-gb/1-upload-deposit/97-what-is-doi-versioning)
- [SciNexus](https://scinexus.readthedocs.io/en/latest/),
  [redun tasks](https://insitro.github.io/redun/tasks.html),
  [Pydra caches and
  hashes](https://nipype.github.io/pydra/explanation/hashing-caching.html),
  [Hamilton nodes](https://hamilton.apache.org/concepts/node/)
- ADRs 0001 (compatibility), 0008 (operations) and 0011 (data models)
