# ADR 0001: Modular AlphaFold integration

Status: Proposed

Date: 2026-12-03

Deciders: TBD

Issue: #95

PR: TBD

## Context

ROTIFER provides libraries and command-line tools for
comparative genomics and biological sequence analysis.

Structural data and structure prediction can complement
these analyses. However, retrieving existing structures
and computing new predictions are distinct operations.

An existing AlphaFold 3 launcher supports FASTA and JSON
inputs, local execution, Slurm submission and resource
estimation. Its implementation combines scientific
processing, execution and site-specific configuration.

ROTIFER needs a portable integration without duplicating
the functionality of AlphaFold or workflow engines.

## Decision

Keep structural data retrieval separate from prediction.

Implement prediction functionality as small Python modules
for input handling, resource planning, execution and result
processing.

Expose the prediction interface through the `af3` command
and the Python library.

Use AlphaFold 3 as an external program. Do not bundle its
model parameters, databases or inference implementation.

Evaluate Snakemake as the single workflow engine for local
and HPC execution, following existing ROTIFER precedents.
Keep scientific functions independent of Snakemake.

Store installation paths and hardware-specific policies
in external configuration files.

Preserve native AlphaFold input parameters and molecular
entities. Do not silently alter sequences, stoichiometry
or molecular complexes to satisfy resource constraints.

## Alternatives considered

- Extend the existing launcher: retains unnecessary
  coupling between scientific and execution logic.
- SciNexus: provides composable scientific applications,
  but would introduce an additional application framework.
- Nextflow: provides portable workflow execution but adds
  another workflow ecosystem to ROTIFER.
- Custom Slurm scheduler: duplicates responsibilities
  already handled by established workflow engines.
- No integration: leaves structural prediction outside
  ROTIFER's analysis workflows.

## Consequences

The Python API remains usable without an HPC scheduler.

Workflow execution introduces an optional dependency
on Snakemake and its relevant executor plugin.

Hardware-specific resource estimates require validation.

Compatibility with existing launcher arguments will be
evaluated explicitly rather than assumed.

The AlphaFold data cursor will follow ROTIFER's cursor
contracts and can be implemented independently.

## Validation

- Offline unit tests for input handling and planning.
- Regression tests for existing launcher behavior.
- Native AlphaFold input compatibility tests.
- Workflow tests with a simulated prediction executable.
- Slurm tests for resource requests and job arrays.
- Controlled CPU and GPU benchmarks.
- Verification of molecular identity and output integrity.

## References

- https://github.com/leepusp/rotifer/issues/95
- https://github.com/leepusp/rotifer/issues/110
- https://github.com/google-deepmind/alphafold3
- https://snakemake.github.io/
