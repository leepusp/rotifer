# ADR 0001: Compatibility and deprecation

Status: Proposed

Date: 2026-12-22

Deciders: Robson F. de Souza, Vinicius Castelli

Issue: #55

PR: #

## Context

ROTIFER is being refactored module by module in 2027 (#59, #105, #110,
#35), and almost every refactor moves or renames something that lab
scripts, notebooks and pipelines call. The refactors so far keep the old
names as shims that warn and delegate, but the project has no single rule
for how long a shim lives or what its warning says. Today there are three:

- the wave 1 pull requests (#132, #154, #163, #174, #176) and their
  trackers (#153, #157, #160, #173, #175) set a calendar date,
  2026-11-30, which passed before any release contained the warnings;
- `rotifer.taxonomy.utils` and `bin/_rotifer_removed` say "the next
  release (1.0.0)", although the next release is 0.2.0;
- the changelog fragments say "the next release" without a number.

No release has been published since v0.0.1, so no user has yet received
any of these warnings through a release. From v0.2.0 on, releases are
monthly (ADR 0002), which makes "one release" a short and predictable
period. Version 1.0.0, on 2027-08-31, freezes the API.

## Decision

1. **Public API.** These are public, and changing them follows this ADR:
   names importable from `rotifer.*` that do not start with an
   underscore; command line tools in `bin/` and the `rotifer` command,
   with their options; output file formats and their column names; and
   persistent formats that users keep, such as saved sessions. Anything
   with a leading underscore, and everything under `rotifer.devel`, is
   internal. A function removed from `rotifer.devel` that is known to
   have users MAY still get a deprecation, under the same rules.
2. **Releases, not dates.** A deprecation is counted in published
   releases. Its first release is the first published release that
   contains the warning, whenever the code merged. Warnings and
   documentation name the removal version, never a calendar date.
3. **Length.** Before 1.0, an item deprecated in 0.Y.0 is removed in
   0.(Y+1).0, not earlier. From 1.0.0 on, removals happen only in MAJOR
   releases: an item deprecated in any 1.x release is removed in 2.0.0 at
   the earliest. PATCH releases never deprecate or remove anything.
4. **Extensions.** Maintainers MAY keep an item longer when its removal
   would break a published pipeline with no replacement, or is blocked
   by work outside the deprecation. The reason and the new removal
   version MUST be recorded in the Deprecated section of the release
   that keeps it. Removing an item earlier than its announced version is
   not allowed.
5. **The warning.** Shims raise `FutureWarning`, which Python shows by
   default in scripts and notebooks, with `stacklevel` pointing at the
   caller. The message names the old name, the replacement, the removal
   version and the tracking issue, in this form:

   ```text
   rotifer.pandas.to_network is deprecated and will be removed in ROTIFER 0.3.0;
   use NeighborhoodDF.to_network instead (https://github.com/leepusp/rotifer/issues/160).
   ```

   A moved module keeps a small module at the old path that imports from
   the new one and warns on import. A reader for an old persistent format
   converts and warns, and is removed like any other shim.
6. **What every deprecation carries.** A tracking issue, a sub-issue of
   #104, that lists the removal steps; a `deprecated` changelog fragment
   that names the replacement and the removal version; and a test that
   the warning is raised. The removal pull request deletes the shim and
   its test, adds a `removed` fragment and closes the tracking issue.
7. **Changed results are not deprecations.** A fix that changes the
   numbers a function returns ships when it is ready, with a `results`
   changelog fragment, as described in {doc}`/contributing/changelog`.
8. **Settling the current shims.** Every deprecation merged into
   `release/0.2.0` or opened in a wave 1 pull request before v0.2.0 is
   cut has v0.2.0 (2027-01-15) as its first release and is removed in
   v0.3.0 (2027-02-28). This covers #153, #157, #160, #173, #175, the
   removed `bin/` tool names and the deprecations in the 0.2.0 changelog
   fragments. Their warning texts and tracking issues are changed from
   "2026-11-30" and "1.0.0" to "0.3.0" before v0.2.0 is cut.

## Alternatives considered

- **Calendar dates.** Dates are what the wave 1 shims used, and they
  already failed: the date passed before any user saw the warning.
  Dates also do not tell a user which version to pin.
- **Two releases before 1.0**, like scikit-learn. It gives users about
  two months instead of one. It was not chosen because before 1.0 the
  API is expected to move every month, each extra month of shims is
  code that every refactor must keep working, and Semantic Versioning
  allows breaking changes before 1.0. It remains the natural choice if
  users report that one month is too short.
- **Long deprecations, as in NumPy (NEP 23: at least a year).** Right for
  a library with a stable API and many downstream packages, too slow for
  a library that freezes its API eight months from now.
- **`DeprecationWarning` for library calls and `FutureWarning` for user
  facing changes**, as the Python documentation suggests. ROTIFER's users
  call it from scripts and notebooks, where a `DeprecationWarning` raised
  inside another module is hidden by default. Every current shim already
  uses `FutureWarning`, and one category is simpler to review.
- **No deprecation before 1.0, only breaking changes with notes.** Allowed
  by Semantic Versioning, but it breaks the lab's working scripts every
  month without warning.

## Consequences

- Users get at least one monthly release of warnings that say exactly
  what to use and which version removes the old name.
- The release checklist checks removals by version: every item listed in
  the previous release's Deprecated section is removed or extended with
  a recorded reason.
- Follow-up in #104, before v0.2.0 is cut: change the removal text in the
  shims and trackers listed in point 8 to 0.3.0, and add one private
  helper that builds the warning message so the format stays the same
  everywhere.
- {doc}`/contributing/releasing` follows this ADR. No user-visible change
  comes from the ADR itself, so it needs no changelog fragment.
- How versions and deprecations work after 2.0 is left to a later ADR.

## References

- [Semantic Versioning 2.0.0](https://semver.org)
- [NEP 23, Backwards compatibility and deprecation policy](https://numpy.org/neps/nep-0023-backwards-compatibility.html)
- [scikit-learn deprecation policy](https://scikit-learn.org/stable/developers/contributing.html#deprecation)
- [Python warnings: default filters](https://docs.python.org/3/library/warnings.html#default-warning-filter)
- ADR 0002, Branching and monthly releases
