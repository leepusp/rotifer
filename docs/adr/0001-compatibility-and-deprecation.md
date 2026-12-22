# ADR 0001: Compatibility and deprecation

Status: Proposed

Date: 2026-12-22

Deciders: (filled in on approval)

Issue: #55

PR: #194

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
period. Version 1.0.0, on 2027-08-31, is where users can start to rely
on a stable API.

Other scientific Python projects protect users with time, not with
release counts: Biopython keeps deprecated code for at least two
releases and one year, Bioconductor for three release cycles (about 18
months), NumPy for at least two releases or one year (NEP 23). pandas,
and Scanpy as far as it can, remove deprecated code only in major
versions. None of them releases monthly.

The contribution policy proposed in #167 includes a compatibility page
with a first version of these rules. This ADR records the decision; that
page restates it (see Consequences).

## Decision

1. **Public API.** These are public, and changing them follows this ADR:
   names importable from `rotifer.*` that do not start with an
   underscore; command line tools in `bin/` and the `rotifer` command,
   with their options; output file formats and their column names; and
   persistent formats that users keep, such as saved sessions. Anything
   with a leading underscore, and everything under `rotifer.devel`, is
   internal. A function removed from `rotifer.devel` that is known to
   have users still gets one release of deprecation, under the same
   rules, so that lab members' code keeps working through the move.
2. **Releases, not dates.** A deprecation is counted in published
   releases. Its first release is the first published release that
   contains the warning, whenever the code merged. Warnings and
   documentation name the removal version, never a calendar date.
3. **Length.** Before 1.0, an item deprecated in a 0.Y.0 release is
   removed in the next release (normally 0.(Y+1).0), not earlier. From
   1.0.0 on, an item is removed no earlier than the first monthly release
   dated at least six months after the release that introduced its
   warning, whatever that release's number: an item deprecated in 1.0.0
   (2027-08-31) goes in the release at the end of February 2028 at the
   earliest. PATCH releases never deprecate or remove anything.
4. **Not strict Semantic Versioning.** Because removals from 1.0 on can
   happen in a MINOR release, ROTIFER does not follow strict Semantic
   Versioning, and its documentation does not claim to. Version numbers
   keep the MAJOR.MINOR.PATCH form: a MAJOR release marks a milestone of
   the roadmap, such as 2.0.0, and does not by itself allow removals that
   the six-month rule does not; a PATCH release only fixes bugs. What
   users rely on is the warning, which always names the release that
   removes the item.
5. **Extensions.** Maintainers MAY keep an item longer when its removal
   would break a published pipeline with no replacement, or is blocked
   by work outside the deprecation. The reason and the new removal
   version MUST be recorded in the Deprecated section of the release
   that keeps it. Removing an item earlier than its announced version is
   not allowed.
6. **The warning.** Shims raise `FutureWarning`, which Python shows by
   default in scripts and notebooks, with `stacklevel` pointing at the
   caller. The message names the old name, the replacement, the removal
   version and the tracking issue, in this form:

   ```text
   rotifer.taxonomy.utils.loadPreferredTaxa is deprecated and will be removed in ROTIFER 0.3.0;
   use rotifer.taxonomy.utils.load_preferred_taxa instead (https://github.com/leepusp/rotifer/issues/160).
   ```

   A moved module keeps a small module at the old path that imports from
   the new one and warns on import. A reader for an old persistent format
   converts and warns, and is removed like any other shim. A deprecated
   command line tool or option keeps working and prints the same message
   on standard error. A removed tool's name MAY point to a placeholder
   that prints what to use instead and exits with an error; the
   placeholder is the removal notice, not a deprecation, and is deleted
   one release later.
7. **What every deprecation carries.** A tracking issue, a sub-issue of
   #104, that lists the removal steps; a `deprecated` changelog fragment
   that names the replacement and the removal version; and a test that
   the warning (or, for a command line tool, the message) is emitted. The removal pull request deletes the shim and
   its test, adds a `removed` fragment and closes the tracking issue.
8. **Changed results are not deprecations.** A fix that changes the
   numbers a function returns ships when it is ready, with a `results`
   changelog fragment, as described in {doc}`/contributing/changelog`.
9. **Provisional items.** A new public item MAY ship as provisional
   when an ADR that is still pending will settle its final form. Its
   docstring and its `added` changelog fragment say that it is
   provisional and name that ADR. Until that ADR is accepted and the
   item is declared stable, it MAY change or be removed without a
   deprecation period; the change still gets a changelog fragment. Only
   items that have never been released as stable can be provisional:
   nothing already released without the mark can be given it later.
10. **Settling the current shims.** Every deprecation merged into
   `release/0.2.0` before v0.2.0 is cut has v0.2.0 (2027-01-15) as its
   first release and is removed in v0.3.0 (2027-02-28). This covers the
   wave 1 shims tracked in #153, #157, #160, #173 and #175 if their pull
   requests merge in time, and the deprecations already in the 0.2.0
   changelog fragments. A wave 1 pull request that merges later follows
   points 2 and 3. The placeholders for the removed `bin/` tool names
   are deleted in v0.3.0. The texts that still say "2026-11-30", "1.0.0"
   or "the next release" are changed to name 0.3.0 before v0.2.0 is cut.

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
- **Long deprecations before 1.0, as in Biopython, Bioconductor or NumPy
  (a year or more).** Right for a library with a stable API and many
  downstream packages, too slow for a library that reaches its stable
  API eight months from now. From 1.0 the six-month rule follows the
  same idea at a shorter scale.
- **From 1.0, removals only in MAJOR releases (strict Semantic
  Versioning), as in pandas.** Removals would then wait for the next
  MAJOR release whatever the time passed: code deprecated in 1.3.0 would
  have two weeks before 2.0.0, and code deprecated in 2.1.0 could wait a
  year or more for 3.0.0. A fixed minimum time is fairer to users and
  keeps the code from carrying shims indefinitely. The cost is that the
  version number alone does not say whether an upgrade removes
  anything.
- **`DeprecationWarning` for library calls and `FutureWarning` for user
  facing changes**, as the Python documentation suggests. ROTIFER's users
  call it from scripts and notebooks, and also through their own helper
  modules and pipelines; a `DeprecationWarning` is shown only when the
  calling line is in `__main__`, so calls from those modules hide it.
  Every current shim already uses `FutureWarning`, and one category is
  simpler to review. This replaces the split rule in #167's draft.
- **No deprecation before 1.0, only breaking changes with notes.** Allowed
  by Semantic Versioning before 1.0, but it breaks the lab's working scripts every
  month without warning.

## Consequences

- Users get at least one monthly release of warnings before 1.0, and at
  least six months from 1.0, and every warning says exactly what to use
  and which version removes the old name.
- The release checklist checks removals by version: every item listed in
  the previous release's Deprecated section is removed or extended with
  a recorded reason.
- Follow-up in #104, before v0.2.0 is cut: change the removal text to
  0.3.0 in the wave 1 shims and trackers, `rotifer.taxonomy.utils`,
  `bin/_rotifer_removed`, `docs/taxonomy/index.md`, `docs/cli/index.md`
  and the `deprecated` fragments 138, 147 and 169; and add one private
  helper that builds the warning message so the format stays the same
  everywhere.
- {doc}`/contributing/releasing` and {doc}`/contributing/changelog`
  follow this ADR in the same pull request. The compatibility page of
  #167 is changed to follow it too, whichever of the two pull requests
  merges second: one warning category, the message naming the removal
  version, the six-month rule from 1.0 without strict Semantic
  Versioning, the `rotifer` command and persistent formats as public
  API, and the two extension criteria.
- No user-visible change comes from the ADR itself, so it needs no
  changelog fragment.

## References

- [Semantic Versioning 2.0.0](https://semver.org)
- [NEP 23, Backwards compatibility and deprecation policy](https://numpy.org/neps/nep-0023-backwards-compatibility.html)
- [Biopython deprecation policy](https://biopython.org/wiki/Deprecation_policy)
- [Bioconductor: deprecating functions](https://github.com/Bioconductor/bioconductor.org/blob/devel/content/developers/how-to/deprecation.md)
- [pandas version policy](https://pandas.pydata.org/docs/development/policies.html)
- [Scanpy versioning](https://github.com/scverse/scanpy/blob/main/docs/dev/versioning.md)
- [scikit-learn deprecation policy](https://scikit-learn.org/stable/developers/contributing.html#deprecation)
- [Python warnings: default filters](https://docs.python.org/3/library/warnings.html#default-warning-filter)
- ADR 0002, Branching and monthly releases
