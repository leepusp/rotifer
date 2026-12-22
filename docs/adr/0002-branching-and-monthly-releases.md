# ADR 0002: Branching and monthly releases

Status: Proposed

Date: 2026-12-22

Deciders: (filled in on approval)

Issue: #55

PR: #194

## Context

ROTIFER has not been released since v0.0.1, in September 2024. Changes reached `master`
directly or through long-lived branches, so `master` never meant "a
version someone can install and cite". In late 2026 the project started
routing work through a release branch (`release/0.2.0`), but the rules
are spread over pull request discussions, and
{doc}`/contributing/releasing` still says that releases happen "when
ready, with no fixed schedule" and that the version lives in a
`setup.py` that no longer exists.

The 2027 roadmap needs a predictable rhythm: one developer with agents
merges many small pull requests, users need versions to pin and cite,
the documentation site publishes a `stable` and a `dev` version (#51),
and deprecations are counted in releases (ADR 0001). The roadmap fixes
the dates: v0.2.0 on 2027-01-15, v0.3.0 on 2027-02-28, then one release
at the end of each month, v1.0.0 on 2027-08-31 and v2.0.0 on 2027-12-15.

## Decision

1. **`master` holds the latest release.** It only receives release
   branches, through a release pull request. Nobody pushes to `master`
   or to a release branch directly: every change, release steps
   included, arrives through a pull request. A change that reaches
   `master` through the administrators' bypass is still a pull request,
   and is brought into the open release branch by another pull request
   right after.
2. **One open release branch.** Work for the next release goes into
   `release/X.Y.Z`. There is one such branch at a time, except while a
   PATCH release is being prepared (point 7).
3. **Work branches.** Each change is made on a short-lived branch named
   `feature/<issue>-<short-title>`, `fix/<issue>-...`, `docs/<issue>-...`
   or `chore/<issue>-...`, created from the open release branch. Its pull
   request targets that release branch, closes one issue, and is merged
   by squash, so each pull request becomes one commit. The branch is
   deleted after the merge.
4. **A monthly train.** Releases happen on fixed dates, whatever is
   ready: 2027-01-15 (0.2.0), 2027-02-28 (0.3.0), then the last day of
   each month from March to November (0.4.0 to 0.8.0, 1.0.0 on
   2027-08-31, 1.1.0 to 1.3.0), and 2027-12-15 (2.0.0). Dates for 2028
   are set by a later ADR. A release ships everything merged into its
   branch by its release candidate (point 5), and nothing waits for a
   feature: a pull request that is not merged in time goes into the next
   release. Roadmap
   headlines are targets, not promises. A release is only delayed when
   the release branch fails the CI gate (#53); then it is cut as soon as
   the gate is green again.
5. **Release candidate.** Three days before the release date the
   release manager sets the version to `X.Y.Zrc1` in `pyproject.toml`
   through a pull request into the release branch, and tags `vX.Y.Zrc1`
   on the merged commit; once release automation
   exists (#102) it is published as a pre-release. The candidate is the
   feature cut-off: after it only fixes merge, and each fix that needs
   testing gets the next candidate (`rc2`, ...).
6. **Cutting the release.** The release manager sets the version in
   `pyproject.toml` and builds the changelog with towncrier in one
   pull request into the release branch, and then opens the release pull request from `release/X.Y.Z`
   into `master`. It needs one approval, from the project's advisor,
   Robson F. de Souza. It is merged with a merge commit, so the release
   branch's commits, with the release candidate tags on them, reach
   `master` unchanged, each pull request still one commit. The merge
   commit on `master` is tagged `vX.Y.Z`.
7. **The next branch.** Right after the release, `release/X.Y+1.0` (or
   `X+1.0.0` for a MAJOR release) is created from `master`. Every open
   pull request is retargeted to it *before* the old release branch is
   deleted, because GitHub closes pull requests whose base branch is
   deleted.
8. **PATCH releases.** An urgent fix to the latest release goes into a
   `release/X.Y.(Z+1)` branch created from the `vX.Y.Z` tag, and is
   released the same way, on no fixed date. Older releases get no PATCH
   releases. The fix is then brought into
   the open release branch by a pull request.
9. **Versions.** Each monthly release is a MINOR release (0.2.0, 0.3.0,
   ..., 1.1.0, ...), except the roadmap's milestones 1.0.0 and 2.0.0. The
   numbers keep the MAJOR.MINOR.PATCH form without promising strict
   Semantic Versioning: what may be removed in which release is set by
   ADR 0001. Versions are written as PEP 440 versions and
   tagged `vMAJOR.MINOR.PATCH`; the old tag style `v.0.1.0.a` is not used
   again. `pyproject.toml` is the only place the version is written.

## Alternatives considered

- **Release when ready** (the current text). It has not produced a
  release since v0.0.1 in September 2024, and deprecations cannot be counted against
  releases that do not happen.
- **Trunk-based development on `master`** with tags for releases. Simpler
  in Git, but `master` would no longer be what users install, and the
  documentation's `stable` version would have no branch to follow.
- **Git Flow, with a permanent `develop` branch and release branches cut
  from it.** It adds a second long-lived branch that does what the open
  release branch already does.
- **Feature-based releases**, waiting for each release's headline. A
  single late feature would hold back every finished fix; the train keeps
  the rhythm and moves the late work instead.
- **Rebase or squash for the release pull request.** Rebase gives a
  linear `master`, but GitHub rewrites every commit it rebases, so the
  release candidate tags and the release branch's commits are no longer
  ancestors of `master`, and each next release branch shares no commits
  with the one before. Squash would also collapse a month of pull
  requests into one commit.

## Consequences

- Users get a release to pin at the end of every month, and maintainers
  never decide when to release, only what goes in.
- Anything merged is at most a month away from users, so a change needs
  to be finished, documented and tested when it merges; work that is not
  ready stays on its branch.
- The CI gate (#53) and branch rulesets on `master` and `release/*` are
  what make the train safe, and they are part of v0.2.0.
- Each release costs about an hour of the release manager's time
  (changelog, release pull request, tag, next branch, retargeting);
  release automation (#102) reduces it.
- {doc}`/contributing/releasing` follows this ADR. The ADR changes no
  code, so it needs no changelog fragment.

## References

- [Semantic Versioning 2.0.0](https://semver.org)
- [PEP 440, Version identification](https://peps.python.org/pep-0440/)
- ADR 0001, Compatibility and deprecation
