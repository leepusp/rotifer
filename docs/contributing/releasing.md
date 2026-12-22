# Releasing

For maintainers who cut a release. MUST, SHOULD and MAY are used as defined in [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119).

Contributors add changelog fragments as they work, as described in {doc}`changelog`. The release adds up those fragments. The result is published on the {doc}`/changelog` page.

## When releases happen

ROTIFER releases once a month, on the dates listed in {doc}`/adr/0002-branching-and-monthly-releases`. A release ships whatever is merged into its release branch by its release candidate, three days before the release date; nothing waits for a feature, and a pull request that is not merged in time goes into the next release. A release is only delayed when the release branch fails the CI gate.

## Release candidate

Three days before the release date:

1. Set the version to `X.Y.Zrc1` in `pyproject.toml` in a pull request into the release branch, and merge it.
2. Tag the merged commit on the release branch and push the tag. Only admins can create `v*` tags.

   ```bash
   git tag -a vX.Y.Zrc1 -m "ROTIFER X.Y.Z release candidate 1"
   git push origin vX.Y.Zrc1
   ```

From then until the release only fixes merge. A fix that needs testing gets the next candidate, `rc2`, the same way.

## Version numbers and tags

Versions have the form MAJOR.MINOR.PATCH, written as [PEP 440](https://peps.python.org/pep-0440/) versions: each monthly release is a MINOR release, MAJOR releases mark roadmap milestones such as 1.0.0 and 2.0.0, and PATCH releases only fix bugs. ROTIFER does not follow strict [SemVer](https://semver.org): from 1.0, a deprecated item can be removed in a MINOR release once its six months have passed. What counts as a breaking change, and how long a deprecation lasts, is set out in {doc}`/adr/0001-compatibility-and-deprecation`.

Tags are `vMAJOR.MINOR.PATCH`, and pre-releases are `vX.Y.ZrcN`. The old tag style `v.0.1.0.a` is not used again.

The version is set in one place: the `version` field of `pyproject.toml`.

## The release branch

Every change goes into a release branch before it reaches `master`. Each release has its own branch, `release/X.Y.Z`, created from `master` when work on that release begins. Pull requests for the release MUST target that branch, not `master`, and are merged into it as they are approved.

`master` only receives release branches, so it always holds the latest release. Nobody pushes to `master` or to a release branch directly: every change, including the release steps below, goes through a pull request. A change that reaches `master` through the administrators' bypass is then brought into the open release branch through another pull request.

To open the branch for the next release:

```bash
git switch master
git pull
git switch -c release/X.Y.Z
git push -u origin release/X.Y.Z
```

A pull request opened before the branch existed, or against the wrong base, is moved to it by changing its base branch.

## Release steps

On the release date the release manager makes steps 2 to 4 on a branch `chore/release-X.Y.Z` and merges them into the release branch through a pull request, before opening the release pull request (step 6).

1. Update the release branch and start the preparation branch.

   ```bash
   git switch release/X.Y.Z
   git pull
   git switch -c chore/release-X.Y.Z
   ```

2. Set the new version in `pyproject.toml`.

3. Build the changelog section. This writes `CHANGELOG.md` and deletes the fragments. Preview it first with `--draft`.

   ```bash
   towncrier build --draft --version X.Y.Z
   towncrier build --version X.Y.Z --yes
   ```

4. Add the Highlights to the new section, and the Contributors list. Get the contributors from the commits since the previous tag.

   ```bash
   git shortlog -sn vPREV..HEAD
   ```

5. Check the deprecations, as described in the next section. Then open the pull request from `chore/release-X.Y.Z` into `release/X.Y.Z` and merge it once it is approved and green.

6. Open the release pull request, from `release/X.Y.Z` into `master`. It needs one approval, from the project's advisor. The reviewer checks that every `breaking`, `results` and `deprecated` entry says what to do, and that items due for removal in this release are removed or have a recorded extension.

   ```bash
   gh pr create --base master --head release/X.Y.Z --title "Release X.Y.Z"
   ```

   Merge it with a merge commit, not by squash or rebase, so that the release branch's commits and their release candidate tags reach `master` unchanged, each pull request still one commit.

7. After the merge, tag the merge result on `master` and push the tag.

   ```bash
   git switch master
   git pull
   git tag -a vX.Y.Z -m "ROTIFER X.Y.Z"
   git push origin vX.Y.Z
   ```

8. Create the GitHub release, using the new section of `CHANGELOG.md` as the notes.

   ```bash
   gh release create vX.Y.Z --title "ROTIFER X.Y.Z" --notes-file <section>
   ```

9. Open the branch for the next release, as described under "The release branch" above. Retarget every open pull request from `release/X.Y.Z` to the new branch, and only then delete `release/X.Y.Z`: GitHub closes pull requests whose base branch is deleted.

   ```bash
   gh pr list --base release/X.Y.Z --json number --jq '.[].number' |
     xargs -I{} gh pr edit {} --base release/X.Y+1.0
   ```

## PATCH releases

An urgent fix to the latest release does not wait for the next monthly release. Create `release/X.Y.(Z+1)` from the `vX.Y.Z` tag, merge the fix into it through a pull request, and follow the release steps above. Then bring the fix into the open release branch with another pull request. PATCH releases never deprecate or remove anything, and older releases get none.

## Removing deprecations due in this release

A deprecated item spends one release deprecated, counted from the first published release that contains its warning, and is removed in the next release. From 1.0 on, it is removed no earlier than the first release dated at least six months after the release that introduced its warning. Each warning names the release that removes it. The full rule is {doc}`/adr/0001-compatibility-and-deprecation`. Before the release, find what is due:

```bash
grep -rn "removed in ROTIFER X.Y.Z" lib bin
```

Compare the result with the Deprecated sections of earlier releases in `CHANGELOG.md`. Every item whose removal version is this release MUST be removed in it, and each removal gets a `removed` fragment and closes its tracking issue.

Items that shipped marked as provisional, naming the ADR that will settle them, MAY change or be removed without a deprecation period until that ADR is accepted, as set out in ADR 0001.

Maintainers MAY keep an item longer only when its removal would break a published pipeline with no replacement, or is blocked by work outside the deprecation. The reason and the new removal version MUST be recorded in the Deprecated section of the release that keeps it.

## Yanking a release

A bad release is never re-tagged or deleted. Publish a PATCH release that fixes it, and mark the bad release in its `CHANGELOG.md` heading, with the reason below it:

```markdown
## [X.Y.Z] - YYYY-MM-DD [YANKED]
```

See [PEP 592](https://peps.python.org/pep-0592/) for the same idea in Python package indexes.
