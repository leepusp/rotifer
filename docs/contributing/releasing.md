# Releasing

For maintainers who cut a release. MUST, SHOULD and MAY are used as defined in [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119).

Contributors add changelog fragments as they work, as described in {doc}`changelog`. The release adds up those fragments. The result is published on the {doc}`/changelog` page.

## When releases happen

Releases happen when ready, with no fixed schedule. Any maintainer MAY propose one by opening an issue titled "Release X.Y.Z".

## Version numbers and tags

Versions follow [SemVer](https://semver.org) and are written as [PEP 440](https://peps.python.org/pep-0440/) versions. What counts as a breaking change, and how long a deprecation lasts, is set out in [Compatibility and deprecation](https://leepusp.github.io/rotifer/contributing/compatibility.html).

Tags are `vMAJOR.MINOR.PATCH`, and pre-releases are `vX.Y.ZrcN`. The old tag style `v.0.1.0.a` is not used again.

The version is set in one place: `setup.py` today, and `pyproject.toml` once packaging moves there.

## The release branch

Every change goes into a release branch before it reaches `master`. Each release has its own branch, `release/X.Y.Z`, created from `master` when work on that release begins. Pull requests for the release MUST target that branch, not `master`, and are merged into it as they are approved.

`master` only receives release branches, so it always holds the latest release. The only other way a change reaches `master` is the emergency bypass in the [contribution policy](https://leepusp.github.io/rotifer/contributing/policy.html), and such a change is then cherry-picked into the open release branch through a pull request.

To open the branch for the next release:

```bash
git switch master
git pull
git switch -c release/X.Y.Z
git push -u origin release/X.Y.Z
```

A pull request opened before the branch existed, or against the wrong base, is moved to it by changing its base branch.

## Release steps

When everything planned for the release is merged into `release/X.Y.Z`, the release manager makes the commits in steps 2 to 4 directly on the release branch. The rulesets allow this for the maintain and admin roles, and the commits are reviewed in the release pull request (step 6).

1. Update the release branch.

   ```bash
   git switch release/X.Y.Z
   git pull
   ```

2. Set the new version in `setup.py`.

3. Build the changelog section. This writes `CHANGELOG.md` and deletes the fragments. Preview it first with `--draft`.

   ```bash
   towncrier build --draft --version X.Y.Z
   towncrier build --version X.Y.Z --yes
   ```

4. Add the Highlights to the new section, and the Contributors list. Get the contributors from the commits since the previous tag.

   ```bash
   git shortlog -sn vPREV..HEAD
   ```

5. Check the deprecations, as described in the next section.

6. Open the release pull request, from `release/X.Y.Z` into `master`. It needs one maintainer approval. The reviewer checks that every `breaking`, `results` and `deprecated` entry says what to do, and that items deprecated in the previous release are removed or have a recorded extension.

   ```bash
   gh pr create --base master --head release/X.Y.Z --title "Release X.Y.Z"
   ```

   Merge it by rebase, not squash, so that every pull request keeps its own commit on `master`. Merge commits are not allowed, because `master` keeps a linear history.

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

9. Open the branch for the next release, as described under "The release branch" above, and delete `release/X.Y.Z`.

## Removing deprecations due in this release

A deprecated item spends exactly one release deprecated and is removed in the next one. Before the release, find what is due:

```bash
grep -rn "DeprecationWarning" lib bin
```

Compare the result with the Deprecated section of the previous release in `CHANGELOG.md`. Every item listed there MUST be removed in this release, and each removal gets a `removed` fragment.

Only in extraordinary circumstances MAY maintainers keep an item longer. The reason MUST be recorded in the Deprecated section of the release that keeps it.

## Yanking a release

A bad release is never re-tagged or deleted. Publish a PATCH release that fixes it, and mark the bad release in its `CHANGELOG.md` heading, with the reason below it:

```markdown
## [X.Y.Z] - YYYY-MM-DD [YANKED]
```

See [PEP 592](https://peps.python.org/pep-0592/) for the same idea in Python package indexes.
