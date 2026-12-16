# Repository settings

For maintainers with the admin role. The rules in the {doc}`policy`
are enforced by GitHub settings, and those settings are kept as files
in the repository so that any change to them goes through review like
everything else.

MUST, SHOULD and MAY are used as defined in the {doc}`policy`.

## What is enforced, and where

```{list-table}
:header-rows: 1

* - Rule
  - Enforced by
* - Changes reach `master` only through a pull request, with one
    approval from someone other than the author
  - {ghsrc}`.github/rulesets/master-protection.json`
* - Changes reach a `release/*` branch only through a pull request,
    with the same rules, except the release commits
  - {ghsrc}`.github/rulesets/release-protection.json`, with a bypass
    for the `maintain` and `admin` roles so release managers can push
    the version and changelog commits
* - The most recent push to a pull request is approved by someone
    other than its pusher
  - same file, `require_last_push_approval`
* - All review threads are resolved before merging
  - same file, `required_review_thread_resolution`
* - Release pull requests merge into `master` by rebase only;
    pull requests into release branches by squash or rebase; linear
    history everywhere
  - `allowed_merge_methods` and `required_linear_history` in
    `master-protection.json` and `release-protection.json`; merge
    commits are also turned off in the repository settings
* - Admins can push directly in an emergency
  - same file, bypass for the `admin` repository role
* - Nobody can force-push to or delete `master`
  - {ghsrc}`.github/rulesets/master-integrity.json`, which has no
    bypass list
* - Nobody can force-push to a release branch
  - {ghsrc}`.github/rulesets/release-integrity.json`, which has no
    bypass list. Deletion stays allowed, because a release branch is
    deleted after its release
* - Maintainers are asked to review automatically
  - {ghsrc}`.github/CODEOWNERS`
* - Vulnerabilities are reported privately
  - private vulnerability reporting, see {ghsrc}`SECURITY.md`
```

The force-push and deletion rules are kept in separate rulesets on
purpose, for `master` and for release branches alike. A bypass in a
GitHub ruleset applies to every rule in it, so those rules live in
rulesets with an empty bypass list. That way the emergency bypass,
and the release managers' bypass on release branches, let a
maintainer push a commit but never rewrite history.

There are no required status checks yet. A test workflow will be added
in a later pull request, and its job will then be added to
`master-protection.json` and `release-protection.json` as a
`required_status_checks` rule. Until
then, contributors run the tests locally (see {doc}`code-standards`).

## Applying the settings

The settings take effect on 2026-12-01. An admin runs the commands
below from a clone of the repository at that date, with the GitHub CLI
logged in as an account that has the admin role on `leepusp/rotifer`.

Create the four rulesets:

```bash
gh api -X POST repos/leepusp/rotifer/rulesets \
  --input .github/rulesets/master-protection.json
gh api -X POST repos/leepusp/rotifer/rulesets \
  --input .github/rulesets/master-integrity.json
gh api -X POST repos/leepusp/rotifer/rulesets \
  --input .github/rulesets/release-protection.json
gh api -X POST repos/leepusp/rotifer/rulesets \
  --input .github/rulesets/release-integrity.json
```

Turn off merge commits and delete branches once their pull request is
merged:

```bash
gh api -X PATCH repos/leepusp/rotifer \
  -F allow_merge_commit=false \
  -F allow_squash_merge=true \
  -F allow_rebase_merge=true \
  -F delete_branch_on_merge=true
```

Turn on private vulnerability reporting:

```bash
gh api -X PUT repos/leepusp/rotifer/private-vulnerability-reporting
```

Check the result:

```bash
gh api repos/leepusp/rotifer/rulesets --jq '.[] | "\(.id) \(.name) \(.enforcement)"'
gh api repos/leepusp/rotifer/rules/branches/master --jq '.[].type'
gh api repos/leepusp/rotifer/rules/branches/release/0.2.0 --jq '.[].type'
gh api repos/leepusp/rotifer/private-vulnerability-reporting
```

## Changing the settings

The JSON files are the source of truth. To change a rule, open a pull
request that edits the file, get it approved as described in
{doc}`governance`, and after merging apply it to the existing ruleset
by its ID:

```bash
gh api repos/leepusp/rotifer/rulesets --jq '.[] | "\(.id) \(.name)"'
gh api -X PUT repos/leepusp/rotifer/rulesets/<id> \
  --input .github/rulesets/master-protection.json
```

A setting changed only in the GitHub web interface drifts from the
file, and the next `PUT` silently reverts it. Maintainers SHOULD NOT
edit rulesets in the web interface.

## Who can bypass

The bypass list of `master-protection.json` names the `admin`
repository role, and that of `release-protection.json` names the
`maintain` and `admin` roles. At the time of writing the admins are
leepbioinfo and castlelli. EdwardNSeven and andreaniml are
maintainers with the `write` role, so they cannot use the emergency
bypass or push release commits until an admin changes their role in
the repository's collaborator settings. Any use of the bypass is subject to the
follow-up rule in the {doc}`policy`.
