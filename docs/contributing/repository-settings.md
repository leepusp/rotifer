# Repository settings

For maintainers with the admin role. Most rules in {ghsrc}`GOVERNANCE.md`
are enforced by GitHub settings; the branch and tag rules are kept as
files in {ghsrc}`.github/rulesets/`, so that changing them goes through a
pull request like everything else. Some rules stay with the maintainer,
who checks them before merging: the advisor's approval of ADRs and its
order after the first review (code owners can only name the first
reviewer), and the advisor's approval of changes to GOVERNANCE.md.

## What is enforced, and where

```{list-table}
:header-rows: 1

* - Rule
  - Enforced by
* - Changes reach `master` and `release/*` only through a pull request
    with one approval from someone other than the author, an approval
    from a code owner ({ghsrc}`.github/CODEOWNERS`), every review thread
    resolved, and the most recent push approved by someone other than
    its pusher. A new push dismisses earlier approvals.
  - `master-protection.json`, `release-protection.json`
* - The checks `CI passed` (tests, build, docs, clean install,
    guardrails) and `check` (the PR rules) pass before merging, reported
    by GitHub Actions. They are not required when a branch is created.
  - same files, `required_status_checks`
* - Release branches take squash merges only, with linear history;
    `master` takes merge commits only (release pull requests)
  - same files, `allowed_merge_methods` and `required_linear_history`
* - Nobody can force-push to or delete `master`, or force-push to a
    release branch
  - `master-integrity.json`, `release-integrity.json`, with an empty
    bypass list
* - Only admins create and delete release branches
  - `release-lifecycle.json`
* - Only admins create, move or delete `v*` release tags
  - `release-tags.json`
```

Force-push and deletion rules live in rulesets with an empty bypass list
on purpose: a bypass applies to every rule in its ruleset, so keeping them
apart means no bypass can rewrite history.

## The admin bypass

Admins can bypass `master-protection.json` and `release-protection.json`
only **through a pull request** ("For pull requests only"). Nobody pushes
directly to `master` or a release branch, not even an admin; version and
changelog commits for a release go through a pull request too.

The bypass lets an admin merge a pull request without meeting every rule,
checks included. Use it in one case: when the author is the only code
owner of a path the pull request touches, because GitHub does not let
authors approve their own pull requests. For example, a pull request by
castlelli that changes `.github/` can never get a code-owner approval. Before
bypassing, make sure `CI passed` and `check` are green and another reviewer
has approved; the bypass is recorded on the pull request and in the audit
log.

## Applying the settings

`CI passed` and `check` must exist before the rulesets that require them:
merge the CI workflow and the PR rules check first. Then, from a clone of
`release/0.2.0` or later, with the GitHub CLI logged in as an admin:

```bash
for f in .github/rulesets/*.json; do
  gh api -X POST repos/leepusp/rotifer/rulesets --input "$f"
done
```

or, in the web interface, Settings › Rules › Rulesets › New ruleset ›
Import a ruleset, once per file.

Merge methods and branch cleanup (Settings › General › Pull Requests).
With automatic branch deletion, merging the release pull request deletes
its release branch, and GitHub retargets the pull requests still open on
it to `master`. Before merging a release pull request, create the next
release branch and retarget the open pull requests to it.

```bash
gh api -X PATCH repos/leepusp/rotifer \
  -F allow_merge_commit=true -F allow_squash_merge=true \
  -F allow_rebase_merge=false -F allow_auto_merge=false \
  -F delete_branch_on_merge=true \
  -f squash_merge_commit_title=PR_TITLE -f squash_merge_commit_message=PR_BODY
```

Actions (Settings › Actions › General): require approval for fork pull
request workflows from all external contributors, give workflows
read-only repository contents permission, and do not allow GitHub Actions
to create or approve pull requests.

Security (Settings › Advanced Security): turn on secret scanning and push
protection.

Guardrails (Settings › Secrets and variables › Actions), read by the CI
`Guardrails` job: the secret `PROTECTED_PATHS` (maintainer-only paths, one
per line) and the variables `AGENT_LOGIN` (the agent GitHub App's
`<name>[bot]` login) and `AGENT_COMMIT_EMAIL` (the address agent commits
must be authored with). A check whose setting is missing is skipped.

Check the result:

```bash
gh api repos/leepusp/rotifer/rulesets --jq '.[] | "\(.id) \(.name) \(.enforcement)"'
gh api repos/leepusp/rotifer/rules/branches/master --jq '.[].type'
gh api repos/leepusp/rotifer/rules/branches/release/0.2.0 --jq '.[].type'
```

## Changing the settings

The JSON files are the source of truth. To change a rule, open a pull
request that edits the file and, after it merges, apply it to the existing
ruleset by its ID:

```bash
gh api repos/leepusp/rotifer/rulesets --jq '.[] | "\(.id) \(.name)"'
gh api -X PUT repos/leepusp/rotifer/rulesets/<id> \
  --input .github/rulesets/master-protection.json
```

A rule changed only in the web interface drifts from its file, and the next
`PUT` silently reverts it, so do not edit rulesets there.
