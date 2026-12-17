<!-- Read the contribution workflow first: https://leepusp.github.io/rotifer/contributing/workflow.html -->

## What and why

<!-- What does this change do, and why is it needed? -->

Closes #

## How it was tested

<!-- Which tests did you run, and on what data? Describe any manual checks. -->

## User-visible changes

<!-- None, or describe the change in behaviour, output, options or defaults. Mention any deprecations and their replacements. -->

## Scientific correctness

<!-- Delete this section unless the change touches coordinates, indexing, identifiers or numbers. If it does, explain how you checked the result on real data. -->

## AI assistance

<!-- None, or describe which parts were written or reviewed with AI tools. -->

## Checklist

- [ ] This PR targets the open release branch (`release/X.Y.Z`), not `master`.
- [ ] This PR contains one concern.
- [ ] For non-trivial changes, an issue is linked above.
- [ ] Tests are added or updated, and I ran them locally.
- [ ] Docstrings and docs are updated.
- [ ] A changelog fragment is in `changelog.d/`, or the description says "No changelog: <reason>".
- [ ] If this needs an ADR (new or removed package, persistent format, cross-module convention, central dependency, infrastructure), it is linked and accepted.
- [ ] No new code under `lib/rotifer/devel/`.
- [ ] No secrets, no files over 5 MB, and no notebook outputs.
- [ ] I have read and understood every line of this change.
