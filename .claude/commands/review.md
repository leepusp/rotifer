---
description: Run the independent review of the current branch
---

Commit your work first, so the diff includes new files. Then start a fresh
subagent for the review. Give it only:

- the output of `git diff "$(git merge-base HEAD origin/release/0.2.0)"`
  (use the open release branch if it is no longer 0.2.0);
- `AGENTS.md`;
- `.github/review-checklist.md`.

Do not give it your plan or your reasoning. Ask it to answer every checklist
question with yes or no and one line of evidence, and to list findings by
severity.

Then fix every finding, or explain in one line why it does not apply, and
run the review again until every answer is clean.
