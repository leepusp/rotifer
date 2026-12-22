# Governance

This file says who decides what in ROTIFER and which rules every change
follows. How to set up a development environment and open a pull request is
in [CONTRIBUTING.md](CONTRIBUTING.md).

## Roles

| Role | Who | Responsibilities |
| --- | --- | --- |
| Maintainer | Vinicius Castelli ([@castlelli](https://github.com/castlelli)) | Decides scope, triages issues, reviews and merges pull requests, cuts releases. |
| Advisor | Robson F. de Souza ([@leepbioinfo](https://github.com/leepbioinfo)) | Approves the architecture, every architecture decision record (ADR) and every interface change. Reviews releases. |
| Co-advisor | Alan M. Durham | Gives feedback on the data models. |
| Reviewers | [@EdwardNSeven](https://github.com/EdwardNSeven), [@mlandreani](https://github.com/mlandreani), [@MarcosRocha29](https://github.com/MarcosRocha29), [@celso-vitor](https://github.com/celso-vitor) | Review pull requests. |
| Contributors | Anyone who opens an issue or a pull request | Follow the rules below. |

## Decisions

- Scope, priorities and merges are decided by the maintainer.
- An interface change is any change to public functions, classes, command
  line options, file formats or results that users depend on. Every
  interface change needs an ADR approved by the advisor before the code that
  depends on it is merged. The ADR process is in the
  [ADR guide](https://leepusp.github.io/rotifer/contributing/adr.html).
- An ADR pull request follows the same rules as any other pull request and
  is reviewed in a fixed order: first by
  [@EdwardNSeven](https://github.com/EdwardNSeven), then by the advisor.
  The maintainer requests the advisor's review only after the first
  reviewer's comments are handled and the ADR's status line reads
  `Accepted`, and merges only with the advisor's approval.
- Performance work changes the implementation, not the interface, and needs
  no ADR unless it changes behavior.

## Changes: one pull request, one purpose

Every pull request:

1. closes exactly one issue, with a `Closes #N` line, and stays inside that
   issue's scope;
2. touches one module or area (the `module:*` labels show which);
3. keeps mechanical changes (renames, moves, formatting) in separate commits;
4. pins the current behavior with tests before a refactor;
5. fills the three sections of the pull request template: Changed,
   Interface changes and Review focus.

The **PR rules** check fails a pull request that breaks rule 1 or 5, or
that targets `master` from any branch other than `release/*`. Release pull
requests (`release/*` into `master`) are exempt from rule 1.

GitHub closes issues automatically only from pull requests into `master`.
On a pull request into a release branch, `Closes #N` names the issue it
resolves, and the maintainer closes that issue when the pull request merges.

## Branches and merging

- Work happens on short-lived branches named `feature/<issue>-<short-title>`,
  `fix/<issue>-…`, `docs/<issue>-…` or `chore/<issue>-…`, based on the open
  release branch.
- Pull requests target the open release branch, `release/X.Y.Z`.
- `master` holds the latest release and receives merges from `release/*`
  branches only.
- A pull request merges only with green checks and an approving review. The
  same gate applies to hand-written and AI-assisted code.

## AI-assisted contributions

AI assistants may help write code, tests and documentation. The author
remains responsible for every line, as described in
[CONTRIBUTING.md](CONTRIBUTING.md#a-note-on-ai-assisted-contributions). An
AI-assisted pull request ends its description with the line
`Assisted by <agent names>`.

## Releases

Releases are cut from the open release branch and merged into `master`. The
steps are in the
[releasing guide](https://leepusp.github.io/rotifer/contributing/releasing.html).

## Changing this file

Changes to this file follow the same pull request rules and need approval
from both the maintainer and the advisor.
