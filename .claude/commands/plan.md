---
description: Write the plan for an issue before any code
argument-hint: <issue number>
---

Read issue #$ARGUMENTS, the code it touches, its tests and any ADR it names.
Do not write code.

Then write a plan of at most 20 lines with these headings:

- **Scope**: what changes and what explicitly does not.
- **Files**: every file you expect to touch.
- **Interface impact**: public functions, classes, CLI options, file formats
  or results that change, or "None". If anything changes, stop: it needs an
  approved ADR.
- **Tests**: which behavior you pin first and which new tests fail before
  the change.
- **Risks**: what could break.

If the plan needs a new dependency, a CI or settings change, or anything
under the "ask first" rules in AGENTS.md, stop and ask.
