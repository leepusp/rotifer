# Review checklist

The independent reviewer answers every question with **yes** or **no** and
one line of evidence (a file and line, a command and its output). Any **no**
blocks the hand-over until it is fixed or the maintainer accepts it.

The reviewer gets only the diff, [AGENTS.md](../AGENTS.md) and this file,
not the author's reasoning.

## Correct

1. Does the code do what the issue asks, including edge cases (empty input,
   missing files, bad types, large inputs)?
2. Do errors fail loudly with a clear message, without being swallowed?

## Necessary

3. Could any added line, function, parameter or file be deleted with no loss?
   (A **yes** here is a **no** for the PR.)
4. Is every new dependency, abstraction or configuration option required by
   the issue, not by a guess about the future?

## Simple

5. Is this the simplest design that fully solves the problem?
6. Is there no duplicated logic, either within the diff or with existing code?

## Clear

7. Do names say what things are and do, in the domain's words?
8. Do public functions and classes have type hints and docstrings?

## Tested

9. Would the tests fail if the changed code were broken? Name one mutation
   (a flipped condition, a changed constant) and the test that catches it.
10. Do the tests check results, not just that the code runs?
11. Do the tests follow [the testing rules](../docs/contributing/testing.md)?

## In scope

12. Does the PR close exactly one issue and stay inside its scope and one
    module or area?
13. Are mechanical changes in their own commits?
14. Is there no interface change, or does an approved ADR cover it?

## Clean

15. Is the diff free of debug prints, commented-out code, TODOs without an
    issue number, scratch files and unrelated formatting changes?
16. Is there a changelog fragment, or a "No changelog: <reason>" line?
