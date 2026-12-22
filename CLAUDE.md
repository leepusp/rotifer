# CLAUDE.md

@AGENTS.md

## Claude Code

- Use `/plan` before writing code, `/review` for the independent review and
  `/done` before opening a pull request. They live in `.claude/commands/`.
- For the independent review, start a fresh subagent and give it only the
  diff, `AGENTS.md` and `.github/review-checklist.md`, not your reasoning.
