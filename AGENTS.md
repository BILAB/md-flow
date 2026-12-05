# AGENTS.md

Rules for agents (Claude Code, Codex and others) that edit this repository.

## Documents in English and Japanese

Human-facing documents come in two languages, with a switch at the top,
following [t-0hmura/reaction-draw](https://github.com/t-0hmura/reaction-draw).

- Each English document `NAME.md` has a Japanese version `NAME.ja.md` in the
  same directory. English is the main version.
- The line after the title switches language. The current language is plain
  text; the other is a relative link.
  - In `README.md`: `English | [日本語](README.ja.md)`
  - In `README.ja.md`: `[English](README.md) | 日本語`
- When you change one version, change the other in the same commit, so that
  both say the same thing. If you cannot translate a change, say so in the
  report instead of leaving the versions out of step silently.
- Code blocks, commands, option names, file paths and numbers stay identical
  in both versions. Translate only the prose.
- Links between documents point to the same language: a link in
  `README.ja.md` goes to `docs/validation.ja.md` when it exists.

Scope:

- Covered: `README.md`, `benchmark.md`, `examples/*/README.md` and `docs/*.md`.
- Not covered: `CHANGELOG.md`, the agent skills under `skills/`,
  the templates under `src/mdflow/templates/` and the files under `tests/`.
  These stay in English only.

Existing documents without a Japanese version get one when they are next
edited, or in a separate commit that adds only translations.
