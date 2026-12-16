# AI agents in ALF

ALF supports two AI coding agents explicitly: **Claude Code** (Anthropic) and **Codex** (OpenAI). Both read the same
instructions, so a change is made in one place only.

| Path | What | Read by |
|---|---|---|
| `AGENTS.md` (root) | the shared instructions: what never to do, what to read, where things go, code rules, checks before "done" | Codex directly; Claude Code through the import in `.claude/CLAUDE.md` |
| `.claude/CLAUDE.md` | `@../AGENTS.md` plus what is specific to Claude Code | Claude Code |
| `.codex/config.toml` | project settings that are specific to Codex | Codex (trusted projects only) |
| `.claude/settings.json`, `.codex/hooks.json` | commands that run without a question (build, tests, checks, read-only `git` and `gh`), and one hook for both tools, `tools/hooks/agent_guard.py`: it refuses a new Markdown file outside the fixed list and a push to `ALF-QMC/ALF` (a help against mistakes, not a security boundary: `docs/security/threat-model.md`). Starting a job with `tools/alf-run.sh` asks first, because it runs any command | Claude Code; Codex after the hook is trusted once with `/hooks` |
| `.agents/skills/` | the shared skills: `alf-start` (start or continue from the issue and its handoff), `alf-handoff` (write the handoff), `alf-job` (long jobs with `tools/alf-run.sh` and `tools/alf-wait.sh`, no polling, hand-back lines) | Codex directly; Claude Code through the links in `.claude/skills/` (one copy only) |
| `.agents/prompts/` | prompts for agents, reviews and other recurring tasks, one file each, usable with both agents | by hand, or referenced from `AGENTS.md` |
| `docs/agents/` | configuration of the agent skills (issue tracker, triage labels, domain docs) | both, through `AGENTS.md` |
| `docs/ai/` | the linked files: `WORKFLOW.md` (issues, handoff, long jobs, several agents), `WHERE.md`, `DESIGN.md`, `CODEMAP.md` and `codemap/` | both, through `AGENTS.md` |

Rules:
- Shared text goes into `AGENTS.md` or a file it links; tool-specific settings only into `.claude/` or `.codex/`.
- `AGENTS.md` stays in the root: Codex looks for it there, and other tools (Cursor, GitHub Copilot, ...) read it too.
- A new prompt is one Markdown file in `.agents/prompts/` with a first line that says what it is for.
- The list of documentation files is fixed: `testsuite/Build.tests/check_ai_docs.py` (CI workflow "Docs check", ctest `ai-docs`) fails on a
  Markdown file that is not on its list, on a broken link and on an `AGENTS.md` above 8 KB.
