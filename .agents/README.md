# AI agents in ALF

ALF supports two AI coding agents explicitly: **Claude Code** (Anthropic) and **Codex** (OpenAI). Both read the same
instructions, so a change is made in one place only.

**Status:** the set-up is not finished: the folders exist, but settings, prompts and skills are still to do
(luisthremer/ALF#314).

| Path | What | Read by |
|---|---|---|
| `AGENTS.md` (root) | the shared instructions: what goes where, code rules, branches and commits, checks before "done", agent skills | Codex directly; Claude Code through the import in `.claude/CLAUDE.md` |
| `.claude/CLAUDE.md` | `@../AGENTS.md` plus what is specific to Claude Code | Claude Code |
| `.codex/config.toml` | project settings that are specific to Codex | Codex (trusted projects only) |
| `.agents/prompts/` | prompts for agents, reviews and other recurring tasks, one file each, usable with both agents | by hand, or referenced from `AGENTS.md` |
| `docs/agents/` | configuration of the agent skills (issue tracker, triage labels, domain docs) | both, through `AGENTS.md` |
| `docs/ai/` | background for agents: code map, branching, phase records, the owner's files (`docs/ai/manager/`) | both, through `AGENTS.md` |

Rules:
- Shared text goes into `AGENTS.md` or a file it links; tool-specific settings only into `.claude/` or `.codex/`.
- `AGENTS.md` stays in the root: Codex looks for it there, and other tools (Cursor, GitHub Copilot, ...) read it too.
- A new prompt is one Markdown file in `.agents/prompts/` with a first line that says what it is for.
