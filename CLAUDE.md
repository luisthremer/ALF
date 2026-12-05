# CLAUDE.md

Read [`AGENTS.md`](AGENTS.md) first. It holds the rules for AI agents on this branch: what goes where in
ALF, the code rules, the branch and commit workflow, and links to the code map
(`docs/ai/CODEMAP.md`) and the current phase (`docs/ai/phase2/`).

Planning: ponytail off. Coding: `ponytail` skill (subagents: `lite`).

## Agent skills

### Issue tracker

Issues live in GitHub Issues on luisthremer/ALF, managed with the `gh` CLI. See `docs/agents/issue-tracker.md`.

### Triage labels

The five default labels (needs-triage, needs-info, ready-for-agent, ready-for-human, wontfix). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context: root `GLOSSARY.md` + `docs/adr/`. See `docs/agents/domain.md`.
