# Domain Docs

How the engineering skills should consume this repo's domain documentation when exploring the codebase.

Read [the ALF glossary](../GLOSSARY.md) and the decisions that cover the area you are changing.

- [ADRs 0001–0011](../adr/) remain in their original files.
- [ADRs from 0012 onward](../ai/DESIGN.md#part-3-architecture-decisions) are numbered sections in the design guide.

Follow [the workflow](../ai/WORKFLOW.md) when recording a new decision. Accepted decisions in both locations
are immutable. Keep implementation plans and progress on the issue.

## Use the glossary's vocabulary

When your output names a domain concept (in an issue title, a refactor proposal, a hypothesis, a test name), use the term as defined in `GLOSSARY.md`. Don't drift to synonyms the glossary explicitly avoids.

If the concept you need isn't in the glossary yet, that's a signal: either you're inventing language the project doesn't use (reconsider) or there's a real gap (note it for `/domain-modeling`).

## Flag ADR conflicts

If your output contradicts an existing ADR, surface it explicitly rather than silently overriding:

> _Contradicts ADR-0007 (event-sourced orders), but worth reopening because…_
