# Lessons Learned — PeTar Agent Workflow

> Status: living archive of incident records (what went wrong, why, how to avoid), split by category. This file is the index; the entries live in `lessons/<category>.md`.

## How to use

- **Before working in an area**: list the titles of the matching category file(s) below (`grep -n '^### ' assets/lessons/<file>.md`) and read only the entries that apply.
- **Before adding an entry**: grep the titles of that category file and extend an existing entry instead of appending a sequel; append to the category file in chronological order. Capture rules: [SDAR/AGENTS.md](../../../../../SDAR/AGENTS.md) → "Lessons-Learned Capture".
- **Entry format**: `### <date>: <one-line rule, at most ~50 characters>`, then **Mistake** / **Root cause** / **Prevention rule**; an entry merged from several chapters adds **Ruled out** (overturned hypotheses) and **Sources**.

## Categories

| Category | File | Scope | Entries |
|---|---|---|---|
| Build & Configure | [`lessons/build-configure.md`](lessons/build-configure.md) | configure, Makefile, compile flags, toolchains, freshness of installed binaries | 17 |
| Binary Selection | [`lessons/binary-selection.md`](lessons/binary-selection.md) | choosing the solver family with `petar.select` | 1 |
| Simulation Execution | [`lessons/simulation-execution.md`](lessons/simulation-execution.md) | IC generation and conversion, CLI usage, launch/MPI/site environment, runtime behaviour of external potentials | 20 |
| Restart / Resume | [`lessons/restart-resume.md`](lessons/restart-resume.md) | restart parameters, snapshot lists, replay from dumps | 8 |
| Post-Processing & Python Tools | [`lessons/post-processing-python-tools.md`](lessons/post-processing-python-tools.md) | `petar.*` analysis tools, readers, output schema and sidecar files | 17 |
| Stellar-Evolution Interfaces | [`lessons/stellar-evolution-interfaces.md`](lessons/stellar-evolution-interfaces.md) | BSE/SSE/mobse/bseEmp/SEVN, stellar-evolution interrupts, kicks, DSM and TDE channels | 15 |
| Hard-System Accounting & NaN | [`lessons/hard-system-accounting-nan.md`](lessons/hard-system-accounting-nan.md) | AR groups, changeover, energy/momentum bookkeeping, tidal tensor, NaN poisoning, group and dump output | 16 |
| Validation & Debugging Method | [`lessons/validation-debugging-method.md`](lessons/validation-debugging-method.md) | scenarios and thresholds, A/B design, baselines, `hard.debug` usage, attribution discipline | 35 |
| Documentation | [`lessons/documentation.md`](lessons/documentation.md) | SKILL, doc and help wording | 4 |
| Repository Workflow | [`lessons/repository-workflow.md`](lessons/repository-workflow.md) | VERSION, release.note, PR merge, editor and git hygiene | 7 |
| Agent Workflow & Delegation | [`lessons/agent-workflow-delegation.md`](lessons/agent-workflow-delegation.md) | subagent delegation, model pins | 7 |
| Configuration Hygiene | [`lessons/configuration-hygiene.md`](lessons/configuration-hygiene.md) | rule placement, de-duplication, maintenance of the customization files | 12 |

## History

- 2027-01-02: restructured from a single 1648-line file (181 entries): categories corrected, titles shortened to rule form, saga chapters merged into 10 entries (originals in git history before commit 6bd0ac7).
