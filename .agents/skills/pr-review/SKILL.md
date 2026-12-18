---
name: pr-review
description: One independent read-only review of a PR's final diff by a model from another provider. Use for the final review of a PR, or when the user asks for a review.
---

One reviewer, one round. The reviewer only reports; you, the agent that requested the review, fix. If the user asked only for a review, report the findings and fix or edit the PR only when they ask.

## 1. Pick the reviewer

Read [models.md](models.md) and choose:

1. a provider different from yours;
2. a model of your own tier, never tier 1 (if you are tier 1, use tier 2) and never tier 4;
3. the latest version of that family, at medium reasoning effort.

If no other provider is available, use your own provider one tier below (still never tier 4). If nothing fits, or the only candidates are missing from the table, report it: do not substitute another model.

## 2. Start it

- **T3 Code**: call `orchestrator_capabilities` once to resolve the model, then `delegate_task` with the chosen provider, model, and effort. Wait for its completion notice; do not poll.
- **Other harnesses**: the harness's subagent tool, with the chosen model.
- If you cannot start another model, ask the user before reviewing in-process.

Do not edit the reviewed files while the review runs. A timeout, error, or empty reply is not an approval.

Review committed work only. For a PR, `git fetch` and check that local `HEAD` equals the PR's `headRefOid` (`gh pr view <n> --json headRefOid,baseRefName`). Base: `git merge-base HEAD origin/<base-branch>`. Run the checks covering the changed files first and note their result in the brief. The reviewer has no history, so the brief carries everything:

```
Review only. Do not edit, commit, push, comment on the PR, or start subagents.
Repo: <abs path>  Base: <sha>  PR: <url or none>
Intent: <1-2 sentences>  Out of scope: <...>  Checks: <results>
Diff: git diff <base>...HEAD
Read every touched file in full, not only the diff, and the repo's AGENTS.md.
Find bugs, broken callers, mismatch with intent, AGENTS.md violations, debug
leftovers, docs out of line with the code. Skip style unless it hides a bug.
Flag code the intent does not need. Ask for a test only when you name the
realistic regression that existing checks miss.
blocker = intended case wrong. should = real bug callers will hit. nit = rest.
Reply in English:
VERDICT: APPROVE or CHANGES
<id> [blocker|should|nit] <file>:<line> <problem>. Fix: <suggestion>
```

## 3. Answer findings

Check every finding against the code yourself; a rare case, another path, or a bare "add a test" is a nit whatever its label.

- **Agree**: smallest fix, prefer deleting or narrowing code. Prove the fix (repro, throwaway test, or runtime check). Commit a permanent test only if it clears the repo's testing bar.
- **Disagree**: do not start a second round. Report it to the user with both sides in 2-3 lines.
- **Nit or out of scope**: decline in one line and list it as a follow-up.

Report the reviewer model, verdict, and fixed and declined findings. If a PR is open, add above its attribution line, if any (otherwise at the end): `Reviewed with pr-review: <model>. Verdict: <verdict>.`
