---
name: pr-create
description: Creates and manages a pull request (branch, commits, problem-first description, verification proof, and pre-ready review). Use when committed work or filing a PR is explicitly requested.
---

This skill applies only when committed work or filing a PR was explicitly requested — do not open branches, make commits, or open PRs on your own initiative.

Before filing, check whether a PR for this branch already exists (`gh pr list --head <branch>`). Use the repository's language (default **English**, unless `AGENTS.md` / `CLAUDE.md` specifies another language) and its Conventional Commits scope rules.

## Title and description

- **Title**: Conventional Commits (`<type>(<scope>): <subject>`), concise, outcome-focused rather than an implementation detail.
- **Description**: lead with a brief explanation of the problem and the solution (current state, never "it used to be..., then we changed..."). Do not open with an inventory of touched files.
- **Issue linking**: if the work comes from an issue, include an isolated closing line (e.g. `Closes #<number>`) when targeting the default branch; otherwise note that the issue will not auto-close on merge.
- **Verification**: include a brief Verification section stating how you proved the change (command output, repro, scenario run, or screenshots; `Tests kept: none` is fine when no permanent test cleared the repo's bar).
- **Secrets check**: before submitting, verify title, description, quotes, and attachments contain no secrets or private details.
- **Attribution**: end with `Created with <model> in <harness>.` using the human-readable model name (or harness alone if no model is exposed).

## Two modes

### 1. Multi-step interactive feature/fix (default when implementing step by step)
1. **Branch**: create a descriptive branch from `origin/main` (or the requested base branch).
2. **Checklist and first commit**: define the checklist, implement the first item, commit it with `git-commit`, and push.
3. **Draft PR**: open a **draft** PR immediately with the checklist (first item checked).
4. **Iterate**: implement remaining checklist items one by one, committing each with `git-commit` and updating the checklist. If scope expands slightly, include it and update the description; if it becomes a separate refactor, ask first.
5. **Pre-ready review**: run `code-minimal` on your diff, then delegate an independent read-only review to the `reviewer` subagent (passing only the base branch and repo folder) — never review in-process. Fix small findings in the PR; ask for large ones.
6. **Ready**: remove future-tense notes and mark the PR ready for review.

### 2. Direct / autonomous PR (when changes are already ready or called from `full-send` / `full-stop`)
1. Rebase onto the latest default branch if needed and verify the diff with `code-minimal`.
2. Open a **ready** (non-draft) PR directly so CI and review bots run immediately. If `gh pr create` hits a GraphQL rate limit, fall back to REST (`gh api repos/<owner>/<repo>/pulls -f title=... -f head=... -f base=... -F body=@<file>`).
3. If the user asked to monitor the PR, continue with `pr-watch`. Use `pr-comment` for any follow-up PR comment.
