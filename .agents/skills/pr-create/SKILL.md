---
name: pr-create
description: Creates and drives a pull request (branch, draft PR with checklist, commits, ready for review, stacked PRs). Use when committed work or filing a PR is explicitly requested.
---

Only when committed work or a PR was explicitly requested: never open branches, commit, or open PRs on your own initiative. If only a commit was requested, commit on the current branch and stop: no push, no PR. Before filing, check whether a PR for the branch already exists (`gh pr list --head <branch>`). Write in the repository's language (default **English**, unless `AGENTS.md` / `CLAUDE.md` specifies another language).

## Title and description

- **Title**: Conventional Commits (`<type>(<scope>): <subject>`), outcome-focused. On squash merge the title usually becomes the commit on the default branch: it is the one message that matters.
- **Description**: brief problem and solution, current state only (never "it used to be..., then we changed..."). Do not open with an inventory of touched files.
- **Issue linking**: if the work comes from an issue, add an isolated `Closes #<number>` line when targeting the default branch.
- **Verification**: a brief section stating how you proved the change (command output, repro, screenshots). `Tests kept: none` is fine.
- **Secrets check**: title, description, quotes, and attachments contain no secrets or private details.
- **Attribution**: end with the footer your harness requires, if any.

## Commits

Branch commits disappear in the squash merge, so keep them cheap:

- `git status --short` first: if something you did not touch is already staged, report it instead of committing it.
- `git add <file>...` by name: never `git add -A` or `git add .`, never `.env` or other files with secrets, even if git does not ignore them.
- One logical step per commit, a one-line `<type>: <subject>` message. No body, and do not reread diffs you wrote yourself.

## Flow

1. **Draft**: branch from `origin/<default-branch>` (or the requested base), implement the first checklist item, commit, push, and open a **draft** PR with the checklist (first item checked).
2. **Work**: one checklist item per commit, updating the checklist. If scope grows slightly, include it and update the description; if it becomes a separate refactor, ask first.
3. **Ready**: run `code-check`, remove future-tense notes, and mark the PR ready (`gh pr ready`), and check that CI started on the ready head (some workflows skip drafts and ignore `ready_for_review`).
4. **CI**: follow it with `pr-watch` and fix failures.
5. **Final review**: once CI is green, run `pr-review` on the final diff and fix its findings. After pushing fixes, wait for CI to pass again on the new head; do not start a second review.
6. **Merge**: the user squash-merges. Merge yourself only under `full-send`.

Under `full-send` / `full-stop`, when the change is already finished: skip the draft and open the PR ready.

**Local checks**: run only the checks covering the changed files (tests of the touched modules, lint and typecheck on changed files); CI runs the full suite. Run the full suite locally only when the repo has no CI.

## Stacked PRs

When a PR depends on another unmerged one, base it on the parent PR's branch instead of the default branch.

- If `gh stack` is installed (`gh extension list`), use it to create and update the stack.
- Otherwise leave the PRs stacked as they are: the user creates the stack and merges it on GitHub. Do not rebase or retarget them yourself.
