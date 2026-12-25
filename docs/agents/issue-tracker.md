# Issue tracker: GitHub

Issues and task requirements of this repository live on GitHub, in the repository `ouyangjiahong26/e2m2e`, and every operation uses the `gh` CLI, which requires `gh auth login` first. Code, issues, pull requests, CI, and releases are all on GitHub. Binary assets stay in the public asset project `cislunarspace/e2m2e-assets`, and the `cspice-rs` git dependency stays in its public project, both kept read-only.

Issues, pull request titles and descriptions, review comments, release notes, and commit messages are written in English by default, see the default language section of `CONTRIBUTING.md`.

## Conventions

- Create an issue with `gh issue create -R ouyangjiahong26/e2m2e --title "..." --body-file <file>`. Write a multi-line body into a temporary file first to avoid shell quoting problems. When the body uses a template under `.github/ISSUE_TEMPLATE/`, the `labels` field of the template applies the `type/*` label at creation. Without a template, add the label explicitly with `--label "type/<type>"`.
- AI contribution marker: issues and pull requests submitted by AI start their title with `[AI Generated][<type>]`. Type tags, the addition of `[BREAKING]`, and the classification conventions are described in the unified table of the Label taxonomy section in `CONTRIBUTING.md`, and this file does not repeat them. Commit titles do not carry the marker and comments do not carry a signature.
- Read an issue with `gh issue view <number> -R ouyangjiahong26/e2m2e --comments`.
- List issues with `gh issue list -R ouyangjiahong26/e2m2e --state open --limit 200 --json number,title,labels`.
- Comment on an issue with `gh issue comment <number> -R ouyangjiahong26/e2m2e --body-file <file>`.
- Add and remove labels with `gh issue edit <number> -R ouyangjiahong26/e2m2e --add-label "ready-for-agent"`, and remove them with `--remove-label`. GitHub has no mutually exclusive scoped labels, so status labels are carried by the Projects below instead of by label exclusivity.
- Close and reopen: first write the conclusion comment with `gh issue comment`, then run `gh issue close <number> -R ouyangjiahong26/e2m2e --reason completed` or `--reason "not planned"`. Reopen with `gh issue reopen <number>`.

Derive the repository from `git remote -v`. `gh` recognizes it automatically inside a clone, and scripted use should still write `-R ouyangjiahong26/e2m2e` explicitly.

GitHub issues and pull requests share one numbering sequence. `#42` may be either an issue or a pull request, `gh issue view 42` cannot find a pull request, and `gh pr view 42` cannot find an issue. Numbers migrated from the previous platform are not consecutive, so when you cite an old number use the issue number in the changelog paragraph.

## Pull requests as a triage channel

Pull requests as a request channel: yes. External pull requests use the same labels and states as issues, with the equivalent `gh pr` commands:

- Read a pull request with `gh pr view <number> -R ouyangjiahong26/e2m2e --comments`, and read the diff with `gh pr diff <number>`.
- List external pull requests waiting for triage with `gh pr list -R ouyangjiahong26/e2m2e --state open --json number,author,title`, then filter by author and repository membership by hand.
- Comment, label, and close with `gh pr comment`, `gh pr edit --add-label`, and `gh pr close`.

## Pull request review bot conventions

Pull requests are reviewed by the review bot whose user name is `cislunarspace-bot`. It submits one GitHub review whose state is `APPROVED` or `CHANGES_REQUESTED`, and it posts one conclusion comment whose first non-empty line is `## 结论`. The first non-empty line after that heading is the summary line. On approval it reads `可以合并。`, and when it blocks it reads `改掉 N 条<items>后可合并。`, where the items are counted separately for blocking items and required changes, for example `改掉 1 条阻塞、1 条应改后可合并。`. With only one category it reads `改掉 2 条阻塞后可合并。` or `改掉 1 条应改后可合并。`. Individual comments are written in threads with the prefixes `阻塞项`, `应改项`, or `建议`. Correctness, security, and interface convention defects use `阻塞项`, convention, missing test, and regression findings use `应改项`, both categories block the merge, and `建议` does not block. Thread replies do not take part in the conclusion.

The verdict follows the review, not the comment time, because a comment carries no head binding while a review carries `commit_id`. The rules:

- Only reviews under the bot user name count, and their `commit_id` equals the current head of the pull request.
- A reply in a review thread is a `COMMENTED` review with an empty body and no conclusion, so it is skipped.
- Every other review counts regardless of its body. Take the last one in submission order, and only the state `APPROVED` counts as approval. A later `CHANGES_REQUESTED` or `DISMISSED` overrides an earlier approval.

The verdict script is `ci/bot-review.sh`, called by the CI gate and by `docs/agents/pr-status.sh`:

```bash
bash ci/bot-review.sh --pr <PR number> --head <head SHA> [--body] [--repo owner/repository] [--bot user name]
bash ci/bot-review.sh --self-test
```

`--body` prints the body of the last review that counts. It prints nothing when no review counts.
`--self-test` runs positive and negative cases against a stub `gh` and does not access GitHub.

## Starting CI after approval

`.github/workflows/review-gate.yml` listens to `pull_request_review` and accepts only an `APPROVED` review from `cislunarspace-bot` for the current head. It checks out the approved commit, uses `ci/bot-review.sh` to confirm that the last review that counts is still `APPROVED` and that the head has not moved, and then dispatches the checks with `gh workflow run ci.yml` on the pull request head branch. A push does not start CI.

The `workflow_dispatch` of `ci.yml` receives `pr_number` and `head_sha`. Every required job calls `.github/actions/require-bot-approval` after checkout and verifies that the dispatched head equals the current head and that the last review that counts from the bot for `head_sha` is `APPROVED`. The job fails when they differ or when the approval is missing.

Job checks of a dispatched run do not enter the check list of the pull request and do not satisfy the required checks of the ruleset. After the run ends, `report-checks` writes commit statuses with the same names for `fmt`, `clippy`, `ruff`, `gates`, `tests-meta`, `typecheck`, and `docs-check`, and the ruleset requires those seven contexts for merging. The Rust tests on Windows run on tags only and do not take part in the pull request gate. The list lives in `.github/rulesets/main.json` and in the `report-checks` job of `ci.yml`, and `tests/_meta` checks that both agree.

## Merge convention

Merge method: squash. `/merge-pr` and `/issue-pipeline` take the call argument first, read this line when there is none, and fall back to squash when neither exists.

`master` is protected by the ruleset `.github/rulesets/main.json`: no deletion, no force push, linear history, a pull request with one approval, code owner approval, all conversations resolved, squash merging only, and the seven required checks above. The repository administrator configures the ruleset on the Settings Rules page according to that file and synchronizes the online ruleset after changing the file.

The squash commit title uses the single-line conventional commits format. English titles attach the related number in half-width parentheses at the end, for example `docs(agents): document language defaults (#1012)`, and Chinese titles keep full-width parentheses. The title does not use an em dash. A body under the title follows the body writing conventions in `CONTRIBUTING.md`. The default squash commit message of GitHub takes the pull request title, which starts with the `[type]` intent tag and, for AI submissions, with `[AI Generated]` in front of it, so neither matches the title format of this section. Rewrite the squash commit message explicitly at merge time instead of reusing the pull request title.

## When a skill says "publish to the issue tracker"

Create a GitHub issue.

## When a skill says "fetch the relevant ticket"

Run `gh issue view <number> -R ouyangjiahong26/e2m2e --comments`.

## Work status

Work status is carried by the GitHub Project bound to this repository. The board field `Status` takes seven values that correspond automatically to the open or closed state of an issue:

| Status | Meaning |
| --- | --- |
| `Inbox` | new, waiting for triage. A reopened issue returns here |
| `Backlog` | confirmed, not scheduled |
| `Ready` | scheduled, work can start |
| `In progress` | being implemented |
| `In review` | waiting for pull request review |
| `Done` | finished, the issue is closed |
| `No action` | not handled, the issue is closed |

`Done` and `No action` are terminal states that correspond to the `completed` and `not planned` close reasons. Priority uses the `Priority` field from `P0` to `P3` and may stay unset. Use the issue due date when a time anchor is needed.

The triage labels `ready-for-agent`, `ready-for-human`, `needs-triage`, and `needs-info` stay in use. They record who a piece of work goes to and where it is blocked, orthogonal to `Status`. `Ready` in `Status` means work can start, `ready-for-agent` means an agent starts it, and the two coexist without conflict.

When no Project is configured, the open or closed state of the issue and the triage labels are authoritative, and triage does not stop for the lack of a board.

## Release notes

The body of a GitHub Release cannot be the automatically generated notes. The agent has to rewrite the release notes, following the body writing conventions in `CONTRIBUTING.md`. The tag workflow creates or updates the Release from `docs/releases/<tag>.md` and reads it back to verify that the body is identical to the source file, in `ci/release/publish.py`, so the source file in the repository is authoritative:

1. The audience is the caller who upgrades to this version. They care about three things: what new capabilities exist, whether the upgrade breaks their code, and where to look when something breaks. The opening paragraph states the theme of the version and points to the sections. Headings are English and taken from the release note heading column of the unified table in the Label taxonomy section of `CONTRIBUTING.md`, with `BREAKING` first, then `FEAT`, `FIX`, `CLEANUP`, `DOC`, and `TEST`, keeping only the ones that are used. Breaking changes go only into `BREAKING` and are not repeated in other sections.
2. The body is bilingual with two blocks in one file. After the version heading comes the English block, starting with the bold line `**English**`, then a blank line, `---`, another blank line, and the Chinese block starting with the bold line `**中文**`. The kind headings are written once inside each language block, and the language names are bold lines rather than headings. The two blocks cover the same facts and entries one to one, with identical numbers, symbol names, and references.
3. The release notes are a condensed version of the matching changelog section, not a verbatim copy. The facts follow the changelog, without inventing anything and without changing numbers.
4. Entries end with their numbers: issue numbers are copied from the existing references at the end of the changelog entry, and pull request numbers are taken by content. The form is one parenthesis at the end of the entry listing issue and pull request numbers in ascending order, for example `(#725, #762)`. An entry whose correspondence cannot be confirmed omits the pull request number rather than guessing.
5. The section ends with a blank line, `---`, a blank line, and `**Full Changelog**: https://github.com/ouyangjiahong26/e2m2e/compare/<previous version>...<this version>`.

Draft by copying `docs/releases/TEMPLATE.md` to `vX.Y.Z.md`, and never upload the template file as the body.

Never use a pull request list, a commit list, or automatically generated notes as the final release notes.

The Release attaches the wheels, and the same set of files is published on public PyPI. Binary assets, the CSPICE package, SPICE kernels, the calcephpy prebuilt wheel, and the catalog baseline zip, stay in the generic package repository of the public asset project `cislunarspace/e2m2e-assets`: `kernels/v2`, `cspice/v1`, `calcephpy/v1`, and `data-baseline/<version>`. Anonymous download goes through the API path `https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/<package>/<version>/<file>`.

## Wayfinding operations

Used by `/wayfinder`. The map is an issue with child issues as tickets.

- Map: an issue with the `wayfinder:map` label whose body carries the three sections Notes, Decisions-so-far, and Fog. Create it with `gh issue create -R ouyangjiahong26/e2m2e --label wayfinder:map`.
- Child ticket: an issue linked to the task list in the map body, with `Part of #<map number>` at the top of its body. The label is `wayfinder:<type>`, one of `research`, `prototype`, `grilling`, or `task`. After claiming, assign it to the driving developer.
- Blocking: GitHub issue dependencies. Add an edge with `gh api graphql -f query='mutation { addBlockedBy(input: {issueId: "<child issue node id>", blockingIssueId: "<blocking issue node id>"}) { issue { id } } }'`. Get the node id from `gh issue view <number> --json id --jq .id`. Read the edges through the `blockedBy` field of the GraphQL API rather than `gh issue view <number> --json issues`. When dependencies are unavailable, write a `Blocked by: #<number>` line in the map body and treat the text as authoritative.
- Frontier query: list the open child tickets in the task list of the map body, drop the ones with an open blocker or an assignee, and take the first one in the order of the map.
- Claim: `gh issue edit <number> -R ouyangjiahong26/e2m2e --add-assignee @me`, which is the first write operation of the session.
- Resolve: `gh issue comment <number> -R ouyangjiahong26/e2m2e --body-file <file>`, then `gh issue close <number>`, then append a context pointer to Decisions-so-far in the map body with a summary of the conclusion and a link.

## Preview environment

`qa-loop` and `issue-pipeline` take the address for product verification from here. This repository has no per-pull-request preview deployment, and the URL template, read command, health check, and build identifier are all unconfigured.

Without a preview environment, `qa-loop` cannot complete verification, and `issue-pipeline` stops at stop point 6 for a change that needs product verification, leaving it to a human.
