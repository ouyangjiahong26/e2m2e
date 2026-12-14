#!/usr/bin/env bash
# 等待 PR 当前 head 上的 bot 评审与派发出来的 CI 检查。
#
# 评审按 commit_id 匹配而不是按时间：GitHub API 返回 UTC，本地 date 用本地时区，
# 按时间比较会漏掉刚提交的评审。checks 模式跟随 review-gate 在批准后派发的
# ci.yml 运行，运行结束后读 report-checks 写下的提交状态。
#
# 用法：pr-status.sh <PR 编号> [review|checks|all] [间隔秒数] [超时秒数]
set -u

pr=${1:-}
mode=${2:-all}
interval=${3:-20}
timeout_s=${4:-1800}
bot=${BOT_LOGIN:-cislunarspace-bot}
repo=${GH_REPO:-$(gh repo view --json nameWithOwner --jq .nameWithOwner)}
bot_review="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/ci/bot-review.sh"
required=(fmt clippy ruff gates tests-meta typecheck docs-check rust-test-windows)

if [[ ! "$pr" =~ ^[0-9]+$ ]]; then
  echo "用法：$0 <PR 编号> [review|checks|all] [间隔秒数] [超时秒数]" >&2
  exit 2
fi
case "$mode" in
  review|checks|all) ;;
  *) echo "模式只能是 review、checks 或 all" >&2; exit 2 ;;
esac

deadline=$(( $(date +%s) + timeout_s ))

head_sha() {
  gh pr view "$pr" --json headRefOid --jq .headRefOid
}

# 哪条评审算数由 ci/bot-review.sh 判定，与 CI 门禁读的是同一个脚本。
review_field() {
  bash "$bot_review" --repo "$repo" --bot "$bot" --pr "$pr" --head "$head" "$@"
}

wait_review() {
  local head state new_head
  head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
  while :; do
    new_head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
    if [ "$new_head" != "$head" ]; then
      head=$new_head
      echo "head 变为 $head，等待对新 head 的评审" >&2
    fi
    state=$(review_field) || { echo "读取评审失败" >&2; exit 1; }
    case "$state" in
      APPROVED)
        if [ "$(head_sha)" != "$head" ]; then
          echo "评审之后 head 变了，等待新 head" >&2
          continue
        fi
        echo "head=$head review=APPROVED"
        return 0 ;;
      CHANGES_REQUESTED)
        echo "head=$head review=CHANGES_REQUESTED"
        review_field --body
        return 1 ;;
      COMMENTED)
        echo "head=$head review=COMMENTED"
        review_field --body
        return 1 ;;
    esac
    if [ "$(date +%s)" -ge "$deadline" ]; then
      echo "等待评审超时：head=$head 最后状态=${state:-无}" >&2
      exit 124
    fi
    sleep "$interval"
  done
}

ci_run_for_head() {
  gh run list --workflow=ci.yml --limit 50 \
    --json databaseId,event,headSha,createdAt \
    --jq "map(select(.event == \"workflow_dispatch\" and .headSha == \"$1\")) | sort_by(.createdAt) | last | .databaseId // empty"
}

wait_checks() {
  local head run status conclusion info payload missing failed ctx st new_head completed
  head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
  while :; do
    run=""
    while [ -z "$run" ]; do
      new_head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
      if [ "$new_head" != "$head" ]; then
        head=$new_head
        echo "head 变为 $head，等待它的 ci.yml 运行" >&2
      fi
      run=$(ci_run_for_head "$head") || { echo "列出 ci.yml 运行失败" >&2; exit 1; }
      [ -n "$run" ] && break
      if [ "$(date +%s)" -ge "$deadline" ]; then
        echo "等待派发的 ci.yml 运行超时：head=$head" >&2
        exit 124
      fi
      sleep "$interval"
    done
    echo "head=$head run=$run" >&2
    completed=""
    while :; do
      new_head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
      if [ "$new_head" != "$head" ]; then
        echo "head 变为 $new_head，重新开始" >&2
        head=$new_head
        break
      fi
      info=$(gh run view "$run" --json status,conclusion --jq '[.status, .conclusion] | @tsv') \
        || { echo "读取 CI 运行失败" >&2; exit 1; }
      status=${info%%$'\t'*}
      conclusion=${info#*$'\t'}
      if [ "$status" = "completed" ]; then
        completed=1
        break
      fi
      if [ "$(date +%s)" -ge "$deadline" ]; then
        echo "等待 CI 运行超时：run=$run status=$status" >&2
        exit 124
      fi
      sleep "$interval"
    done
    [ -n "$completed" ] || continue
    if [ "$conclusion" != "success" ]; then
      echo "CI 运行未通过：run=$run conclusion=$conclusion" >&2
      return 1
    fi
    while :; do
      new_head=$(head_sha) || { echo "读取 PR head 失败" >&2; exit 1; }
      if [ "$new_head" != "$head" ]; then
        echo "head 变为 $new_head，重新开始" >&2
        head=$new_head
        continue 2
      fi
      payload=$(gh api "repos/$repo/commits/$head/status" \
        --jq '[.statuses[] | {key: .context, value: .state}] | from_entries') \
        || { echo "读取提交状态失败" >&2; exit 1; }
      missing=""
      failed=""
      for ctx in "${required[@]}"; do
        st=$(jq -r --arg c "$ctx" '.[$c] // ""' <<<"$payload")
        case "$st" in
          success) ;;
          ""|pending) missing+=" $ctx" ;;
          *) failed+=" $ctx=$st" ;;
        esac
      done
      if [ -z "$missing" ] && [ -z "$failed" ]; then
        echo "head=$head checks=success"
        return 0
      fi
      if [ -n "$failed" ]; then
        echo "提交状态未通过：$failed" >&2
        return 1
      fi
      if [ "$(date +%s)" -ge "$deadline" ]; then
        echo "等待提交状态超时：run=$run 缺$missing" >&2
        exit 124
      fi
      sleep "$interval"
    done
  done
}

case "$mode" in
  review) wait_review ;;
  checks) wait_checks ;;
  all) wait_review && wait_checks ;;
esac
