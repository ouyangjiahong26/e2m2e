#!/usr/bin/env bash
# 文档站内部部署（issue #887）：把构建产物同步到主机的版本目录并原子切换 current 软链。
# 在 CI 的 deploy-docs 作业里执行，本机手工执行需提供同样的环境变量。
# 需要 E2M2E_DOCS_HOST、E2M2E_DOCS_USER、E2M2E_DOCS_SSH_KEY（file）、
# E2M2E_DOCS_KNOWN_HOSTS（file）。同步或切换失败时 current 不动，线上保持上一版。
set -euo pipefail

: "${E2M2E_DOCS_HOST:?缺 CI 变量 E2M2E_DOCS_HOST}"
: "${E2M2E_DOCS_USER:=e2m2e-deploy}"
: "${E2M2E_DOCS_SSH_KEY:?缺 file 类型 CI 变量 E2M2E_DOCS_SSH_KEY}"
: "${E2M2E_DOCS_KNOWN_HOSTS:?缺 file 类型 CI 变量 E2M2E_DOCS_KNOWN_HOSTS}"
: "${CI_COMMIT_SHA:?需要 CI_COMMIT_SHA，请在带产物目录 public/ 的仓库根执行}"

# CI 容器里以 root 运行，自装 rsync 与 ssh；本机手工运行时跳过
if [ "$(id -u)" -eq 0 ]; then
  if [ -n "${APT_MIRROR:-}" ] && [ -f /etc/apt/sources.list.d/debian.sources ]; then
    sed -i "s|deb.debian.org|$APT_MIRROR|g" /etc/apt/sources.list.d/debian.sources
  fi
  apt-get update -qq && apt-get install -y -qq rsync openssh-client > /dev/null
fi

root="/srv/www/e2m2e-docs"
release="releases/${CI_COMMIT_SHA}"
# 保留最近五个版本，回滚是把 current 软链指回旧版本
keep=5

key_dir=$(mktemp -d)
trap 'rm -rf "$key_dir"' EXIT
install -m 600 "$E2M2E_DOCS_SSH_KEY" "$key_dir/id_ed25519"
ssh_opts=(-i "$key_dir/id_ed25519"
  -o UserKnownHostsFile="$E2M2E_DOCS_KNOWN_HOSTS"
  -o StrictHostKeyChecking=yes -o IdentitiesOnly=yes
  -o ConnectTimeout=15)
remote="${E2M2E_DOCS_USER}@${E2M2E_DOCS_HOST}"
ssh_base=(ssh "${ssh_opts[@]}" "$remote")

rsync -a --delete -e "ssh ${ssh_opts[*]}" public/ "$remote:$root/$release/"
# 原子切换：临时软链改名替换。nginx 每个请求按软链解析，切换瞬间不会读到半套页面
"${ssh_base[@]}" "ln -sfn '$release' '$root/.current.tmp' && mv -Tf '$root/.current.tmp' '$root/current'"
# 版本目录按修改时间保留最近 keep 个，current 指向的那版永不删除。
# 软链目标可能被手工改成绝对路径或 ./releases/<sha>，先归一成目录名再比对；
# 解析不到当前版本时直接报错，宁可少删也不误删线上正在用的目录。
"${ssh_base[@]}" "cd '$root/releases' && link=\$(readlink -f ../current 2>/dev/null || true) && { [ -n \"\$link\" ] && [ -d \"\$link\" ]; } || { echo 'current 软链缺失或指向不存在的目录，跳过清理' >&2; exit 1; } && current=\$(basename \"\$link\") && ls -1t | grep -vxF -- \"\$current\" | tail -n +$((keep)) | xargs -r rm -rf --"
"${ssh_base[@]}" "readlink '$root/current'"
