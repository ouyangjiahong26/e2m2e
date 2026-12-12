#!/usr/bin/env bash
# 清理 target 里工作区各包的编译输出，只保留第三方依赖。
#
# cargo 依据文件修改时间判断编译单元是否过期。缓存恢复后的编译输出修改时间来自
# 上次构建，检出源文件的修改时间来自当前写入时刻，两者先后不确定，内容已变
# 的工作区包可能被误判为无需重编，导致下游链接旧 rlib 并报缺字段或缺方法。
# 合并全部工作区包参数后清理 debug 与 release 两种配置的编译输出，第三方依赖仍从
# 缓存复用。CI 的 clippy、rust-test-linux 与 build-wheel-linux 在恢复缓存后、
# 编译之前调用本脚本。
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"

pkg_args=()
while IFS= read -r package; do
    if [ -n "$package" ]; then
        pkg_args+=(-p "$package")
    fi
done < <(cargo tree --workspace --depth 0 --prefix none | awk 'NF { print $1 }')

if [ "${#pkg_args[@]}" -eq 0 ]; then
    echo "错误：cargo tree 未列出任何工作区包，清理终止" >&2
    exit 1
fi

cargo clean "${pkg_args[@]}"
cargo clean --release "${pkg_args[@]}"
