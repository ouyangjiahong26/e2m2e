import { readFileSync } from "node:fs";

const pyproject = readFileSync(new URL("../../pyproject.toml", import.meta.url), "utf8");
const matched = /^version\s*=\s*"([^"]+)"/m.exec(pyproject);

if (!matched) {
  throw new Error("pyproject.toml 里找不到 [project] version");
}

export const version = matched[1];
