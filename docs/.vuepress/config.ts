import { defineUserConfig } from "vuepress";
import { viteBundler } from "@vuepress/bundler-vite";

import theme from "./theme.js";

// 站点暂不对外发布，本地 make docs 生成的站点挂在根路径，base 保持 /。
const BASE = "/";

export default defineUserConfig({
  base: BASE,
  lang: "zh-CN",
  title: "e2m2e",
  description: "地月空间轨道设计与分析工具集",
  head: [
    ["link", { rel: "icon", href: BASE + "favicon.ico" }],
  ],
  bundler: viteBundler(),
  theme,
  // ADR、维护者文档、发版说明源文件、内部评估与 MBSE 产物不入站。
  pagePatterns: [
    "**/*.md",
    "!.vuepress/**",
    "!node_modules/**",
    "!adr/**",
    "!agents/**",
    "!plans/**",
    "!releases/**",
    "!reference/mbse/**",
    "!catalog-data-service.md",
  ],
  markdown: {
    headers: { level: [2, 3] },
    code: { lineNumbers: 10 },
  },
});
