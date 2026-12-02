import { defineUserConfig } from "vuepress";
import { viteBundler } from "@vuepress/bundler-vite";

import theme from "./theme.js";

export default defineUserConfig({
  lang: "zh-CN",
  title: "e2m2e",
  description: "地月空间轨道设计与分析工具集",
  head: [
    ["link", { rel: "icon", href: "/favicon.ico" }],
  ],
  bundler: viteBundler(),
  theme,
  // ADR、维护者文档、内部评估与 MBSE 产物不入站。
  pagePatterns: [
    "**/*.md",
    "!.vuepress/**",
    "!node_modules/**",
    "!adr/**",
    "!agents/**",
    "!plans/**",
    "!reference/mbse/**",
    "!catalog-data-service.md",
  ],
  markdown: {
    headers: { level: [2, 3] },
    code: { lineNumbers: 10 },
  },
});
