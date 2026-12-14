import { defineUserConfig } from "vuepress";
import { viteBundler } from "@vuepress/bundler-vite";

import theme from "./theme.js";

// GitHub Pages 的项目站点地址是 https://ouyangjiahong26.github.io/e2m2e/，站点因此
// 挂在 /e2m2e/ 下。改用自定义域名时把它改回 /。
const BASE = "/e2m2e/";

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
