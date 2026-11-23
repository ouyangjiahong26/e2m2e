import { hopeTheme } from "vuepress-theme-hope";

import navbar from "./navbar.js";
import sidebar from "./sidebar.js";
import { version } from "./version.js";

export default hopeTheme({
  hostname: "https://e2m2e.cislunarspace.cn",
  author: {
    name: "e2m2e authors",
    email: "ouyangjiahong22@nudt.edu.cn",
  },
  logo: "/logo.png",
  logoDark: "/logo-dark.png",
  repo: "https://gitlab.cislunarspace.cn/cislunarspace/e2m2e",
  docsDir: "docs",
  docsBranch: "master",
  editLink: false,
  navbar,
  sidebar,
  sidebarSorter: ["readme", "order", "filename", "title"],
  toc: {
    levels: "deep",
    selector: ".theme-hope-content > h2, .theme-hope-content > h3",
  },
  pageInfo: ["Word", "ReadingTime"],
  displayFooter: true,
  footer: `e2m2e ${version} 地月空间算法工具集`,
  print: true,
  markdown: {
    headers: { level: [2, 3] },
  },
  plugins: {
    mdEnhance: {
      align: true,
      attrs: true,
      codetabs: true,
      figure: true,
      imgLazyload: true,
      imgSize: true,
      include: true,
      mark: true,
      sub: true,
      sup: true,
      tabs: true,
      tasklist: true,
      katex: true,
    },
    components: {
      components: ["Badge", "VPCard", "VPBanner"],
    },
    searchPro: {
      indexContent: false,
      queryHistoryCount: 5,
      resultHistoryCount: 5,
    },
  },
});
