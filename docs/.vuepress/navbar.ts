import { navbar } from "vuepress-theme-hope";

export default navbar([
  {
    text: "指南",
    link: "/guide/install.html",
    activeMatch: "^/guide/",
  },
  {
    text: "参考",
    link: "/reference/",
    activeMatch: "^/reference/",
  },
  {
    text: "术语表",
    link: "/glossary.html",
  },
  {
    text: "源码仓库",
    link: "https://gitlab.cislunarspace.cn/cislunarspace/e2m2e",
  },
]);
