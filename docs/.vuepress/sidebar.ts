import { sidebar } from "vuepress-theme-hope";

export default sidebar({
  "/guide/": [
    {
      text: "开始",
      collapsible: true,
      children: ["index.md", "install.md", "quickstart.md", "concepts.md"],
    },
    {
      text: "按任务查",
      collapsible: true,
      children: [
        "orbit-design.md",
        "propagation.md",
        "station-keeping.md",
        "transfer.md",
        "catalog.md",
        "catalog-service.md",
        "spatiography.md",
        "coordinates.md",
      ],
    },
    {
      text: "集成与排错",
      collapsible: true,
      children: ["interfaces.md", "research.md", "troubleshooting.md"],
    },
  ],
  "/reference/": "structure",
  "/glossary.html": [],
  "/404.html": [],
});
