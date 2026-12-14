# 品牌资产生成工具

本目录由矢量母版生成 README 用的品牌位图，生成的位图可以复现：改母版后重跑命令即可，不需要手工修图。

## 目录内容

| 文件 | 用途 |
|---|---|
| `banner.svg` | README 横幅母版（亮色，1536×400，透明底），右侧三行文字右对齐到 x=1432 |
| `banner-dark.svg` | README 横幅母版（暗色），几何与 `banner.svg` 相同，只换文字颜色与标志副本 |
| `logo.png` | 标志副本，取自本仓库 `docs/.vuepress/public/logo.png`，作为亮色横幅的标志来源 |
| `logo-dark.png` | 浅描边标志副本，取自本仓库 `docs/.vuepress/public/logo-dark.png`，作为暗色横幅的标志来源 |
| `build-assets.mjs` | 由两个母版分别光栅化 `assets/banner.png` 与 `assets/banner-dark.png` |
| `package.json` | 光栅化依赖 `@resvg/resvg-js` |

README 用 `<picture>` 按 `prefers-color-scheme` 在两张位图之间切换。`assets/cislunarspace.png` 与 `assets/cislunarspace-dark.png` 是相关站点一节用的标志，本目录脚本把 `docs/.vuepress/public/` 下的同名标志副本缩到显示尺寸 240 像素后写出，同样按主题切换。

## 常用命令

```bash
npm ci --prefix tools/assets              # 安装生成依赖
npm --prefix tools/assets run banner      # 重生成两张横幅位图与两张站点标志
```

母版里标志写成相对引用 `logo.png` 与 `logo-dark.png` 便于阅读，resvg 不解析相对图片路径，`build-assets.mjs` 在渲染前把这些引用替换成 base64 data URI。文字走系统字体，需要本机装有 Noto Sans CJK。

## 改文案或配色

改 `banner.svg` 与 `banner-dark.svg` 里的 `text` 与填充色，然后重跑 `npm --prefix tools/assets run banner`。两个母版的几何保持一致，只让颜色不同，改动排版时两边同步改。右侧三行统一用 `text-anchor="end"` 对齐到 x=1432，左侧标志的左边距 104 与之对称，改动其中一侧时保持这个对称关系。
