// 由矢量母版光栅化 README 品牌资产。
// 用法：node tools/assets/build-assets.mjs
//
// 母版里的标志写成 xlink:href="logo.png" 或 "logo-dark.png" 便于阅读，resvg 不解析
// 相对图片路径，渲染前由本脚本把引用替换成同目录同名文件的 base64 data URI。
import { readFile, writeFile, mkdir } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Resvg } from '@resvg/resvg-js';

const here = path.dirname(fileURLToPath(import.meta.url));
const repo = path.resolve(here, '..', '..');

/** 用 resvg 渲染矢量母版到指定位图路径，内联其中引用的标志副本。 */
async function renderTo(svgRel, outRel, width) {
  const dir = path.join(repo, path.dirname(svgRel));
  const logos = ['logo.png', 'logo-dark.png'];
  let svg = await readFile(path.resolve(repo, svgRel), 'utf8');
  for (const name of logos) {
    if (!svg.includes(`href="${name}"`)) continue;
    const data = (await readFile(path.join(dir, name))).toString('base64');
    svg = svg.replace(`href="${name}"`, `href="data:image/png;base64,${data}"`);
  }
  const png = new Resvg(svg, {
    fitTo: { mode: 'width', value: width },
    background: 'rgba(0,0,0,0)',
    font: { loadSystemFonts: true },
  })
    .render()
    .asPng();
  const out = path.resolve(repo, outRel);
  await mkdir(path.dirname(out), { recursive: true });
  await writeFile(out, png);
  console.log(`${outRel} ← ${svgRel}（宽 ${width}）`);
}

await renderTo('tools/assets/banner.svg', 'assets/banner.png', 1536);
await renderTo('tools/assets/banner-dark.svg', 'assets/banner-dark.png', 1536);

/** 读 PNG 的 IHDR 宽高，避免在调用处固定画幅比例。 */
async function pngSize(file) {
  const buf = await readFile(file);
  return { width: buf.readUInt32BE(16), height: buf.readUInt32BE(20) };
}

/** 把标志副本按宽度缩到 README 里实际显示的尺寸，输出相关站点一节用的位图。 */
async function renderLogo(logoRel, outRel, width) {
  const file = path.resolve(repo, logoRel);
  const size = await pngSize(file);
  const height = Math.round((width * size.height) / size.width);
  const data = (await readFile(file)).toString('base64');
  const svg =
    `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ` +
    `width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">` +
    `<image width="${width}" height="${height}" xlink:href="data:image/png;base64,${data}"/></svg>`;
  const png = new Resvg(svg, { background: 'rgba(0,0,0,0)' }).render().asPng();
  const out = path.resolve(repo, outRel);
  await mkdir(path.dirname(out), { recursive: true });
  await writeFile(out, png);
  console.log(`${outRel} ← ${logoRel}（${width}×${height}）`);
}

await renderLogo('docs/.vuepress/public/logo.png', 'assets/cislunarspace.png', 240);
await renderLogo('docs/.vuepress/public/logo-dark.png', 'assets/cislunarspace-dark.png', 240);
