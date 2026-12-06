// Curated static artifact: never publish the Git checkout, dependencies or logs.
import {
  cpSync,
  existsSync,
  mkdirSync,
  readFileSync,
  readdirSync,
  rmSync,
  writeFileSync,
} from "node:fs";
import { createHash } from "node:crypto";
import { execFileSync } from "node:child_process";
import { resolve } from "node:path";

const output = resolve("_site");
const pkg = JSON.parse(readFileSync("package.json", "utf8"));
const commit = process.env.GITHUB_SHA || execFileSync("git", ["rev-parse", "HEAD"], { encoding: "utf8" }).trim();
if (!/^[0-9a-f]{40}$/.test(commit)) throw Error("Invalid deployment commit");

rmSync(output, { recursive: true, force: true });
mkdirSync(output, { recursive: true });
const publicFiles = readdirSync(".").filter((name) => /\.(html|js|zip)$/.test(name));
for (const name of [...publicFiles, "anatomy", "engine", "docs", "README.md", "HANDOFF_V073.md", "HANDOFF_V076.md", "WORKING_STATE_V076.md"]) {
  if (!existsSync(name)) throw Error("Missing public source: " + name);
  cpSync(name, resolve(output, name), { recursive: true });
}
writeFileSync(resolve(output, ".nojekyll"), "");
writeFileSync(resolve(output, "build-info.json"), JSON.stringify({
  version: pkg.version,
  commit,
  builtAt: new Date().toISOString(),
  validationStatus: "in-progress-with-known-issues",
  handoff: "HANDOFF_V076.md",
  knownIssues: "docs/KNOWN_ISSUES_V076.md",
}, null, 2) + "\n");

const indexPath = resolve(output, "index.html");
let html = readFileSync(indexPath, "utf8");
const trapDirectory = process.env.LAB_TRAP_REFERENCE_DATA;
if (trapDirectory) {
  // Opt-in artifact only. Normal builds have no link, bundled data, or renderer changes.
  const src = resolve(trapDirectory);
  const sha = bytes => createHash("sha256").update(bytes).digest("hex");
  const manifestRaw = readFileSync(resolve(src, "manifest.json"));
  const manifest = JSON.parse(manifestRaw);
  const positions = readFileSync(resolve(src, "positions.f32le"));
  const triangles = readFileSync(resolve(src, "triangles.u32le"));
  if (manifest.schema !== "upper-limb-lab/trap-preview/1" ||
      manifest.experimental !== true || manifest.productAccepted !== false ||
      positions.length !== 14746932 || triangles.length !== 556824 ||
      sha(positions) !== "0ed2316db1a6d7d211af6676d214650417187ece09ed0df086b65d8ce1d2675c" ||
      sha(positions) !== manifest.files.positions.sha256 ||
      sha(triangles) !== manifest.files.triangles.sha256)
    throw Error("Unverified trapezius preview package");
  const anchor = '<p><a href="./levator-reference.html" style="color:#79b5b8">肩甲挙筋と骨格の参照表示（研究版）</a></p>';
  if (html.split(anchor).length !== 2) throw Error("Reference entry point is missing or ambiguous");
  html = html.replace(anchor, anchor + '<p><a id="trapStudyReference" href="./research/trap-preview/" style="color:#79b5b8">僧帽筋上部（右）の参照表示（0°→9°→0°・研究版）</a></p>');
  writeFileSync(indexPath, html);
  const viewer = resolve(output, "research/trap-preview");
  mkdirSync(resolve(viewer, "data"), { recursive: true });
  let page = readFileSync("research/trap-preview/index.html", "utf8");
  if (!page.includes("<main>") || !page.includes("</main>")) throw Error("Missing preview structure");
  page = page.replace("<main>", '<main><a id="returnToLab" href="../../">上肢3D解剖ラボに戻る</a>');
  page = page.replace("</main>", '<p class="muted">原型：<a href="https://lifesciencedb.jp/bp3d/">BodyParts3D</a> © The Database Center for Life Science（<a href="https://creativecommons.org/licenses/by-sa/2.1/jp/">CC BY-SA 2.1 JP</a>、抽出・変形）</p></main>');
  writeFileSync(resolve(viewer, "index.html"), page);
  writeFileSync(resolve(viewer, "data/manifest.json"), manifestRaw);
  writeFileSync(resolve(viewer, "data/positions.f32le"), positions);
  writeFileSync(resolve(viewer, "data/triangles.u32le"), triangles);
}
if (!html.includes(`name="app-version" content="${pkg.version}"`)) throw Error("App/package version mismatch");
for (const match of html.matchAll(/<script\b[^>]*src="(\.[^"]+)"/g)) {
  const relative = match[1].split("?")[0];
  if (!existsSync(resolve(output, relative))) throw Error("Missing browser module: " + relative);
}
for (const excluded of [".git", ".github", "node_modules", "test-results"]) {
  if (existsSync(resolve(output, excluded))) throw Error("Private build input staged: " + excluded);
}
console.log(JSON.stringify({ version: pkg.version, commit, artifact: "_site", localScripts: [...html.matchAll(/<script\b[^>]*src="/g)].length }));
