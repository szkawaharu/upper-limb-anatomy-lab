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
import { TRAP12_PACKAGE } from "../engine/experimental/trap-outbound12.mjs";
import { TRAP15_PACKAGE } from "../engine/experimental/trap-outbound15.mjs";
import { TRAP_LAB_PACKAGE } from "../engine/experimental/trap-lab-package.mjs";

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
const trapMode12 = !!process.env.LAB_TRAP_REFERENCE12_DATA;
const trapMode15 = !!process.env.LAB_TRAP_REFERENCE15_DATA;
if ([trapMode12,trapMode15,!!process.env.LAB_TRAP_REFERENCE_DATA].filter(Boolean).length>1) throw Error('Choose one trapezius experiment');
if (!trapMode12) rmSync(resolve(output,'engine/experimental/trap-outbound12.mjs'),{force:true});
if (!trapMode15) rmSync(resolve(output,'engine/experimental/trap-outbound15.mjs'),{force:true});
const trapOutbound=trapMode12||trapMode15, trapFrames=trapMode15?52:43;
const trapDirectory = process.env.LAB_TRAP_REFERENCE15_DATA || process.env.LAB_TRAP_REFERENCE12_DATA || process.env.LAB_TRAP_REFERENCE_DATA;
if (trapDirectory) {
  // Opt-in artifact only. Normal builds have no link, bundled data, or renderer changes.
  const src = resolve(trapDirectory);
  const sha = bytes => createHash("sha256").update(bytes).digest("hex");
  const manifestRaw = readFileSync(resolve(src, "manifest.json"));
  const pins=trapMode15?TRAP15_PACKAGE:trapMode12?TRAP12_PACKAGE:TRAP_LAB_PACKAGE;
  if (sha(manifestRaw) !== pins.manifest) throw Error("Unverified trapezius manifest");
  const manifest = JSON.parse(manifestRaw);
  const positions = readFileSync(resolve(src, "positions.f32le"));
  const triangles = readFileSync(resolve(src, "triangles.u32le"));
  const validSchema=trapOutbound
    ? manifest.schema==="v077/outbound-validation-geometry/1"&&manifest.previewOnly===true&&
      manifest.angles.length===trapFrames&&positions.length===trapFrames*23187*12
    : manifest.schema==="upper-limb-lab/trap-preview/1"&&manifest.experimental===true&&positions.length===14746932;
  if (!validSchema || manifest.productAccepted !== false || triangles.length !== 556824 ||
      sha(positions) !== pins.positions || sha(triangles) !== pins.triangles ||
      sha(positions) !== (trapOutbound?manifest.positionsSha256:manifest.files.positions.sha256) ||
      sha(triangles) !== (trapOutbound?manifest.trianglesSha256:manifest.files.triangles.sha256))
    throw Error("Unverified trapezius preview package");
  const unique = (needle, replacement) => {
    if (html.split(needle).length !== 2) throw Error("Missing or ambiguous integration point: "+needle);
    html = html.replace(needle, () => replacement);
  };
  const control = '<label class="switch"><input id="v59TrapUpper" type="checkbox" checked>僧帽筋 上部</label>';
  const existingControl='<details class="control-fold"><summary>右の僧帽筋上部：検証済み形状</summary><div class="fold-body"><p>右の肩を0〜9°まで挙げると、他の筋や骨と同じ人体模型の上で動きます。挙上面・軸回旋・首の回旋は0°。条件外では通常の形状を表示します。</p><label class="switch"><input id="normalTrapEnable" type="checkbox" autocomplete="off">検証済みの形状を使う（試験）</label><p id="normalTrapStatus" role="status">未使用</p></div></details>';
  const lab12Control='<details class="control-fold"><summary>右の僧帽筋上部：0〜12°表示試験</summary><div class="fold-body"><p>同じ人体模型で右肩の挙上を0〜12°まで試します。挙上面・軸回旋・首の回旋は0°。範囲外では試験中の右僧帽筋だけを一時停止します。通常表示に戻すにはチェックを外してください。</p><label class="switch"><input id="normalTrapEnable" data-range="12" type="checkbox" autocomplete="off">試験表示を使う</label><div id="trap12CheckAngles" role="group" aria-label="試験する挙上角度" style="display:flex;flex-wrap:wrap;gap:6px;margin:8px 0"><button type="button" data-trap12-angle="0" aria-pressed="false" disabled style="min-width:44px;min-height:44px">0°</button><button type="button" data-trap12-angle="8" aria-pressed="false" disabled style="min-width:44px;min-height:44px">8°</button><button type="button" data-trap12-angle="9" aria-pressed="false" disabled style="min-width:44px;min-height:44px">9°</button><button type="button" data-trap12-angle="10" aria-pressed="false" disabled style="min-width:44px;min-height:44px">10°</button><button type="button" data-trap12-angle="11" aria-pressed="false" disabled style="min-width:44px;min-height:44px">11°</button><button type="button" data-trap12-angle="12" aria-pressed="false" disabled style="min-width:44px;min-height:44px">12°</button></div><output id="trap12ActualAngle" aria-live="off">挙上角度：未使用</output><p id="normalTrapStatus" role="status">未使用</p></div></details>';
  const lab15Control=lab12Control.replaceAll('0〜12°','0〜15°').replace('data-range="12"','data-range="15"')
    .replace('同じ人体模型で右肩の挙上を0〜15°まで試します。','同じ人体模型で右肩の挙上を0〜15°まで試します。スライダーは方向を変えても同じ形状の経路をたどります。')
    .replace('</div><output id="trap12ActualAngle"', [13,14,15].map(angle=>'<button type="button" data-trap12-angle="'+angle+'" aria-pressed="false" disabled style="min-width:44px;min-height:44px">'+angle+'°</button>').join('')+'</div><output id="trap12ActualAngle"');
  unique(control,control+(trapMode15?lab15Control:trapMode12?lab12Control:existingControl));
  const draw = "  if(v73Enabled()){if(!v73DrawMuscle(spec,m))";
  unique(draw, "  if(v77TrapDraw(spec))continue;\n" + draw);
  const bounds = "  if(v73Enabled()&&m.common){const f=v73MuscleState(spec,m),p=[];";
  unique(bounds, "  const trapBox=v77TrapBounds(spec,side);if(trapBox){pts.push(...v62BoxCorners(trapBox[0],trapBox[1]));continue;}\n  if(v77TrapSuppress(spec,side))continue;\n" + bounds);
  unique("function drawScene(){\n v76NormalRendered=false;", "function drawScene(){\n v77TrapRendered=false;v76NormalRendered=false;");
  unique(" if(SOFTWARE)drawSoftware();\n if(v76NormalReference", " if(SOFTWARE)drawSoftware();\n v77TrapFinishFrame();\n if(v76NormalReference");
  const boot = "v76InitDiagnostics();initMuscleHighlight();";
  const hook = readFileSync("scripts/experimental/trap-lab-hook.js","utf8");
  if (hook.toLowerCase().includes("</"+"script")) throw Error("Unsafe trap hook markup");
  unique(boot, hook+"\n"+boot);
  writeFileSync(indexPath, html);
  const viewer = resolve(output, "research/trap-preview");
  mkdirSync(resolve(viewer, "data"), { recursive: true });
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
