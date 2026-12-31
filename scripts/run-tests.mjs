import { readdirSync, mkdirSync, writeFileSync } from "node:fs";
import { spawnSync } from "node:child_process";
const result = [];
// Reference-trapezius boundary is an opt-in full browser integration
// requiring LAB_TRAP_REFERENCE_DATA and a separate server/build. The
// dedicated v077-trap-same-model workflow still runs it unchanged.
const candidateBrowserTests = new Set(["reference-v077-trap-switch.mjs"]);
for (const file of candidateBrowserTests)
  console.log("DEFER " + file + " (separate opt-in reference-build browser gate; not a unit test or a pass)");
mkdirSync("test-results", { recursive: true });
for (const file of readdirSync("tests")
  .filter(
    (x) =>
      x.endsWith(".mjs") && !candidateBrowserTests.has(x) && !x.startsWith("browser-") && x !== "v064-atlas.mjs" && !["levator-stored-playback.mjs","levator-stored-webgl.mjs","levator-pose-gate.mjs"].includes(x),
  )
  .sort()) {
  const t = performance.now(),
    r = spawnSync(process.execPath, ["tests/" + file], {
      encoding: "utf8",
      timeout: 120000,
    }),
    output = (r.stdout || "") + (r.stderr || "");
  writeFileSync("test-results/" + file + ".log", output);
  result.push({
    test: file,
    code: r.status,
    error: r.error?.message,
    ms: Math.round(performance.now() - t),
  });
  console.log((r.status === 0 ? "PASS " : "FAIL ") + file);
  if (r.status !== 0) console.log(output.slice(-1800));
}
writeFileSync("test-results/results.json", JSON.stringify(result, null, 2));
process.exitCode = result.every((x) => x.code === 0) ? 0 : 1;
