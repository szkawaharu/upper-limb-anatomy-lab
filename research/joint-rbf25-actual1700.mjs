import fs from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
const source='research/test-lev-radial-actual-1600-v077.mjs';
let s=fs.readFileSync(source,'utf8');
const a=s.indexOf('const trapManifest='),b=s.indexOf('const expected90Modes=');
assert(a>=0&&b>a&&s.slice(a,b).includes("exact90.push(lev)"));
const block=`const joint=JSON.parse(fs.readFileSync('/tmp/jointvisual1700/receipt.json'));assert.equal(joint.length,2);for(const r of joint){for(const k of ['v','f']){const b=fs.readFileSync('/tmp/jointvisual1700/'+r[k]);assert.equal(H(b),r[k+'SHA']);payload.set(r[k],b)}exact90.push(r)}payload.set('deltoid-compare.json',Buffer.from(JSON.stringify({repaired:exact90})));\n`;
s=s.slice(0,a)+block+s.slice(b);s=s.replace('test-results/v077-lev-radial-actual-1600','test-results/v077-joint-rbf25-actual-1700').replaceAll('LEV1600_ACTUAL_FRAME','JOINT1700_ACTUAL_FRAME');
const target='research/.generated-joint-actual-1700.mjs';fs.writeFileSync(target,s);try{await import(pathToFileURL(path.resolve(target)).href)}finally{fs.unlinkSync(target)}
