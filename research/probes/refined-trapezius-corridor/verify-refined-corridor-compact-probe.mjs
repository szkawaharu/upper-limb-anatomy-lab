import fs from 'node:fs/promises';
import assert from 'node:assert/strict';
import {webcrypto} from 'node:crypto';
import {createRefinedCorridorProvider} from './refined-shoulder-corridor-compact-provider.mjs';
const dir=process.argv[2],pin=process.argv[3];
const t0=performance.now();
let loaded=0,reads=0;
const provider=await createRefinedCorridorProvider({baseUrl:'http://example.test/',manifestSha256:pin,cryptoImpl:webcrypto,
 load:async(url,max)=>{
  const name=url.pathname.slice(1);
  const b=await fs.readFile(dir+'/'+name);
  assert(b.length<=max);loaded+=b.length;reads++;return b;
 }});
const mate={p:[0,0,0],rest:[0,0,0],q:[0,0,0,1]};
const req={side:'right',fieldSignature:'fnv1a32-6fa804f7',scale:.00555,backend:'validated-field',sync:true,regularRenderer:true,axial:0,neck:0,
 actualClavicle:mate,calibratedClavicle:mate,actualScapula:mate,calibratedScapula:mate};
const checks=JSON.parse(await fs.readFile(dir+'/checks.json','utf8'));
const cold=checks[0],pose=(r)=>({...req,elevation:r[2],plane:r[3]});
const first=await provider.loadPose(pose(cold)), coldMs=performance.now()-t0;
const coldBytes=loaded;assert(first && first.positions.length===69561 && first.faces.length===139206);
const idx=[0,1,2,100,1812,51184,69560];let worst=0;
for(const r of checks){
 const x=await provider.loadPose(pose(r));assert(x&&x.diagnosticOnly);assert.deepEqual(x.tile,r.slice(0,2));
 for(let k=0;k<idx.length;k++)worst=Math.max(worst,Math.abs(x.positions[idx[k]]-r[4][k]));
}
assert(worst<3e-15);
const q=pose(checks.at(-1)); const before=reads,loop=performance.now();
for(let i=0;i<30;i++)assert(provider.peekPose(q));
assert.equal(reads,before);
const warmSynchronousMeanMs=(performance.now()-loop)/30;
assert.equal(await provider.loadPose({...q,side:'left'}),null);
console.log(JSON.stringify({scope:'Local Node library test, not browser rendering or device performance; simulated rig input',candidateManifestSha256:pin,tileInteriorsCompared:checks.length,coordinateChecks:checks.length*idx.length,maximumAbsoluteWorldCoordinateDeviation:worst,coldMs,coldBytes,warmSynchronousMeanMs,reads,loaded,releaseEligible:false},null,2));
