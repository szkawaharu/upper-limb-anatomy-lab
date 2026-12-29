/** Research-only, ordinary WebKit output at same known right shoulder pose and camera.
 * Hide one real bone at a time to attribute the visible rim. This does not
 * impose muscle coverage or claim anatomical abnormality; no production change.
 */
import fs from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
let src=fs.readFileSync('research/test-lev-radial-actual-1600-v077.mjs','utf8');
const hookRead="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";assert.equal(src.split(hookRead).length,2);
const patchHook=hookRead+".replace(\"spec.id==='v58Levator'?'lev':null\",\"spec.id==='v58Levator'?'lev':spec.id==='v58Serratus'?'serr':spec.id==='v59Lat'?'lat':null\").replace(\"qa2330DeltMode==='all-lev'||\",\"qa2330DeltMode==='all-lev'&&k!=='serr'&&k!=='lat'||qa2330DeltMode==='all-serr'&&k!=='lat'||qa2330DeltMode==='all-lat'||\").replace(\"if(view==='front'){\",\"if(view==='right-lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}if(view==='right-oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}if(view==='front'){\").replace(\"qa2330Colors.v58Levator=[1,.35,.05];\",\"qa2330Colors.v58Levator=[1,.35,.05];qa2330Colors.v58Serratus=[.05,.8,1];\")";src=src.replace(hookRead,patchHook);


const a=src.indexOf('const trapManifest='),b=src.indexOf('const expected90Modes=');
assert(a>=0&&b>a&&src.slice(a,b).includes('exact90.push(lev)'));
src=src.slice(0,a)+`const joint=JSON.parse(fs.readFileSync('/tmp/jointvisual1700/receipt.json'));assert.equal(joint.length,2);for(const r of joint){for(const k of ['v','f']){const b=fs.readFileSync('/tmp/jointvisual1700/'+r[k]);assert.equal(H(b),r[k+'SHA']);payload.set(r[k],b)}exact90.push(r)}const serr=JSON.parse(fs.readFileSync('/tmp/serrvisual1900/receipt.json'));for(const k of ['v','f']){const b=fs.readFileSync('/tmp/serrvisual1900/'+serr[k]);assert.equal(H(b),serr[k+'SHA']);payload.set(serr[k],b)}exact90.push(serr);const lat=JSON.parse(fs.readFileSync('/tmp/latvisualserratusround32200/receipt.json'));for(const k of ['v','f']){const b=fs.readFileSync('/tmp/latvisualserratusround32200/'+lat[k]);assert.equal(H(b),lat[k+'SHA']);payload.set(lat[k],b)}exact90.push(lat);payload.set('deltoid-compare.json',Buffer.from(JSON.stringify({repaired:exact90})));\n`+src.slice(b);
const oldHookString="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";
const beforeIndex="if(ix.length!==b.length||ix.some((x,i)=>x!==b[i]))throw Error('deltoid index mismatch');";
const afterIndex="const expectedIndex=g.indexType===gl.UNSIGNED_INT?new Uint32Array(b):new Uint16Array(b);const actualIndexSHA=await sha1730(new Uint8Array(ix.buffer)),expectedIndexSHA=await sha1730(new Uint8Array(expectedIndex.buffer));let bad=-1;for(let i=0;i<ix.length;i++){if(ix[i]!==b[i]){bad=i;break}}if(ix.length!==b.length||actualIndexSHA!==expectedIndexSHA||bad!==-1)throw Error('deltoid index byte/element mismatch '+JSON.stringify({kind:r.kind,vertices:r.vertices,actualLength:ix.length,expectedLength:b.length,indexType:g.indexType,actualIndexSHA,expectedIndexSHA,bad,actual:ix[bad],expected:b[bad]}));";
src=src.replace(oldHookString,oldHookString+'.replace('+JSON.stringify(beforeIndex)+','+JSON.stringify(afterIndex)+')');
const start=src.indexOf(" for(const view of ['oblique315','lateral'])"),end=src.indexOf(' report.complete=report.frames.length===6',start);
assert(start>=0&&end>start);
src=src.slice(0,start)+`
 report.scope='Actual ordinary WebKit, same-body exact 90 degree round3 reciprocal volume-equality, source-facing and bone-guarded coupled serratus clearance candidate 6; compare contact-repaired serratus with stock latissimus. Not accepted for product. Research only, not physical device or release.';
 for(const view of ['oblique315','right-lateral','right-oblique']){
  let ref=null;
  for(const label of ['all-serr','all-lat','return']){
   const mode=label==='return'?'all-serr':label;
   const a=await page.evaluate(({view,mode})=>__qa2330.compareDelt(view,mode,false),{view,mode});savePNG(view+'-'+label+'-ordinary',a.capture);
   if(!ref)ref=a;assert.deepEqual(a.camera,ref.camera);assert.deepEqual(a.fullPose,ref.fullPose);assert.deepEqual(a.bones,ref.bones);assert.equal(a.visible.length,17);assert(a.exactBoneMatch);assert.equal(a.capture.err,0);
   const kinds=mode==='all-lat'?['lat','lev','mid','post','serr','trap']:['lev','mid','post','serr','trap'];assert.deepEqual([...new Set(a.deltoidDraw.map(x=>x.kind))].sort(),kinds);
   if(label==='return')assert.equal(a.capture.sha,ref.capture.sha);
   let b=null;if(label!=='return'){b=await page.evaluate(({view,mode})=>__qa2330.compareDelt(view,mode,true),{view,mode});savePNG(view+'-'+label+'-highlight',b.capture);assert.deepEqual(b.camera,ref.camera);assert.deepEqual(b.bones,ref.bones);assert.deepEqual(b.fullPose,ref.fullPose);assert.equal(b.capture.err,0)}
   report.frames.push({view,label,a,b});save();console.log('LAT2200_SERRATUS_ROUND3_VISUAL',JSON.stringify({view,label,sha:a.capture.sha}));
  }
 }
`+src.slice(end).replace('report.frames.length===6','report.frames.length===9');
src=src.replace('assert.equal(report.deltoidUploads.length,4)','assert.equal(report.deltoidUploads.length,6)');
src=src.replace('test-results/v077-lev-radial-actual-1600','test-results/v077-lat-serratus-round390-visual2200');
const target='research/.generated-lat-serratus-round3-visual2200.mjs';fs.writeFileSync(target,src);
try{await import(pathToFileURL(path.resolve(target)).href)}finally{fs.unlinkSync(target)}

