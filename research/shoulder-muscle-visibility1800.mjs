/** Research-only, ordinary WebKit output at same known right shoulder pose and camera.
 * Hide one real bone at a time to attribute the visible rim. This does not
 * impose muscle coverage or claim anatomical abnormality; no production change.
 */
import fs from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
let src=fs.readFileSync('research/test-lev-radial-actual-1600-v077.mjs','utf8');
const hookRead="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";assert.equal(src.split(hookRead).length,2);src=src.replace(hookRead,hookRead+".replace(\"qa2330DeltMode==='all-lev'||\",\"qa2330DeltMode==='all-lev'||qa2330DeltMode==='only-'+k||\")");


const a=src.indexOf('const trapManifest='),b=src.indexOf('const expected90Modes=');
assert(a>=0&&b>a&&src.slice(a,b).includes('exact90.push(lev)'));
src=src.slice(0,a)+`const joint=JSON.parse(fs.readFileSync('/tmp/jointvisual1700/receipt.json'));assert.equal(joint.length,2);for(const r of joint){for(const k of ['v','f']){const b=fs.readFileSync('/tmp/jointvisual1700/'+r[k]);assert.equal(H(b),r[k+'SHA']);payload.set(r[k],b)}exact90.push(r)}payload.set('deltoid-compare.json',Buffer.from(JSON.stringify({repaired:exact90})));\n`+src.slice(b);
const hook=`window.__qaExposure1800={async hidden(id){
 if(!['scapula','clavicle','humerus','none'].includes(id)||!realReady||settings.scapulaDisplay!=='opaque')throw Error('unexpected bone state');
 const original={...boneShown},cam=__qa2330.camera(),pose=v56ReadPose();if(!Object.values(original).every(Boolean))throw Error('expected all bones visible');
 if(id!=='none')boneShown[id]=false;
 try{qa2330DeltDraw=[];const c=await __qa2330.capture(false);c.hidden=id;c.boneShown={...boneShown};c.beforeCamera=cam;c.beforePose=pose;c.deltoidDraw=qa2330DeltDraw.slice();c.exactBoneMatch=JSON.stringify(c.bones)===JSON.stringify(qa0030BoneExpected);return c}
 finally{Object.assign(boneShown,original)}
}};`;
const oldHookString="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";
const beforeIndex="if(ix.length!==b.length||ix.some((x,i)=>x!==b[i]))throw Error('deltoid index mismatch');";
const afterIndex="const expectedIndex=g.indexType===gl.UNSIGNED_INT?new Uint32Array(b):new Uint16Array(b);const actualIndexSHA=await sha1730(new Uint8Array(ix.buffer)),expectedIndexSHA=await sha1730(new Uint8Array(expectedIndex.buffer));let bad=-1;for(let i=0;i<ix.length;i++){if(ix[i]!==b[i]){bad=i;break}}if(ix.length!==b.length||actualIndexSHA!==expectedIndexSHA||bad!==-1)throw Error('deltoid index byte/element mismatch '+JSON.stringify({kind:r.kind,vertices:r.vertices,actualLength:ix.length,expectedLength:b.length,indexType:g.indexType,actualIndexSHA,expectedIndexSHA,bad,actual:ix[bad],expected:b[bad]}));";
src=src.replace(oldHookString,oldHookString+'.replace('+JSON.stringify(beforeIndex)+','+JSON.stringify(afterIndex)+')');
const h=src.indexOf('const html2=inject('),e=src.indexOf('\nconst rb=',h);assert(h>=0&&e>h);
src=src.slice(0,h)+src.slice(h,e).replace('const html2=','const html2ExposureBase=')+'\nconst html2=inject(html2ExposureBase,'+JSON.stringify(hook)+');\n'+src.slice(e);
const start=src.indexOf(" for(const view of ['oblique315','lateral'])"),end=src.indexOf(' report.complete=report.frames.length===6',start);
assert(start>=0&&end>start);
src=src.slice(0,start)+`
 report.scope='Actual ordinary WebKit, same pose, camera, exact masks by hiding an individual bone. Not clinical or publication acceptance.';
 for(const view of ['oblique315'])for(const mode of ['stock','only-mid','only-post','only-trap','only-lev','all-lev']){
  const ref=await page.evaluate(({view,mode})=>__qa2330.compareDelt(view,mode,false),{view,mode});
  savePNG(view+'-'+mode+'-all',ref.capture);
  assert.equal(ref.capture.err,0);assert(ref.exactBoneMatch);assert.equal(ref.visible.length,17);const kinds=mode==='stock'?[]:mode==='all-lev'?['lev','mid','post','trap']:[mode.slice(5)];assert.deepEqual([...new Set(ref.deltoidDraw.map(x=>x.kind))].sort(),kinds);
  const row={view,mode,reference:ref,removed:[]};
  for(const id of ['clavicle','none']){
   const a=await page.evaluate(id=>__qaExposure1800.hidden(id),id);
   savePNG(view+'-'+mode+'-'+id,a.capture);
   assert.deepEqual(a.camera,ref.camera);assert.deepEqual(a.fullPose,ref.fullPose);assert.deepEqual(a.bones,ref.bones);assert.equal(a.visible.length,17);assert(a.exactBoneMatch);assert.equal(a.capture.err,0);
   if(id==='none')assert.equal(a.capture.sha,ref.capture.sha,'return image differs');
   else assert.equal(a.boneShown[id],false);
   row.removed.push(a);console.log('EXPOSURE1800',JSON.stringify({view,mode,id,sha:a.capture.sha}));
  }
  report.frames.push(row);save();
 }
`+src.slice(end).replace('report.frames.length===6','report.frames.length===6');
src=src.replace('test-results/v077-lev-radial-actual-1600','test-results/v077-shoulder-muscle-visibility1800');
const target='research/.generated-muscle-visibility1800.mjs';fs.writeFileSync(target,src);
try{await import(pathToFileURL(path.resolve(target)).href)}finally{fs.unlinkSync(target)}
