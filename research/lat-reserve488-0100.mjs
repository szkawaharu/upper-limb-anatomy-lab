import fs from 'node:fs';import path from 'node:path';import assert from 'node:assert/strict';import {pathToFileURL} from 'node:url';
let src=fs.readFileSync('research/test-lev-radial-actual-1600-v077.mjs','utf8');
const hookRead="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";assert.equal(src.split(hookRead).length,2);src=src.replace(hookRead,"fs.readFileSync('research/lat88-probe-hook-0100.js','utf8')");
const a=src.indexOf('const exact90=shared.rows.map'),b=src.indexOf('const expected90Modes=');assert(a>=0&&b>a);
src=src.slice(0,a)+`const exact90=[];const lats=JSON.parse(fs.readFileSync('/tmp/latvisualreserve4880100/receipt.json'));for(const group of Object.values(lats))for(const lat of group){for(const k of ['v','f']){const b=fs.readFileSync('/tmp/latvisualreserve4880100/'+lat[k]);assert.equal(H(b),lat[k+'SHA']);payload.set(lat[k],b)}exact90.push(lat)}payload.set('deltoid-compare.json',Buffer.from(JSON.stringify(lats)));\n`+src.slice(b);
const start=src.indexOf(" for(const view of ['oblique315','lateral'])"),end=src.indexOf(' report.complete=report.frames.length===6',start);assert(start>=0&&end>start);
src=src.slice(0,start)+`
 report.scope='Actual ordinary WebKit stock 17-muscle body at calibrated 88 degrees, compare source stock latissimus vs native 88 degree candidates; other muscles are stock, not corrected 88-degree data. Research-only, no clinical, continuous or physical-device claim.';
 for(const view of ['oblique315','right-lateral','right-oblique']){
  let ref=null;
  for(const label of ['stock','prior-lat','all-lat','return']){
   const mode=label==='all-lat'?'all-lev':label==='prior-lat'?'old-lat':'stock';
   const a=await page.evaluate(({view,mode})=>__qa2330.compareDelt(view,mode,false),{view,mode});savePNG(view+'-'+label+'-ordinary',a.capture);
   if(!ref)ref=a;assert.deepEqual(a.camera,ref.camera);assert.deepEqual(a.fullPose,ref.fullPose);assert.deepEqual(a.bones,ref.bones);assert.equal(a.fullPose.elev,88);assert.equal(a.visible.length,17);assert(a.exactBoneMatch);assert.equal(a.capture.err,0);assert.deepEqual([...new Set(a.deltoidDraw.map(x=>x.kind))],['all-lat','prior-lat'].includes(label)?['lat']:[]);
   if(label==='return')assert.equal(a.capture.sha,ref.capture.sha);
   let b=null;if(label!=='return'){b=await page.evaluate(({view,mode})=>__qa2330.compareDelt(view,mode,true),{view,mode});savePNG(view+'-'+label+'-highlight',b.capture);assert.deepEqual(b.camera,ref.camera);assert.deepEqual(b.bones,ref.bones);assert.deepEqual(b.fullPose,ref.fullPose);assert.equal(b.capture.err,0)}
   report.frames.push({view,label,a,b});save();console.log('LAT88_PROBE0100',JSON.stringify({view,label,sha:a.capture.sha}));
  }
 }
`+src.slice(end).replace('report.frames.length===6','report.frames.length===12');
src=src.replace('assert.equal(report.deltoidUploads.length,4)','assert.equal(report.deltoidUploads.length,2)').replace('test-results/v077-lev-radial-actual-1600','test-results/v077-lat-reserve488-0100');
const target='research/.generated-lat-reserve488-0100.mjs';fs.writeFileSync(target,src);try{await import(pathToFileURL(path.resolve(target)).href)}finally{fs.unlinkSync(target)}
