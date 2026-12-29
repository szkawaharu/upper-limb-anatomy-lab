import fs from 'node:fs';import path from 'node:path';import assert from 'node:assert/strict';import {pathToFileURL} from 'node:url';
let src=fs.readFileSync('research/test-lev-radial-actual-1600-v077.mjs','utf8');
const hookRead="fs.readFileSync('research/lev-radial-actual-hook-1600-v077.js','utf8')";assert.equal(src.split(hookRead).length,2);src=src.replace(hookRead,"fs.readFileSync('research/native-lat-actual-hook-0230.js','utf8')");
const a=src.indexOf('const exact90=shared.rows.map'),b=src.indexOf('const expected90Modes=');assert(a>=0&&b>a);
src=src.slice(0,a)+`const exact90=[];const fd='/tmp/native-lat-field0200';for(const f of fs.readdirSync(fd))payload.set('field-'+f,fs.readFileSync(fd+'/'+f));for(const f of ['native-lat-gpu-0230.mjs','native_lat_field_unrolled0200.mjs'])payload.set(f,fs.readFileSync('research/20261230-'+(f.includes('0230')?'0230':'0200')+'/'+f));\n`+src.slice(b);
const mime="u.pathname.endsWith('.json')?types['.json']:'application/octet-stream'";assert.equal(src.split(mime).length,2);src=src.replace(mime,"types[path.extname(u.pathname)]||'application/octet-stream'");
src=src.replace("import {webkit,devices} from 'playwright'","import {webkit,chromium,devices} from 'playwright'").replace('browser=await webkit.launch({headless:true})',"browser=await (process.env.QA_BROWSER==='chromium'?chromium:webkit).launch({headless:true})");
const start=src.indexOf(' report.deltoidUploads=await'),end=src.indexOf('}finally{save();if(browser)',start);assert(start>=0&&end>start);
src=src.slice(0,start)+`
 report.scope='Actual ordinary render pathway WebGL2 research harness; right neutral p90 native lat 87-90, all other 16 visible muscles stock. Forward/reverse field, readback, exact guard and matched static mesh. Not physical-device/whole-body/release qualification.';
 report.runtime=await page.evaluate(()=>__qa0230.load());assert.equal(report.runtime.rigs,97);report.frames=[];report.browser=process.env.QA_BROWSER||'webkit';save();
 const refs=JSON.parse(fs.readFileSync('research/20261230-0230/field-reference-hashes0200.json'));
 const seq=[87,87.5,88,88.5,89,89.5,90,89.5,89,88.5,88,87.5,87];
 const init=await page.evaluate(()=>__qa0230.init());report.init=init;const first={};let prevCalls=0;
 for(const angle of seq){
  const r=await page.evaluate(angle=>__qa0230.frame(angle),angle);const file='native-'+report.frames.length+'-'+angle;savePNG(file,r.capture);
  report.frames.push(r);save();assert.equal(r.fullPose.elev,angle);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);assert(r.runtimeReady);assert(r.draws.some(x=>x.mode==='native'&&x.angle===angle));assert(!r.draws.some(x=>x.mode==='guard-rejected'));assert.equal(r.gpu.position,refs.find(x=>x.angle===angle).sha);assert.equal(r.gpu.position,r.gpu.typedPosition);assert.equal(r.gpu.normal,r.gpu.typedNormal);assert.equal(r.gpu.index,r.gpu.typedIndex);assert.equal(r.calls.alloc,3);assert.equal(r.calls.data,3);assert.equal(r.calls.sub,prevCalls+2);prevCalls=r.calls.sub;
  if(first[angle]){assert.equal(r.capture.sha,first[angle].capture.sha);assert.deepEqual(r.camera,first[angle].camera);assert.deepEqual(r.bones,first[angle].bones)}else first[angle]=r;
  console.log('NATIVE_ACTUAL_0230',JSON.stringify({angle,sha:r.capture.sha,gpu:r.gpu.position,calls:r.calls,ms:r.draws.map(x=>x.ms)}));
 }
 report.compare=[];
 for(const angle of [87,88,89,90]){
  const r=await page.evaluate(angle=>__qa0230.frame(angle,'reference'),angle);savePNG('reference-'+angle,r.capture);report.compare.push(r);save();
  assert.equal(r.capture.err,0);assert.deepEqual(r.reference,{position:r.gpu.position,normal:r.gpu.normal,index:r.gpu.index});assert.equal(r.capture.sha,first[angle].capture.sha);assert.deepEqual(r.camera,first[angle].camera);assert.deepEqual(r.bones,first[angle].bones);
 }
 report.guards=[];
 for(const [angle,plane] of [[86.5,90],[88.1,90],[88,0]]){
  const r=await page.evaluate(({angle,plane})=>__qa0230.frame(angle,'native',false,plane),{angle,plane}),s=await page.evaluate(({angle,plane})=>__qa0230.frame(angle,'stock',false,plane),{angle,plane});
  savePNG('guard-'+angle+'-'+plane,r.capture);savePNG('stock-'+angle+'-'+plane,s.capture);report.guards.push({r,s});save();assert(!r.runtimeReady&&!r.gpu&&r.draws.some(x=>x.mode==='guard-rejected'));assert.equal(r.capture.sha,s.capture.sha);assert.equal(r.capture.err,0);
 }
 report.return87=await page.evaluate(()=>__qa0230.frame(87,'native',false,90));savePNG('return87',report.return87.capture);assert.equal(report.return87.capture.sha,first[87].capture.sha);assert.equal(report.return87.gpu.position,first[87].gpu.position);report.complete=report.errors.length===0;save();assert(report.complete);
`+src.slice(end);
src=src.replace('test-results/v077-lev-radial-actual-1600','test-results/v077-native-lat-actual-0230');
const target='research/.generated-native-lat-actual-0230.mjs';fs.writeFileSync(target,src);try{await import(pathToFileURL(path.resolve(target)).href)}finally{fs.unlinkSync(target)}
