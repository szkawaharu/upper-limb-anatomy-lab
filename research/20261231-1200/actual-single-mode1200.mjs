import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-component90-1000'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1100/neutral-display-hook1100.js','research/20261230-1430/typed-upload-hook1430.js','research/20261230-2000/actual-hook-93752000.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const pd=path.resolve(process.env.QA_PAYLOAD || '../grid1000/actual-display');const payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)])),manifest=JSON.parse(payload.get('manifest.json'));
const selected=process.env.QA_MODE;assert(['fixed','slide'].includes(selected));manifest.rows=manifest.rows.filter(x=>x.mode===selected);assert(manifest.rows.length>0);manifest.modes=[selected];payload.set('manifest.json',Buffer.from(JSON.stringify(manifest)));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Research-only isolated single-mode actual sampled rig and direct split-field rendering; no all-direction continuum or real phone acceptance.',manifest,frames:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.dynamic=await page.evaluate(()=>__qa1600.load());save();
 for(const mode of [selected]){
  let initial=null;
  for(const angle of manifest.sequence){
   const v=await page.evaluate(({mode,angle})=>__qa1600.step(mode,angle,'lateral',true),{mode,angle});
   savePNG('sequence-'+report.frames.length,v.r.capture);
   assert(v.r.guard&&v.r.guardInfo.boneMatch&&v.r.visible.length===17&&v.r.draws.length===1&&v.r.capture.err===0&&!v.r.capture.software&&!v.r.capture.webgl2);
   const row=manifest.rows.find(x=>x.angle===angle&&x.mode===mode);assert.equal(v.highSHA,row.highSHA);assert.equal(v.lowSHA,row.lowSHA);assert.equal(v.decodedSHA,row.decodedSHA);assert.equal(v.indexSHA,row.fSHA);
   if(!initial)initial=v;const earlier=report.frames.find(x=>x.angle===angle&&x.mode===mode);if(earlier){assert.equal(v.r.capture.sha,earlier.r.capture.sha);assert.deepEqual(v.r.bones,earlier.r.bones)}
   report.frames.push(v);save();console.log('ACTUAL-SPLIT1600',mode,angle,v.r.capture.sha,v.normalMs,v.upload)
  }
 }
 report.altFrames=[];
 for(const angle of manifest.altAngles)for(const view of ['oblique','default315']){
  for(const mode of [selected]){
   const v=await page.evaluate(({mode,view,angle})=>__qa1600.step(mode,angle,view,true),{mode,view,angle});savePNG(angle+'-'+view+'-'+mode,v.r.capture);assert(v.r.guard&&v.r.guardInfo.boneMatch&&v.r.visible.length===17&&v.r.draws.length===1&&v.r.capture.err===0);report.altFrames.push(v);save()
  }
  const v=await page.evaluate(({view,angle})=>__qa0730.frame(view,'stock',angle,90),{view,angle});savePNG(angle+'-'+view+'-stock',v.capture);assert(!v.draws.length&&v.visible.length===17);report.altFrames.push({mode:'stock',angle,view,r:v});save()
 }
 report.guards=[];const a=await page.evaluate(angle=>__qa0730.frame('lateral','dynamic',angle,90),manifest.guardAngle),b=await page.evaluate(angle=>__qa0730.frame('lateral','stock',angle,90),manifest.guardAngle);savePNG('guard',a.capture);savePNG('stockguard',b.capture);assert(!a.guard&&!a.draws.length);assert.equal(a.capture.sha,b.capture.sha);report.guards.push({a,b});save();
 report.returns=[];
 for(const mode of [selected]){
  const v=await page.evaluate(({mode,angle})=>__qa1600.step(mode,angle,'lateral',true),{mode,angle:manifest.sequence[0]});savePNG('return-'+mode,v.r.capture);const initial=report.frames.find(x=>x.mode===mode);assert(v.r.capture.sha===initial.r.capture.sha&&v.r.guardInfo.boneMatch);report.returns.push(v);save()
 }
 report.complete=report.returns.length===1&&report.frames.length===manifest.sequence.length&&report.altFrames.length===manifest.altAngles.length*4&&report.guards.length===1&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
