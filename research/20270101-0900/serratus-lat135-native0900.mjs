import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-component90-1000'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const marked=orig.replace('uniform vec3 color;uniform float opacity;uniform float kind;','uniform float qa0130IdPass;uniform vec3 color;uniform float opacity;uniform float kind;').replace('gl_FragColor=vec4(rgb,opacity);','gl_FragColor=vec4(qa0130IdPass>0.5?color:rgb,opacity);');assert(marked!==orig);const ii=marked.lastIndexOf('})();');
let hooks=['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1100/neutral-display-hook1100.js','research/20261230-1430/typed-upload-hook1430.js','research/20261230-2000/actual-hook-93752000.js','research/20261231-1300/serratus-samebody-hook1300.js','research/20270101-0130/visible-structure-hook0130.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n');
hooks=hooks.replace('return {sha,err,w:canvas.width,h:canvas.height,png,js,finish,','const chunks=[];for(let i=0;i<raw.length;i+=30000)chunks.push(String.fromCharCode(...raw.subarray(i,i+30000)));return {sha,raw64:btoa(chunks.join("")),err,w:canvas.width,h:canvas.height,png,js,finish,');
hooks=hooks.replace("if(view==='oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}}","if(view==='oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}if(view.startsWith('yaw')){state.yaw=Number(view.slice(3))*Math.PI/180;state.target=[.84391375,1.88301677,.36147245];state.zoom=.80;state.pitch=.075}}");
hooks=hooks.replace("if(k&&qa0730Mode!=='stock'&&qa0730Manifest&&qa0730Guard())","if(k&&qa0730Mode!=='stock'&&qa0730Mode!=='serratus-only'&&qa0730Manifest&&qa0730Guard())");
hooks=hooks.replace("window.__qa1300={","window.__qa1300={set(on){qa1300Active=on;},");
hooks=hooks.replace("state.zoom=.80;state.pitch=.075}}","state.zoom=.80;state.pitch=.075}if(view.startsWith('wide')){state.yaw=Number(view.slice(4))*Math.PI/180;state.target=[.70,1.35,.23];state.zoom=2.75;state.pitch=.10}}");
assert(hooks.includes('raw64:btoa')&&hooks.includes("view.startsWith('wide')")&&hooks.includes("qa0730Mode!=='serratus-only'")&&hooks.includes('set(on){qa1300Active=on;'));const html=marked.slice(0,ii)+hooks+'\n'+marked.slice(ii);
const pd=path.resolve(process.env.QA_PAYLOAD || '../grid1000/actual-display');const payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)])),manifest=JSON.parse(payload.get('manifest.json'));
const selected=process.env.QA_MODE;assert(['fixed','slide'].includes(selected));manifest.rows=manifest.rows.filter(x=>x.mode===selected);assert(manifest.rows.length>0);manifest.modes=[selected];payload.set('manifest.json',Buffer.from(JSON.stringify(manifest)));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual sampled 135° four-way LAT and serratus comparison on the same 17-muscle body. Known numerical/contact failures, no continuous, clinical, or physical-device release claim.',manifest,frames:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{const raw=Buffer.from(x.raw64,'base64');assert.equal(raw.length,x.w*x.h*4);assert.equal(H(raw),x.sha);fs.writeFileSync(path.join(OUT,n+'.rgba'),raw);fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;delete x.raw64;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.dynamic=await page.evaluate(()=>__qa1300.load());assert.equal(report.dynamic.serratus.actualHighSHA,manifest.serratus.highSHA);assert.equal(report.dynamic.serratus.actualLowSHA,manifest.serratus.lowSHA);assert.equal(report.dynamic.serratus.actualIndexSHA,manifest.serratus.fSHA);save();
 const views=(process.env.QA_VIEWS||'yaw45,yaw90').split(',');assert(views.length&&views.every(v=>/^(yaw|wide)(0|45|90|315)$/.test(v)));assert.equal(selected,'slide');const angle=135,mode='slide';
 report.legend={};let first=true;
 function check(a,state){const n=state==='both'?2:state==='stock'?0:1;assert(a.guard&&a.guardInfo.boneMatch&&a.guardInfo.boneMaxDiff===0&&a.visible.length===17&&a.draws.length===n&&a.capture.err===0&&!a.capture.software&&!a.capture.webgl2);assert.equal(a.draws.some(x=>x.kind==='lat'&&x.indexCount===manifest.rows[0].faces*3),state==='both'||state==='lat-only');assert.equal(a.draws.some(x=>x.kind==='serratus'&&x.indexCount===manifest.serratus.faces*3),state==='both'||state==='serratus-only');}
 async function frame(view,state,id){return page.evaluate(({view,state,id,angle})=>{__qa0130.set(id);__qa1300.set(state==='both'||state==='serratus-only');return __qa0730.frame(view,state==='stock'?'stock':state==='serratus-only'?'serratus-only':'dynamic',angle,90);},{view,state,id,angle});}
 for(const view of views){
  const cache=new Map();
  for(const state of ['both','lat-only','serratus-only','stock']){
   let normal;
   if(first){
    assert.equal(state,'both');await page.evaluate(()=>__qa0130.set(false));
    const x=await page.evaluate(({mode,angle,view})=>__qa1300.step(mode,angle,view,true),{mode,angle,view});normal=x.r;
    report.initialLATUpload={highSHA:x.highSHA,lowSHA:x.lowSHA,decodedSHA:x.decodedSHA,indexSHA:x.indexSHA,normalSHA:x.normalSHA,normalMs:x.normalMs,upload:x.upload};assert.equal(x.highSHA,manifest.rows[0].highSHA);assert.equal(x.lowSHA,manifest.rows[0].lowSHA);assert.equal(x.indexSHA,manifest.rows[0].fSHA);
    first=false;
   }else normal=await frame(view,state,false);
   check(normal,state);savePNG(view+'-'+state+'-normal',normal.capture);cache.set(state,normal);
   const id=await frame(view,state,true);check(id,state);savePNG(view+'-'+state+'-id',id.capture);
   for(const x of [normal,id]){const ref=cache.get('both');assert.deepEqual(x.camera,ref.camera);assert.deepEqual(x.bones,ref.bones);assert.deepEqual(x.fullPose,ref.fullPose);assert.deepEqual(x.visible,ref.visible);}
   report.frames.push({view,state,pass:'normal',r:normal},{view,state,pass:'id',r:id});report.legend=await page.evaluate(()=>__qa0130.legend());save();console.log(view,state,normal.capture.sha,id.capture.sha);
  }
  const ret=await frame(view,'both',false);check(ret,'both');savePNG(view+'-both-return',ret.capture);assert.equal(ret.capture.sha,cache.get('both').capture.sha);assert.deepEqual(ret.bones,cache.get('both').bones);report.frames.push({view,state:'both',pass:'return',r:ret});save();
 }
 // Explicit negative guard at unsupported pose, with both requested.
 const guard=await page.evaluate(async()=>{__qa1300.set(true);__qa0130.set(false);const dynamic=await __qa0730.frame('yaw90','dynamic',60,90),stock=await __qa0730.frame('yaw90','stock',60,90);return {dynamic,stock};});
 assert(!guard.dynamic.guard&&!guard.dynamic.draws.length&&!guard.stock.draws.length&&guard.dynamic.capture.sha===guard.stock.capture.sha);
 savePNG('unsupported-dynamic',guard.dynamic.capture);savePNG('unsupported-stock',guard.stock.capture);report.guards=guard;
 report.complete=report.frames.length===views.length*9&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
