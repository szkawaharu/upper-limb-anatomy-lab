import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),idx=orig.lastIndexOf('})();');assert(idx>0);
const html=orig.slice(0,idx)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0400/lower-morph-hook0400.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(idx);
const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Research common source LOD continuous display morph versus CPU exact field interpolation in same ordinary native WebKit human body. No complete continuous contact, physical-device or release evidence.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:process.env.QA_CHROMIUM_PATH||'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 report.uploads=await page.evaluate(()=>__qaMorph0400.load());save();
 const close={target:[.25,1.12,.40],zoom:1.65,pitch:.075};const pairs=[15,45,75,105,120,135,150,171];
 async function frame(angle,mode,yaw=315){
  const r=await page.evaluate(({a,yaw,mode,close})=>__qaMorph0400.frame(a,yaw,mode,close),{a:angle,yaw,mode,close});
  assert(r.fullPose.elev===angle&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);
  assert.equal(r.guard,mode!=='stock');if(mode!=='stock')assert(r.draws.length>0&&r.draws.every(x=>x.faces===report.uploads.faces&&x.elev===angle));
  if(mode==='gpu')assert(r.stats.uploads===0&&r.stats.cpuUpdates===0&&r.stats.gpuDraws>0);
  const n='morph-'+angle+'-'+mode+'-'+report.frames.length;savePNG(n,r.capture);r.name=n;report.frames.push(r);save();console.log('FRAME',n,r.capture.sha);return r
 }
 const first=await frame(90,'stock');
 for(const a of pairs){await frame(a,'cpu');await frame(a,'gpu')}
 report.motion=[];for(const mode of ['cpu','gpu']){
  const angles=[0,30,60,90,105,135,150,171,150,135,105,90,60,30,0];
  const r=await page.evaluate(({angles,mode,close})=>__qaMorph0400.motion(angles,mode,close),{angles,mode,close});assert(r.rows.length===angles.length&&r.rows.every((x,i)=>x.actual===angles[i]&&x.guard)&&angles.every(a=>r.draws.some(d=>d.elev===a&&d.mode===mode)));if(mode==='gpu')assert(r.stats.uploads===0&&r.stats.cpuUpdates===0&&r.stats.gpuDraws>0);report.motion.push(r);save()
 }
 const last=await frame(90,'stock');assert.equal(first.capture.sha,last.capture.sha);
 report.complete=report.frames.length===18&&!report.errors.length&&report.motion.length===2;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
