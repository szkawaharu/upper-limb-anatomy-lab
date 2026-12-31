import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0030/midpoint-rig-hook0030.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Measured three discrete corrected shoulder poses 134.5/134.75/135, same 17 muscles, additional true stock rig samples across interval, no continuous deformation or real-device claim.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:process.env.QA_CHROMIUM_PATH||'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 report.uploads=await page.evaluate(()=>__qa1400.load());save();
 const close={target:[.84391375,1.88301677,.36147245],zoom:.80,pitch:.075};const cases=[
 {a:135,yaw:45,mode:'candidate'},{a:134.75,yaw:45,mode:'middle'},{a:134.5,yaw:45,mode:'neighbor'},
 {a:135,yaw:0,mode:'candidate'},{a:134.75,yaw:0,mode:'middle'},{a:134.5,yaw:0,mode:'neighbor'},
 {a:135,yaw:45,mode:'candidate',close},{a:134.75,yaw:45,mode:'middle',close},{a:134.5,yaw:45,mode:'neighbor',close},
 {a:135,yaw:0,mode:'candidate',close},{a:134.75,yaw:0,mode:'middle',close},{a:134.5,yaw:0,mode:'neighbor',close},
 {a:134.625,yaw:45,mode:'stock',close},{a:134.625,yaw:45,mode:'middle',close},{a:135,yaw:45,mode:'candidate',close}];
 for(let i=0;i<cases.length;i++){
   const {a,yaw,mode,close}=cases[i],start=performance.now(),r=await page.evaluate(({a,yaw,mode,close})=>__qa1400.frame(a,yaw,mode,close),{a,yaw,mode,close});
   assert(r.fullPose.elev===a&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);
   const eligible=(a===135&&mode==='candidate')||(a===134.5&&mode==='neighbor')||(a===134.75&&mode==='middle');assert.equal(r.guard,eligible);
   assert.equal(r.draws.length,eligible?4:0);
   if(r.draws.length){assert(r.draws.every(x=>x.mode===mode));assert.deepEqual(r.draws.map(x=>x.kind).sort(),['v59TrapMiddle','v59TrapUpper','v60DeltPost','v60DeltMid'].sort())}
   r.captureElapsedMs=performance.now()-start;savePNG('trap-compare-'+i,r.capture);report.frames.push(r);save();console.log('TRAP_AMBIENT',i,a,yaw,mode,r.capture.sha)
 }
 assert.equal(report.frames[6].capture.sha,report.frames[14].capture.sha);assert.equal(report.frames[12].capture.sha,report.frames[13].capture.sha);for(let j=0;j<=8;j++){const a=134.5+j/16;const sample=await page.evaluate(a=>__qa0030.measureRig(a),a);assert(sample.pose.elev===a&&sample.pose.plane===90&&sample.visible.length===17);report.rigSamples.push(sample);save();console.log('MEASURED_RIG',a,JSON.stringify(sample.bones));}
for(const a of [134.5,134.75,135]){const frame=report.frames.find(x=>x.angle===a&&x.guard);const rig=report.rigSamples.find(x=>x.pose.elev===a);assert.deepEqual(frame.bones,rig.bones);}report.complete=report.frames.length===15&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
