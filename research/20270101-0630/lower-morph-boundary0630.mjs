import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-morph-boundary-0630'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),idx=orig.lastIndexOf('})();');assert(idx>0);
const html=orig.slice(0,idx)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0400/lower-morph-hook0400.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
window.__qaBoundary0630={async frame(a,p,mode,close){
 morph0400Mode='stock';__qa2330.setup(a,'oblique');$('plane').step='any';$('plane').value=String(p);update();state.yaw=315*Math.PI/180;state.pitch=close.pitch;state.target=close.target.slice();state.zoom=close.zoom;
 morph0400Mode=mode;__qaMorph0400.reset();const r=await __qa2330.capture();r.mode=mode;r.guard=morph0400Guard();r.draws=morph0400Draws.slice();r.stats={...morph0400Stats};return r;
}};
`+'\n'+orig.slice(idx);
const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Native WebKit guarded lower LOD abrupt-boundary check, exact same scene with tiny pose changes; no physical iPhone/iPad or full continuous motion proof.',frames:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,name));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.uploads=await page.evaluate(()=>__qaMorph0400.load());assert.equal(report.uploads.faces,156276);save();
 const group=process.env.QA_GROUP||'plane',close={target:[.25,1.12,.40],zoom:1.65,pitch:.075};
 const inside=group==='plane'?[135,90]:[171,90],outside=group==='plane'?[135,89.999]:[171.001,90];
 const cases=[['stock-in',inside,'stock',false],['stock-out',outside,'stock',false],['gpu-in',inside,'gpu',true],['gpu-out',outside,'gpu',false],['gpu-return',inside,'gpu',true],['stock-return',inside,'stock',false]];
 report.group=group;report.inside=inside;report.outside=outside;
 for(const [name,pose,mode,want]of cases){
  const r=await page.evaluate(({pose,mode,close})=>__qaBoundary0630.frame(...pose,mode,close),{pose,mode,close});assert.equal(r.fullPose.elev,pose[0]);assert.equal(r.fullPose.plane,pose[1]);assert.equal(r.guard,want);assert(r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);assert.equal(r.stats.cpuUpdates,0);assert.equal(r.stats.uploads,0);assert.equal(r.draws.length===0,!want);
  const b=Buffer.from(r.capture.png.split(',')[1],'base64');delete r.capture.png;fs.writeFileSync(path.join(OUT,name+'.png'),b);r.name=name;report.frames.push(r);save();console.log('FRAME',name,r.capture.sha)
 }
 const f=Object.fromEntries(report.frames.map(r=>[r.name,r]));for(const [x,y]of [['stock-out','gpu-out'],['gpu-in','gpu-return'],['stock-in','stock-return']]){
  assert.equal(f[x].capture.sha,f[y].capture.sha);assert.deepEqual(f[x].fullPose,f[y].fullPose);assert.deepEqual(f[x].camera,f[y].camera);assert.deepEqual(f[x].bones,f[y].bones)
 }
 report.complete=report.frames.length===6&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
