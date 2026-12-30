import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-coupled-0300'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261231-0300/coupled-hook0300.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const payload=new Map(fs.readdirSync('/tmp/trap-compare0230').map(f=>[f,fs.readFileSync('/tmp/trap-compare0230/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual WebKit same human body, original stock, historical upper trapezius, and simultaneous historical trap plus constrained rhomboid minor diagnostic at 30 and 60 degrees. All 17 muscles visible. No new full-body medical or physical device qualification.',frames:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 report.uploads=await page.evaluate(()=>__qaT0230.load());save();
 const cases=[];for(const a of [30,60])for(const y of [315,270])for(const mode of ['stock','candidate','coupled'])cases.push({a,y,mode});
 cases.push({a:30,y:315,mode:'coupled'},{a:30,y:315,mode:'candidate'},{a:30,y:315,mode:'stock'},{a:45,y:315,mode:'coupled'},{a:45,y:315,mode:'stock'});
 for(let i=0;i<cases.length;i++){
  const {a,y,mode}=cases[i];const r=await page.evaluate(({a,y,mode})=>__qaT0230.frame(a,mode,y),{a,y,mode});assert.equal(r.fullPose.elev,a);assert.equal(r.fullPose.plane,90);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);
  const applicable=[30,60].includes(a);assert.equal(r.guard,applicable);if(mode!=='stock'&&applicable){assert(r.draws.length&&r.draws.every(x=>x.angle===a));const kind=[...new Set(r.draws.map(x=>x.kind))].sort();assert.deepEqual(kind,mode==='coupled'?['v58RhomboidMinor','v59TrapUpper']:['v59TrapUpper']);}else assert(!r.draws.length);
  savePNG('trap-compare-'+i,r.capture);report.frames.push(r);save();console.log('TRAP_COMPARE',i,a,y,mode,r.capture.sha);
 }
 assert.equal(report.frames[0].capture.sha,report.frames[14].capture.sha);assert.equal(report.frames[1].capture.sha,report.frames[13].capture.sha);assert.equal(report.frames[2].capture.sha,report.frames[12].capture.sha);assert.equal(report.frames[15].capture.sha,report.frames[16].capture.sha);report.complete=report.frames.length===17&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
