import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-temporal-triple-display-0930'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js',P+'/temporal-hook0930.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const pd='/tmp/temporal-display0930';const payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)])),manifest=JSON.parse(payload.get('manifest.json'));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual original WebGL1 same-body three selected poses with corrected native upper trapezius, latissimus and serratus together plus other 14 original muscles; exact pose return checks. No physical-device or continuous release acceptance.',manifest,frames:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.uploads=await page.evaluate(()=>__qa0730.load());assert.equal(report.uploads.length,18);save();
 const expected=new Map();
 for(const angle of [86,86.5,87]){
  for(const view of ['lateral','oblique']){
   let first=null;
   for(const mode of ['stock','base','candidate']){
    const r=await page.evaluate(({view,mode,angle})=>__qa0730.frame(view,mode,angle,90),{view,mode,angle});const n=report.frames.length;savePNG(angle+'-'+view+'-'+mode+'-'+n,r.capture);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);assert(!r.capture.software&&!r.capture.webgl2);
    if(!first)first=r;else{assert.deepEqual(first.camera,r.camera);assert.deepEqual(first.bones,r.bones);assert.deepEqual(first.fullPose,r.fullPose)}
    if(!r.guard){report.failedGuard=r.guardInfo;save();console.log('FAILED_GUARD',JSON.stringify(r.guardInfo))}assert(r.guard);assert.deepEqual(r.draws.map(x=>x.kind).sort(),mode==='stock'?[]:['lat','serr','trap']);
    report.frames.push({angle,view,mode,r});if(mode==='candidate')expected.set(angle+'/'+view,r);save();console.log('ACTUAL0930',angle,view,mode,r.capture.sha,r.capture.finish)
   }
  }
 }
 report.returns=[];for(const [angle,view] of [[86.5,'oblique'],[86,'oblique'],[87,'lateral']]){
  const r=await page.evaluate(({angle,view})=>__qa0730.frame(view,'candidate',angle,90),{angle,view});savePNG('return-'+angle+'-'+view,r.capture);const ref=expected.get(angle+'/'+view);assert.equal(r.capture.sha,ref.capture.sha);assert.deepEqual(r.bones,ref.bones);assert.deepEqual(r.fullPose,ref.fullPose);assert(r.guard);report.returns.push({angle,view,r});save()
 }
 report.guards=[];for(const[angle,plane]of [[86.25,90],[86.5,0]]){
  const a=await page.evaluate(({angle,plane})=>__qa0730.frame('oblique','candidate',angle,plane),{angle,plane}),b=await page.evaluate(({angle,plane})=>__qa0730.frame('oblique','stock',angle,plane),{angle,plane});savePNG('guard-'+angle+'-'+plane,a.capture);savePNG('stock-'+angle+'-'+plane,b.capture);assert(!a.guard&&!a.draws.length);assert.equal(a.capture.sha,b.capture.sha);report.guards.push({angle,plane,a,b});save();
 }
 report.complete=report.frames.length===18&&report.returns.length===3&&report.guards.length===2&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
