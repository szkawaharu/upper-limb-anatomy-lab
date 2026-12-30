import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-flap-0200'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\nwindow.__qaLowRig={pose(angle){$("elev").value=String(angle);update();return {requested:angle,actual:settings.elev,pose:v56ReadPose(),bones:qa2230Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id)}}};'+'\nwindow.__qaStock0200={async sample(angle,yaw,hidden){__qa2330.setup(angle,\"oblique\");state.yaw=yaw*Math.PI/180;for(const k of hidden)$(k).checked=false;update();render();gl.finish();return await __qa2330.capture()}};\n'+orig.slice(ix);
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual stock same-body muscle visibility ablation at observed shoulder protrusion. Diagnostic only; not fix, physical-device, or medical validation.',rows:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 report.frames=[];
 const cases=[{angle:30,hidden:[]},{angle:30,hidden:['v59TrapUpper']},{angle:30,hidden:['v59TrapMiddle']},{angle:30,hidden:['v58Levator']},{angle:30,hidden:['v60DeltAnt']},{angle:30,hidden:['v60DeltMid']},{angle:30,hidden:['v60DeltPost']},{angle:30,hidden:[]},{angle:60,hidden:[]},{angle:60,hidden:['v59TrapUpper']},{angle:60,hidden:['v60DeltMid']}];
 for(let i=0;i<cases.length;i++){
  const {angle,hidden}=cases[i],yaw=315;const r=await page.evaluate(({angle,yaw,hidden})=>__qaStock0200.sample(angle,yaw,hidden),{angle,yaw,hidden});assert.equal(r.fullPose.elev,angle);assert.equal(r.fullPose.plane,90);assert.equal(r.visible.length,17-hidden.length);assert(hidden.every(k=>!r.visible.includes(k)));assert.equal(r.capture.err,0);
  savePNG('ablation-'+i,r.capture);report.frames.push({angle,yaw,hidden,...r});save();console.log('FLAP',i,angle,hidden,r.capture.sha);
 }
 assert.equal(report.frames[0].capture.sha,report.frames[7].capture.sha);report.complete=report.frames.length===cases.length&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
