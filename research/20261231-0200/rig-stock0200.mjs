import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-rig-0200'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\nwindow.__qaLowRig={pose(angle){$("elev").value=String(angle);update();return {requested:angle,actual:settings.elev,pose:v56ReadPose(),bones:qa2230Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id)}}};'+'\nwindow.__qaStock0200={async sample(angle,yaw){__qa2330.setup(angle,\"oblique\");state.yaw=yaw*Math.PI/180;render();gl.finish();return await __qa2330.capture()}};\n'+orig.slice(ix);
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual p90 midpoint/next sampled rig and stock-only broad-angle contour diagnostics on ordinary WebKit. Not paired fixed/slide at those broad angles, not continuous or physical-device, no production changes.',rows:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 await page.evaluate(()=>__qa2330.setup(0,'oblique'));
 const angles=[0,1.25,1.2578125,1.265625,1.2734375,1.28125,1.296875,1.3125,1.34375,1.375];
 const expected=JSON.parse(fs.readFileSync('research/20261231-0030/rig-merged0030.json','utf8'));
 // Historical rigid transforms compared at the same 1e-12 coordinate
 // tolerance used by the original WebGL1 pose guard. This only handles
 // floating-point roundoff across runner/history, never geometry gates.
 const rigidComparison=(a,b)=>{assert.deepEqual(Object.keys(a),Object.keys(b));let maxAbs=0;for(const k of Object.keys(a))for(const n of ['q','p','rest']){assert.equal(a[k][n].length,b[k][n].length);for(let i=0;i<a[k][n].length;i++)maxAbs=Math.max(maxAbs,Math.abs(a[k][n][i]-b[k][n][i]));}assert(maxAbs<=1e-12);return {maxAbs,bitwiseExact:maxAbs===0};};
 report.anchorComparisons=[];report.returnComparisons=[];
 const validate=(r,angle)=>{assert.equal(r.actual,angle);assert.equal(r.pose.elev,angle);assert.equal(r.pose.plane,90);assert.equal(r.visible.length,17);for(const x of Object.values(r.bones)){assert(Math.abs(Math.hypot(...x.q)-1)<1e-9);assert([...x.q,...x.p,...x.rest].every(Number.isFinite));}if(expected[String(angle)])report.anchorComparisons.push({angle,...rigidComparison(r.bones,expected[String(angle)])});};
 for(const angle of angles){const r=await page.evaluate(angle=>__qaLowRig.pose(angle),angle);validate(r,angle);report.rows.push(r);save();console.log('LOWRIG',angle);}
 report.returns=[];for(const angle of [1.375,1.28125,1.265625,1.25,0]){const r=await page.evaluate(angle=>__qaLowRig.pose(angle),angle);validate(r,angle);const ref=report.rows.find(q=>q.requested===angle);const {bones:a,...x}=r,{bones:b,...y}=ref;assert.deepEqual(x,y);report.returnComparisons.push({angle,...rigidComparison(a,b)});report.returns.push(r);save();}
 report.independent=[];for(const angle of [1.2578125,1.2734375,1.296875,1.34375]){await page.evaluate(angle=>__qa2330.setup(angle,'oblique'),angle);const r=await page.evaluate(angle=>__qaLowRig.pose(angle),angle);validate(r,angle);const ref=report.rows.find(q=>q.requested===angle);const {bones:a,...x}=r,{bones:b,...y}=ref;assert.deepEqual(x,y);report.independent.push({angle,...rigidComparison(a,b)});save();}
 report.rigComplete=report.rows.length===angles.length&&report.returns.length===5&&!report.errors.length;save();assert(report.rigComplete);
 report.stockFrames=[];
 for(const angle of [0,1.28125,30,60,90,135,171])for(const yaw of [315,270]){
  const r=await page.evaluate(({angle,yaw})=>__qaStock0200.sample(angle,yaw),{angle,yaw});assert.equal(r.fullPose.elev,angle);assert.equal(r.fullPose.plane,90);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);savePNG('stock-'+angle+'-'+yaw,r.capture);report.stockFrames.push({angle,yaw,...r});save();
 }
 report.stockComplete=report.stockFrames.length===14&&!report.errors.length;save();assert(report.stockComplete);
 report.complete=report.rows.length===angles.length&&report.returns.length===5&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
