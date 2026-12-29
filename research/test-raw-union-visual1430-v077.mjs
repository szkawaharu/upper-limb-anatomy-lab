import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-raw-union-visual-1430'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n' +fs.readFileSync('research/rig-planes-hook-1000-v077.js','utf8')+'\n'+fs.readFileSync('research/gap-cause-hook-1030-v077.js','utf8')+'\n'+fs.readFileSync('research/pec-union-visual-hook-1430-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
if(u.pathname.startsWith('/__qa_field/')){const p=path.join(FIELD,path.basename(u.pathname));if(!fs.existsSync(p)){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':'application/octet-stream'});return fs.createReadStream(p).pipe(res)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});





const FIELD='/tmp/union-visual1430';const fr=JSON.parse(fs.readFileSync(path.join(FIELD,'payload.json'),'utf8'));const payload=fr.payload;for(const f of Object.values(payload)){assert.equal(H(fs.readFileSync(path.join(FIELD,f.pos))),f.posSHA);assert.equal(H(fs.readFileSync(path.join(FIELD,f.face))),f.faceSHA)}
const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};const report={scope:'Original full scene with separately rendered target-only posed and exact source silhouettes; visibility/occlusion diagnosis, not clinical validation',rows:[],frames:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 await page.evaluate(c=>__qaP53.setup(0,90,c),camera);
 const rs=await page.evaluate(()=>__qaRigPlanes.sweep([90]));const nominal=rs[0].brackets[90].pose.nominalElev;assert.equal(nominal,fr.pose);
 const prep=await page.evaluate(([q,c])=>__qaP53.setup(q,90,c),[nominal,camera]);assert.equal(prep.visible.length,17);report.rows=rs;report.prep=prep;
 report.upload=await page.evaluate(p=>__qaUnion.install(p),payload);assert.equal(report.upload.length,18);

 // Source geometry rest silhouettes: same camera, isolated target-only,
 // independently confirm raw and union retain the source outline.
 for(const variant of ['neutralRaw','neutralUnion']){
  const mode='solo-pec';const x=await page.evaluate(([v,m])=>__qaUnion.capture(v,m),[variant,mode]);assert.equal(x.capture.err,0);assert.deepEqual(x.bones,prep.bones);assert.deepEqual(x.camera,prep.camera);assert.equal(x.visible.length,17);
  const b=Buffer.from(x.capture.png.split(',')[1],'base64');fs.writeFileSync(path.join(OUT,variant+'-'+mode+'.png'),b);report.frames.push({tag:variant,shots:{[mode]:{sha:x.capture.sha,pngSHA:H(b)}}});save()
 }
 for(const variant of [null,...["threeSurfaceRaw","threeSurfaceUnion","shapeBiasRaw","shapeBiasUnion"],null]){
  const tag=variant??(report.frames.length>2?'restore':'ordinary');const shots={};
  for(const mode of (variant===null?['normal','full']:['normal','full','solo-pec'])){
   const x=await page.evaluate(([v,m])=>__qaUnion.capture(v,m),[variant,mode]);assert.equal(x.capture.err,0);assert.deepEqual(x.bones,prep.bones);assert.deepEqual(x.camera,prep.camera);assert.equal(x.visible.length,17);
   const b=Buffer.from(x.capture.png.split(',')[1],'base64');fs.writeFileSync(path.join(OUT,tag+'-'+mode+'.png'),b);shots[mode]={sha:x.capture.sha,w:x.capture.w,h:x.capture.h,pngSHA:H(b)}
  }
  report.frames.push({tag,shots});save();console.log('UNION_VISUAL_CAPTURE',tag,JSON.stringify(shots));
 }
 assert.equal(report.frames[2].shots.normal.sha,report.frames.at(-1).shots.normal.sha);assert.equal(report.frames[2].shots.full.sha,report.frames.at(-1).shots.full.sha);report.complete=report.frames.length===8&&report.errors.length===0;save();assert(report.complete);await ctx.close()
}finally{save();if(browser)await browser.close();server.close()}