import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-p53-visible-0430'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const configs=[
{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905},poses:[[0,53],[64,53],[101,53]]},
{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919},poses:[[47,53],[93,53]]}];
const report={scope:'Original app WebGL1 right-side p53 poses actually reached in CI52365716170, same camera and full model; color only and original CPU-deformed source coordinates, not clinical or physical device',frames:[],source:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage();
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  for(const [elev,plane] of cfg.poses){
   const prep=await page.evaluate(({elev,plane,camera})=>__qaP53.setup(elev,plane,camera),{elev,plane,camera:cfg.camera});assert.equal(prep.visible.length,17);assert.equal(prep.side,'right');assert(!prep.auto&&!prep.protect);assert.equal(prep.fullPose.elev,elev);assert.equal(prep.fullPose.plane,plane);
   const shots={};for(const [tag,mode] of [['normal','none'],['shoulder','shoulder'],['chest','chest'],['restore','none']]){
    const x=await page.evaluate(m=>__qaP53.capture(m),mode);assert.equal(x.capture.err,0);assert.equal(x.visible.length,17);assert.deepEqual(x.bones,prep.bones);assert.deepEqual(x.fullPose,prep.fullPose);assert.deepEqual(x.camera,prep.camera);assert.deepEqual(x.pv,prep.pv);
    fs.writeFileSync(path.join(OUT,elev+'-'+tag+'.png'),Buffer.from(x.capture.png.split(',')[1],'base64'));delete x.capture.png;shots[tag]=x
   }assert.equal(shots.normal.capture.sha,shots.restore.capture.sha);if(elev>0){assert.notEqual(shots.normal.capture.sha,shots.shoulder.capture.sha);assert.notEqual(shots.normal.capture.sha,shots.chest.capture.sha)}
   report.frames.push({profile:cfg.profile,elev,plane,prep,shots});save();
   const z=await page.evaluate(()=>__qaP53.source());assert.equal(z.rows.length,17);assert.deepEqual(z.meta.bones,prep.bones);assert.deepEqual(z.meta.fullPose,prep.fullPose);
   for(const row of z.rows){for(const k of ['positions','rest','faces','weights','lane','material']){
    const data=Buffer.from(row[k],'base64'),name=k==='positions'?elev+'-'+row.id+'-'+k+'.bin':row.id+'-'+k+'.bin',p=path.join(OUT,name),sha=H(data);
    if(fs.existsSync(p))assert.equal(H(fs.readFileSync(p)),sha,'source changed '+name);else fs.writeFileSync(p,data);
    row[k]={file:name,sha,bytes:data.length};
   }}
   report.source.push({profile:cfg.profile,elev,plane,...z});save();console.log('P53VISIBLE',elev,plane,cfg.profile,shots.normal.capture.sha,shots.shoulder.capture.sha,'restore match',shots.restore.capture.sha===shots.normal.capture.sha,prep.backend)
  }await ctx.close()
 }
 report.complete=report.frames.length===5&&report.source.length===5&&report.errors.length===0;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
