import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-post-contact-render-0800'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n' +fs.readFileSync('research/cuff-source-hook-0730-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});





const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};
const dir='research/cuff-0730/',manifest=JSON.parse(fs.readFileSync(dir+'manifest.json')),expected=JSON.parse(fs.readFileSync(dir+'pose-receipt.json'));
const read=n=>{const b=gunzipSync(fs.readFileSync(dir+manifest[n].file));assert.equal(H(b),manifest[n].sha256);assert.equal(b.length,manifest[n].bytes);return b};
const names=['supraspinatus','infraspinatus','teresMinor','teresMajor'];
const contact=fs.readFileSync('/tmp/post0800/minor-post-contact-0.f32');assert.equal(H(contact),'231bda9b19873924e9fe8421c0b12d5d5f52d9b951678265a0bb3ade31b1aca3');
const dual=fs.readFileSync('research/v077-20261229-0730-minor-neo-dual-0.f32');assert.equal(H(dual),'ddc02e3378565850be8d86eea16313a340d1215c46343cbb0766be3ea81f397d');
const report={scope:'Actual ordinary right-body source minor with posterior contact trial; static research view only, not release',frames:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 for(const [view,cam]of [['opposite',{...camera,yaw:camera.yaw-Math.PI}],['lateral',{...camera,yaw:camera.yaw-Math.PI/2}]]){
  const elev=0, prep=await page.evaluate(([e,c])=>__qaP53.setup(e,53,c),[elev,cam]),ex=expected.find(x=>x.elev===elev);assert.deepEqual(prep.bones,ex.meta.bones);assert.deepEqual(prep.fullPose,ex.meta.fullPose);assert.equal(prep.camera.yaw,cam.yaw)
  const shots={},uploads={};
  async function set(shape){
   const rows=names.map(name=>{const v=name==='teresMinor'&&shape==='dual'?dual:name==='teresMinor'&&shape==='contact'?contact:read('0-'+name+'-harmonic-dqs.f32'),f=read(name+'-faces.u32');return{name,v:v.toString('base64'),f:f.toString('base64'),vSHA:H(v),fSHA:H(f)}});
   const upload=await page.evaluate(r=>__qaCuffSource.prepare(r),rows);assert.equal(upload.length,4);assert(upload.every(x=>x.exactUpload));uploads[shape]=upload
  }
  async function shot(tag,mode,tint){
   const x=await page.evaluate(([m,t])=>__qaCuffSource.capture(m,t),[mode,tint]);assert.equal(x.result.capture.err,0);assert.equal(x.result.visible.length,17);assert.deepEqual(x.result.camera,prep.camera);assert.deepEqual(x.result.bones,prep.bones);assert.deepEqual(x.result.fullPose,prep.fullPose);assert.equal(x.draws.filter(x=>x.action==='replace-source').length,mode==='stock'?0:1);assert.equal(x.draws.filter(x=>x.action==='skip-old-tendon').length,mode==='stock'?0:1)
   fs.writeFileSync(path.join(OUT,view+'-'+tag+'.png'),Buffer.from(x.result.capture.png.split(',')[1],'base64'));delete x.result.capture.png;shots[tag]=x
  }
  await set('dqs');await shot('stock','stock',false);await shot('dqs','minor',false);await shot('dqs-tint','minor',true)
  await set('dual');await shot('dual','minor',false);await shot('dual-tint','minor',true)
  await set('contact');await shot('contact','minor',false);await shot('contact-tint','minor',true);await shot('stock-return','stock',false)
  assert.equal(shots.stock.result.capture.sha,shots['stock-return'].result.capture.sha);report.frames.push({view,elev,prep,uploads,shots});console.log('VIEW',view,JSON.stringify(uploads.contact));save()
 }
 report.complete=report.frames.length===2&&report.errors.length===0;save();assert(report.complete);await ctx.close()
}finally{save();if(browser)await browser.close();server.close()}
