import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-fascial-raw-0700'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n' +fs.readFileSync('research/fascial-binding-hook-0700-v077.js','utf8')+'\n'+fs.readFileSync('research/fascial-raw-hook-0700-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});



const receipt=JSON.parse(fs.readFileSync('/tmp/fascial-field/receipt.json'));assert(receipt.complete&&!receipt.releaseReady);
for(const r of receipt.rows){const b=fs.readFileSync('/tmp/fascial-field/'+r.tag+'-multiplier.f32');assert.equal(H(b),r.multiplierSHA);r.multiplierB64=b.toString('base64')}
const raw=JSON.parse(fs.readFileSync('/tmp/raw-direct-0530.json')).rows.find(x=>x.id==='v60DeltPost');
const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};const report={scope:'Actual closed rest topology with original and two virtual fascia coupling weights; bone-linear deformation diagnostic only',frames:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 const binding=await page.evaluate(r=>__qaOriginBinding.prepare(r),receipt);for(const r of binding.rows)for(const k of ['weights','lane','material'])delete r[k+'B64'];report.binding=binding;save();
 for(const elev of [101]){
  const prep=await page.evaluate(([e,c])=>__qaP53.setup(e,53,c),[elev,camera]);const rows=await page.evaluate(d=>__qaFascialRaw.prepare(d),raw);assert(rows.length===3);
  for(const r of rows){const b=Buffer.from(r.positionsB64,'base64');assert.equal(H(b),r.sha);fs.writeFileSync(path.join(OUT,elev+'-'+r.mode+'-positions.f32'),b);delete r.positionsB64;const w=Buffer.from(r.rawWeightsB64,'base64');assert.equal(H(w),r.weightsSHA);fs.writeFileSync(path.join(OUT,elev+'-'+r.mode+'-weights.f32'),w);delete r.rawWeightsB64;assert(r.maxOriginRigidErrorMm<.0001&&r.maxInsertionRigidErrorMm<.0001&&r.insertion===561&&r.uploadExact);if(r.mode==='legacy')assert.equal(r.sha,'186e3ac13b1b86280609e5e36cf6425f783a4d241e096834daed4bf3e3c4f76d')}
  const shots={};
  for(const [tag,mode,tint] of [['stock','ordinary','none'],['legacy-linear','legacy','none'],['core2-linear','core2','none'],['core5-linear','core5','none'],['stock-shoulder','ordinary','shoulder'],['legacy-linear-shoulder','legacy','shoulder'],['core2-linear-shoulder','core2','shoulder'],['core5-linear-shoulder','core5','shoulder'],['stock-return','ordinary','none']]){
   const x=await page.evaluate(([m,t])=>__qaFascialRaw.capture(m,t),[mode,tint]);assert.equal(x.result.capture.err,0);assert.equal(x.result.visible.length,17);assert.deepEqual(x.result.camera,prep.camera);assert.deepEqual(x.result.bones,prep.bones);assert.deepEqual(x.result.fullPose,prep.fullPose);if(mode!=='ordinary')assert(x.draws.length>0&&x.draws.every(y=>y===mode));
   fs.writeFileSync(path.join(OUT,elev+'-'+tag+'.png'),Buffer.from(x.result.capture.png.split(',')[1],'base64'));delete x.result.capture.png;shots[tag]=x;
  }
  assert.equal(shots.stock.result.capture.sha,shots['stock-return'].result.capture.sha);report.frames.push({elev,prep,rows,shots});console.log('FASCIAL_RAW',elev,JSON.stringify(rows));save();
 }
 report.complete=report.frames.length===1&&report.errors.length===0;save();assert(report.complete);await ctx.close()
}finally{save();if(browser)await browser.close();server.close()}
