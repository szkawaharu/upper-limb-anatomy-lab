import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-fascial-actual-0700'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n' +fs.readFileSync('research/fascial-binding-hook-0700-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});


const receipt=JSON.parse(fs.readFileSync('/tmp/fascial-field/receipt.json'));assert(receipt.complete&&!receipt.releaseReady);
for(const r of receipt.rows){const b=fs.readFileSync('/tmp/fascial-field/'+r.tag+'-multiplier.f32');assert.equal(H(b),r.multiplierSHA);r.multiplierB64=b.toString('base64')}
const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};
const report={scope:'Actual stock source, normal GPU render and two virtual fascia coupling rest-only hypotheses, not measured anatomy or release pass',frames:[],errors:[],complete:false,releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 assert((await page.evaluate(()=>__qaOriginBinding.status())).captured);
 const binding=await page.evaluate(r=>__qaOriginBinding.prepare(r),receipt);for(const r of binding.rows)for(const key of ['weights','lane','material']){const b=Buffer.from(r[key+'B64'],'base64');assert.equal(H(b),r[key==='weights'?'weightSHA':key+'SHA']);fs.writeFileSync(path.join(OUT,r.tag+'-'+key+'.f32'),b);delete r[key+'B64']}
 report.binding=binding;console.log('FASCIAL_BINDINGS',JSON.stringify(binding));save();
 for(const elev of [0,45,90,101]){
  const prep=await page.evaluate(([e,c])=>__qaP53.setup(e,53,c),[elev,camera]);const states={},shots={};
  for(const mode of ['legacy','legacyFixedReg','core2','core5']){
   const x=await page.evaluate(m=>__qaOriginBinding.state(m),mode);const b=Buffer.from(x.positionsB64,'base64');assert.equal(H(b),x.positionSHA);fs.writeFileSync(path.join(OUT,elev+'-'+mode+'-positions.f32'),b);delete x.positionsB64;assert(x.maxOriginRigidErrorMm<.0001&&x.maxInsertionRigidErrorMm<.0001);assert.deepEqual(x.bones,prep.bones);states[mode]=x;
   if(mode==='legacy'&&elev===101)assert.equal(x.positionSHA,'0ee69f93eed80c582e41bdfba4979259acba70ca949dfd012965b5138be79fbc');
  }
  for(const [tag,mode,tint] of [['legacy','legacy','none'],['legacyFixedReg','legacyFixedReg','none'],['core2','core2','none'],['core5','core5','none'],['legacy-shoulder','legacy','shoulder'],['legacyFixedReg-shoulder','legacyFixedReg','shoulder'],['core2-shoulder','core2','shoulder'],['core5-shoulder','core5','shoulder'],['legacy-return','legacy','none']]){
   const x=await page.evaluate(([m,t])=>__qaOriginBinding.capture(m,t),[mode,tint]);assert.equal(x.result.capture.err,0);assert.equal(x.result.visible.length,17);assert.deepEqual(x.result.camera,prep.camera);assert.deepEqual(x.result.bones,prep.bones);assert.deepEqual(x.result.fullPose,prep.fullPose);if(mode!=='legacy')assert(x.hits.length>0&&x.hits.every(y=>y.mode===mode&&y.side==='right'));else assert.equal(x.hits.length,0);
   fs.writeFileSync(path.join(OUT,elev+'-'+tag+'.png'),Buffer.from(x.result.capture.png.split(',')[1],'base64'));delete x.result.capture.png;shots[tag]=x;
  }
  assert.equal(shots.legacy.result.capture.sha,shots['legacy-return'].result.capture.sha);
  report.frames.push({elev,prep,states,shots});console.log('FASCIAL_POSE',elev,JSON.stringify(states));save()
 }
 report.complete=report.frames.length===4&&report.errors.length===0;save();assert(report.complete);await ctx.close()
}finally{save();if(browser)await browser.close();server.close()}
