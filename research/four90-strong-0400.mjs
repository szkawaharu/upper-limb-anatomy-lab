// Actual browser original WebGL1, no GL2 shader conversion or changed app files.
import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-four90-strong-0400'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const original=b.toString(),ix=original.lastIndexOf('})();');assert(ix>0);
const html=original.slice(0,ix)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/four90-strong-hook0400.js','utf8')+'\n'+original.slice(ix);
const payload=new Map,fd='/tmp/four90-strong0400';for(const f of fs.readdirSync(fd))payload.set(f,fs.readFileSync(fd+'/'+f));
const atlasExpected=new Map;for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Original WebGL1 four simultaneous exact 90 endpoints, guarded edge repairs and stronger static source-local divergence-free plus shape-repair trapezius trial; 13 other stock muscles. Static diagnostic only, not whole-contact/continuous/physical-device qualification.',frames:[],compare:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));const savePNG=(name,x)=>{fs.writeFileSync(path.join(OUT,name+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.runtime=await page.evaluate(()=>__qa0330.load());assert.equal(report.runtime.uploads.length,8);assert(report.runtime.backend.startsWith('WebGL 1'));save();
 const modes={stock:[],four:['trap','mid','post','lat'],guarded:['trapG','midG','postG','lat'],target:['trapS','midG','postG','lat']};
 const kinds=r=>[...new Set(r.draws.map(d=>d.kind))].sort();
 const check=(r,first,mode,match)=>{
  assert.deepEqual(r.bones,first.bones);assert.deepEqual(r.camera,first.camera);assert.deepEqual(r.fullPose,first.fullPose);
  assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);assert.equal(r.match,match);
  assert.deepEqual(kinds(r),match?modes[mode].slice().sort():[]);
  for(const d of r.draws){const upload=report.runtime.uploads.find(x=>x.kind===d.kind);assert.equal(d.count,3*upload.faces);assert.equal(d.angle,90)}
 };
 for(const view of ['oblique315','right-lateral','right-oblique']){
  await page.evaluate(view=>__qa0330.setup(view),view);let first=null;
  const list=['guarded','target'];
  for(const mode of list){
   for(const tint of ['ordinary','identify']){
    const label=mode+'-'+tint,r=await page.evaluate(({mode,tint})=>__qa0330.frame(mode,tint),{mode,tint});
    savePNG(view+'-'+label,r.capture);report.frames.push({view,label,r});save();if(!first)first=r;check(r,first,mode,true);assert.equal(r.fullPose.elev,90);
    console.log('FOUR90',view,label,r.capture.sha,kinds(r).join(','));
   }
  }
  const r=await page.evaluate(()=>__qa0330.frame('guarded','ordinary'));savePNG(view+'-return',r.capture);check(r,first,'guarded',true);assert.equal(r.capture.sha,first.capture.sha);report.frames.push({view,label:'return',r});save()
 }
 report.guards=[];
 for(const [angle,plane] of [[89.5,90],[90,0]]){
  await page.evaluate(({angle,plane})=>__qa0330.setup('oblique315',angle,plane),{angle,plane});
  const s=await page.evaluate(()=>__qa0330.frame('stock','ordinary')),r=await page.evaluate(()=>__qa0330.frame('target','ordinary'));
  check(r,s,'target',false);assert.equal(r.capture.sha,s.capture.sha);
  savePNG('guard-'+angle+'-'+plane+'-stock',s.capture);savePNG('guard-'+angle+'-'+plane+'-four',r.capture);report.guards.push({angle,plane,s,r});save()
 }
 report.complete=report.frames.length===15&&report.guards.length===2&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
