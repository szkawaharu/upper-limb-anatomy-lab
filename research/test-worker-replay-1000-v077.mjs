import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,webkit,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-worker-replay-1000'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=(original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n'+fs.readFileSync('research/worker-replay-hook-1000-v077.js','utf8')+'\n'+original.slice(at)).replace('<head>','<head><script>'+fs.readFileSync('research/worker-gl-capture-1000-v077.js','utf8')+'</script>');
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__worker-capability.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end('<!doctype html><title>Worker capability</title>')}if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});





const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};
const report={scope:'Dedicated worker replay of actual ordinary full-body GL1 commands and resources, identical reference pose. Research only. No rendering latency or physical device acceptance yet.',profiles:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
const configs=[{name:'Chromium',engine:chromium,device:'iPhone 13',args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']},{name:'WebKit',engine:webkit,device:'iPhone 13'}];
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const base='http://127.0.0.1:'+server.address().port;
 for(const cfg of configs){
  browser=await cfg.engine.launch({headless:true,...(cfg.args?{args:cfg.args}:{})});
  const ctx=await browser.newContext(devices[cfg.device]),page=await ctx.newPage();const row={engine:cfg.name,device:cfg.device,frames:[],errors:[]};report.profiles.push(row);save();
  page.on('pageerror',e=>{row.errors.push(String(e));console.error('PAGEERROR',cfg.name,String(e))});
  await page.goto(base+'/__worker-capability.html',{waitUntil:'domcontentloaded'});const cap=await page.evaluate(()=>new Promise(resolve=>{if(typeof Worker==='undefined'||typeof OffscreenCanvas==='undefined'){resolve({ok:true,capable:false,error:'Worker or OffscreenCanvas unavailable'});return}const w=new Worker('/research/worker-replay-1000-v077.js'),t=setTimeout(()=>{w.terminate();resolve({capable:false,error:'capability timeout'})},30000);w.onmessage=e=>{clearTimeout(t);w.terminate();resolve(e.data)};w.onerror=e=>{clearTimeout(t);w.terminate();resolve({capable:false,error:String(e.message)})};w.postMessage({type:'capability',id:1})}));row.capability=cap;console.log('WORKER_CAPABILITY',cfg.name,JSON.stringify(cap));save();
  if(!cap.capable){await ctx.close();await browser.close();browser=null;continue}
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){row.errors.push(String(e));await route.abort()}});
  await page.goto(base+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6&&window.__qaWorkerTest,{},{timeout:120000});
  for(const q of [{tag:'neutral-high',e:0,p:53,m:false,t:false},{tag:'moving47',e:47,p:53,m:true,t:false},{tag:'101-high',e:101,p:53,m:false,t:false},{tag:'101-transparent',e:101,p:53,m:true,t:true}]){
   let x;try{x=await page.evaluate(([q,c])=>__qaWorkerTest.compare(q.e,q.p,c,q.m,q.t),[q,camera])}catch(e){row.errors.push(String(e));console.log('WORKER_FRAME_ERROR',cfg.name,q.tag,String(e));save();break}assert.equal(x.meta.visible.length,17);assert(x.frame.drawElements>0);assert.equal(x.original.samples,x.worker.samples);assert.equal(x.original.depth,x.worker.depth);
   for(const k of ['mainPng','workerPng']){let b=Buffer.from(x[k].split(',')[1],'base64');const name=cfg.name+'-'+q.tag+'-'+k+'.png';fs.writeFileSync(path.join(OUT,name),b);x[k]={file:name,sha:H(b)}}
   row.frames.push({tag:q.tag,...x});console.log('WORKER_REPLAY',cfg.name,q.tag,JSON.stringify({snapshot:x.snapshot,frame:x.frame,rawDifference:x.rawDifference,displayDifference:x.displayDifference,original:x.original,worker:x.worker}));save();
  }
  await ctx.close();await browser.close();browser=null
 }
 report.complete=report.profiles.length===configs.length&&report.profiles.every(p=>p.errors.length===0&&(!p.capability.capable||p.frames.length===4));report.exact=report.profiles.map(p=>({engine:p.engine,capable:p.capability.capable,frames:p.frames.length,rawExact:p.frames.filter(x=>x.rawDifference.changedPixels===0).length,displayExact:p.frames.filter(x=>x.displayDifference.changedPixels===0).length}));save();console.log('WORKER_RESULT',JSON.stringify({complete:report.complete,exact:report.exact}));assert(report.complete);assert(report.profiles.some(p=>p.capability.capable&&p.frames.length===4))
}finally{save();if(browser)await browser.close();server.close()}
