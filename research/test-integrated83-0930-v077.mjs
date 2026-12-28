import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-integrated83-0930'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const qualityHook=fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+`
window.__qa83.backend=function(){return {version:gl.getParameter(gl.VERSION),rendererBackend:v73Renderer?.backend,reason:v73Renderer?.reason||null,backendControl:$('v73Backend').value,glError:gl.getError()}};
window.__qa83.drawStats=function(){let g=0,c=0,rejected=0;const renderer=v73Renderer;if(!renderer)throw Error('renderer unavailable');
 const draw=renderer.draw, cpu=renderer.cpuGeometry;
 renderer.draw=function(...a){const r=draw.apply(this,a);g+=r?1:0;rejected+=r?0:1;return r};
 renderer.cpuGeometry=function(...a){c++;return cpu.apply(this,a)};
 try{gl.finish();render();gl.finish()}finally{renderer.draw=draw;renderer.cpuGeometry=cpu}
 return {gpu:g,cpu:c,rejected};
};
`;
const inject=(h,hook)=>{const a=h.lastIndexOf('})();');return h.slice(0,a)+hook+'\n'+h.slice(a)};
const html1=inject(original,qualityHook+'\n'+fs.readFileSync('research/integrated83-hook-0930-v077.js','utf8'));
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html1)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Exact ordinary WebKit1 same-body upper-trapezius plus latissimus at selected 83° endpoint, 17 atlas muscles both arms, original pinned bones and all source arrays checked. Research only, no release.',rows:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 



 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.proof=await page.evaluate(()=>__qa94.load());save();
 for(const yaw of [225,315]){
  for(const mode of ['stock','latCPU','upper','lat','both','stock']){
   const label=yaw+'-'+mode+'-'+report.rows.length;
   await page.evaluate(([m,y])=>__qa94.set(m,y),[mode,yaw]);
   const capture=await page.evaluate(()=>__qa83.capture()),st=await page.evaluate(()=>__qa94.status());
   const file=label+'.png';fs.writeFileSync(path.join(OUT,file),Buffer.from(capture.png.split(',')[1],'base64'));delete capture.png;
   assert(st.angle===83&&st.plane===90&&st.side==='left'&&st.visible.length===17&&st.torso===79&&st.head===22&&st.neck===6&&capture.err===0&&st.glError===0);
   const ids=Object.keys(st.drawn);assert.equal(ids.includes('v59TrapUpper'),['upper','both'].includes(mode));assert.equal(ids.includes('v59Lat'),['latCPU','lat','both'].includes(mode));
   const highlighted=await Promise.all([]); // sequential real renders below, keep all muscles visible.
   for(const id of ['v59TrapUpper','v59Lat']){
    await page.evaluate(([m,y,k])=>__qa94.set(m,y,k),[mode,yaw,id]);const x=await page.evaluate(()=>__qa83.capture());const hf=label+'-'+id+'.png';fs.writeFileSync(path.join(OUT,hf),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;highlighted.push({id,file:hf,sha:x.sha,err:x.err});assert.equal(x.err,0)
   }
   report.rows.push({yaw,mode,file,st,capture,highlighted});save();console.log('INTEGRATED',yaw,mode,capture.sha,st.drawn);
  }
  const rows=report.rows.filter(x=>x.yaw===yaw&&x.mode==='stock');assert.equal(rows[0].capture.sha,rows[1].capture.sha);assert.deepEqual(rows[0].highlighted.map(x=>x.sha),rows[1].highlighted.map(x=>x.sha));
 }
 report.complete=report.rows.length===12&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}

