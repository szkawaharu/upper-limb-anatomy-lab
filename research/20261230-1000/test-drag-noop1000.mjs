import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
import {buildNoopCandidate} from './drag-noop-candidate1000.mjs';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-drag-noop-1000'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const candidate=buildNoopCandidate();
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js','research/shoulder-candidate-observer-1500.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+`
const qaNoop={renders:0,updates:0};
const qaNoopRender0=render,qaNoopUpdate0=update;
render=function(...a){qaNoop.renders++;return qaNoopRender0.apply(this,a)};
update=function(...a){qaNoop.updates++;return qaNoopUpdate0.apply(this,a)};
window.__qaNoop={reset(){qaNoop.renders=qaNoop.updates=0},meta(){return {...qaNoop,dirty,v572Pending,moving:v572Moving,direct:!!directDrag,requested:+$('elev').value,actual:settings.elev,plane:+$('plane').value,events:qaCapEvents.length,pose:v56ReadPose(),camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},visible:__labDeepMuscles().visible.length,glError:gl.getError()}}};
`;
const inject=h=>{const ix=h.lastIndexOf('})();');assert(ix>0);return h.slice(0,ix)+hook+'\n'+h.slice(ix)};
const webpages={base:inject(candidate.base),candidate:inject(candidate.html)};
const atlasExpected=new Map();for(const m of candidate.base.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(webpages[u.searchParams.get('mode')])}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(candidate.engine)}const f=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const configs=[{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const report={scope:"Actual trusted touch no-op event render suppression. Original gain/framing candidate versus one-line optimization. No geometry or clinical/device approval.",manifest:candidate.manifest,rows:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs)for(const mode of ['base','candidate']){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page);
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa.html?mode='+mode,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const before=await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);assert(!before.auto&&!before.protect);
  const p=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));assert(p);
  const send=(type,x,y)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'?[]:[{x,y,id:1,radiusX:2,radiusY:2,force:1}]});
  const settle=async()=>{await page.waitForFunction(()=>{let q=__qaNoop.meta();return !q.dirty&&!q.v572Pending},{},{timeout:120000});await page.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r))))};
  await settle();await page.evaluate(()=>__qaCap.reset());await send('touchStart',p.x,p.y);const pressed=await page.evaluate(()=>__qaCap.pressed());assert.equal(pressed.field,'elev');assert.equal(pressed.side,'right');
  await send('touchMove',p.x,p.y-5);await settle();const warm=await page.evaluate(()=>__qaNoop.meta());assert(warm.moving&&warm.direct&&warm.requested===0&&warm.actual===0);
  await page.evaluate(()=>__qaNoop.reset());const counts=[],start=Date.now();for(const dy of [-4,4,-5,5,-3]){await send('touchMove',p.x,p.y-dy);await settle();counts.push(await page.evaluate(()=>__qaNoop.meta()))}
  const noopMs=Date.now()-start,noOp=counts.at(-1);assert(noOp.direct&&noOp.moving&&noOp.requested===0&&noOp.actual===0&&noOp.updates===0);assert(noOp.events-warm.events===5);
  if(mode==='base')assert(noOp.renders>=4);else assert.equal(noOp.renders,0);
  for(const dy of [20,40,60,80])await send('touchMove',p.x,p.y-dy);
  await send('touchEnd',p.x,p.y-80);await settle();
  const after=await page.evaluate(()=>__qaNoop.meta()),trace=await page.evaluate(()=>__qaCap.trace()),png=await page.evaluate(()=>__qa83.capture());const tag=cfg.profile.replaceAll(' ','-')+'-'+mode;fs.writeFileSync(path.join(OUT,tag+'.png'),Buffer.from(png.png.split(',')[1],'base64'));delete png.png;
  assert(after.actual===after.requested&&after.actual===p.prediction[0]&&after.plane===p.prediction[1]);assert(after.visible===17&&!after.moving&&!after.direct&&!after.glError);assert.deepEqual(before.camera,after.camera);assert(trace.events.some(e=>e.event==='pointerup'&&e.trusted&&e.type==='touch'));assert(png.err===0);
  report.rows.push({profile:cfg.profile,mode,before,p,warm,counts,noOp,noopMs,after,trace,png});save();console.log('NOOP1000',cfg.profile,mode,noOp.renders,noopMs,after.actual,png.sha);await ctx.close()
 }
 report.comparisons=[];for(const cfg of configs){const a=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='base'),b=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='candidate');assert.deepEqual(a.after.pose,b.after.pose);assert.deepEqual(a.after.camera,b.after.camera);assert.equal(a.png.sha,b.png.sha);report.comparisons.push({profile:cfg.profile,baseNoopRenders:a.noOp.renders,candidateNoopRenders:b.noOp.renders,baseNoopMs:a.noopMs,candidateNoopMs:b.noopMs,poseExact:true,cameraExact:true,canvasExact:true})}
 report.complete=report.rows.length===4&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
