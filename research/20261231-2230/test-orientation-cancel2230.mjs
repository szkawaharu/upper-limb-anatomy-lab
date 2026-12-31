/* Research-only actual trusted shoulder orientation/cancel checks on
 * combined previously checked interaction candidate, landscape profiles.
 * No anatomy/ordinary index changes. Compare clean vs incidental jitter,
 * actual pose and camera, and permit explicit quick fit if tip is clipped. */
import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
import {buildReleaseTailCandidate} from '../20261231-0900/release-tail-candidate0900.mjs';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-orientation-change-2230'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const cand=buildReleaseTailCandidate(),at=cand.html.lastIndexOf('})();');assert(at>0);
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js','research/shoulder-candidate-observer-1500.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
const qa2200Events=[];
for(const k of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture'])document.addEventListener(k,e=>{if(e.target===canvas)qa2200Events.push({type:k,trust:e.isTrusted,pointer:e.pointerType,id:e.pointerId,x:e.clientX,y:e.clientY,held:!!holdCandidate,field:directDrag?.field||null,count:pointers.size})},true);
window.__qa2200={
 setup(p,c){__qaCap.setup(p,c);if(grabMode)$('edgeQuickGrab').click();if(twistMode)setTwistMode(false);clearHold();v572FinishInteraction();render();gl.finish();qa2200Events.length=0;return this.state()},
 state(){return {...__qaGuard.meta(),hold:holdCandidate?{field:holdCandidate.field,start:[...holdCandidate.start]}:null,direct:directDrag?{field:directDrag.field,side:directDrag.side,origin:[...directDrag.origin],last:[...directDrag.last]}:null,pointers:pointers.size,pending:v572Pending,dirty,grab:grabMode,other:{...v56PoseBySide[v56Inactive()]},events:qa2200Events.slice()}},
 pick(dy){const p=__qaCap.pick(0,dy,v56Side);if(!p||v73RouteHead(p.x,p.y).head)return null;return p},
 resetEvents(){qa2200Events.length=0;__qaGuard.reset()},
 clip(){return __qaGuard.clip()}
};
`;
const html=cand.html.slice(0,at)+hook+'\n'+cand.html.slice(at),atlasExpected=new Map();for(const m of cand.html.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(cand.engine)}const p=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!p.startsWith(ROOT+path.sep)||!fs.existsSync(p)||!fs.statSync(p).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(p)]||'application/octet-stream','Content-Length':fs.statSync(p).size});fs.createReadStream(p).pipe(res)});
const configs=[{profile:'iPhone 13 landscape',side:'right',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905},portrait:devices['iPhone 13'].viewport},{profile:'iPad Pro 11 landscape',side:'left',camera:{yaw:-2.4504422698000385,pitch:.1,target:[-.21323231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919},portrait:devices['iPad Pro 11'].viewport}].filter(x=>!process.env.QA_PROFILE||x.profile.includes(process.env.QA_PROFILE));
const report={scope:'actual trusted Chromium resize then touchCancel, pending and active shoulder hold, next stroke; browser-equivalent only, not physical device',manifest:cand.manifest,rows:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,executablePath:process.env.QA_CHROMIUM_PATH||undefined,args:['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs){
 const ctx=await browser.newContext(devices[cfg.profile]);const page=await ctx.newPage(),cdp=await ctx.newCDPSession(page);page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:180000});
 const read=()=>page.evaluate(()=>__qa2200.state()),settle=()=>page.waitForFunction(()=>{const q=__qa2200.state();return !q.dirty&&!q.pending&&!q.moving&&!q.direct&&!q.hold&&!q.pointers},{},{timeout:120000});const send=(type,pts)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:pts});const t=(x,y)=>({x,y,id:1,radiusX:2,radiusY:2,force:1});

 for(const mode of ['pending','active']){
  await page.setViewportSize(devices[cfg.profile].viewport);const base=await page.evaluate(c=>__qa2200.setup({side:c.side,elev:0,plane:0},c.camera),cfg);await settle();assert(!base.auto&&!base.protect&&!base.grab&&base.visible===17);
  const row={profile:cfg.profile,side:cfg.side,mode,base};report.rows.push(row);save();
  let p=await page.evaluate(()=>__qa2200.pick(-80));if(!p){await page.locator('#edgeQuickFit').tap({timeout:120000});await settle();p=await page.evaluate(()=>__qa2200.pick(-80))}
  if(!p){row.blocked='visible shoulder handle not found';save();continue}
  await page.evaluate(()=>__qa2200.resetEvents());await send('touchStart',[t(p.x,p.y)]);
  if(mode==='active'){await page.waitForFunction(()=>__qa2200.state().direct?.field==='elev',{},{timeout:20000});await send('touchMove',[t(p.x,p.y-25)]);}
  const before=await read();row.before=before;save();
  // Resize represents a viewport change, followed by a real browser CDP cancel.
  // Not a claim of the exact event sequence emitted by a physical device.
  await page.setViewportSize(cfg.portrait);
  await send('touchCancel',[]);await settle();const after=await read();row.after=after;save();
  assert(!after.pointers&&!after.direct&&!after.hold&&!after.moving&&!after.pending&&after.actual===after.requested&&after.visible===17&&!after.glError&&!after.auto&&!after.protect);
  assert(same(before.other,after.other));assert(after.events.some(x=>x.type==='pointercancel'&&x.trust&&x.pointer==='touch'),'no trusted cancel');
  // Back to landscape after the resize/cancel, continue without reload.
  await page.setViewportSize(devices[cfg.profile].viewport);await settle();
  const pre=await read();let pp=await page.evaluate(()=>__qa2200.pick(-80));
  if(!pp){await page.locator('#edgeQuickFit').tap({timeout:120000});await settle();pp=await page.evaluate(()=>__qa2200.pick(-80))}
  if(!pp){row.blocked='new visible handle not found';save();continue}
  const fresh=await read();await page.evaluate(()=>__qa2200.resetEvents());await send('touchStart',[t(pp.x,pp.y)]);
  await page.waitForFunction(()=>__qa2200.state().direct?.field==='elev',{},{timeout:20000});
  for(const k of [.25,.5,.75,1])await send('touchMove',[t(pp.x,pp.y-80*k)]);await send('touchEnd',[]);await settle();const end=await read();
  row.next={pre,fresh,end};row.pass=end.actual>fresh.actual&&end.requested===end.actual&&!end.pointers&&!end.hold&&!end.direct&&!end.glError&&same(fresh.other,end.other)&&end.events.some(x=>x.type==='pointerup'&&x.trust);
  save();console.log('ORIENTATION',cfg.profile,mode,'before',before.actual,'cancelled',after.actual,'next',fresh.actual,'->',end.actual,'pass',row.pass);assert(row.pass)
 }
 await ctx.close();
 }
 report.complete=report.rows.length===configs.length*2&&report.rows.every(x=>x.pass)&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
