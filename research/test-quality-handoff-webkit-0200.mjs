import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-quality-handoff-webkit-0200'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
import {materializeShoulderCandidate} from './shoulder-control-candidate-1500.mjs';
import {buildQualityCandidate} from './shoulder-quality-handoff-0130.mjs';
const candidate=materializeShoulderCandidate(OUT),quality=buildQualityCandidate(),original=candidate.html;
const hooks=fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/gain-guard-hook-0930-v077.js','utf8')+'\n'+fs.readFileSync('research/shoulder-candidate-observer-1500.js','utf8')+'\n'+fs.readFileSync('research/quality-handoff-observer-0130.js','utf8');
const hook=h=>{const at=h.lastIndexOf('})();');assert(at>0);return h.slice(0,at)+hooks+'\n'+h.slice(at)};
const htmlGuarded=hook(original),html=hook(quality.html),researchEngine=candidate.engine;
fs.writeFileSync(path.join(OUT,'quality-manifest.json'),JSON.stringify(quality.manifest,null,2));
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(u.searchParams.get('variant')==='base'?htmlGuarded:html)}
if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(researchEngine)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});


const configs=[
{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const report={scope:'Research-only actual WebKit trusted mouse pointer, iPhone-sized profile: two 80px consecutive trusted mouse pointer drags on ordinary WebKit mobile-sized layout (not physical iOS touch), 120ms requested gap, baseline versus deferred auto quality handoff; final high-resolution raw pixels, actual intermediate framebuffer sizes and explicit mode tests. Software GPU timings only. No physical-device or product claim.',rows:[],errors:[],complete:false,releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});
 for(const cfg of configs.slice(0,1))for(const variant of ['base','hold']){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),tag=cfg.profile.replaceAll(' ','-')+'-'+variant;
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html?variant='+variant,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const send=async(type,x,y)=>{if(type==='touchStart'){await page.mouse.move(x,y);await page.mouse.down()}else if(type==='touchMove'){await page.mouse.move(x,y)}else if(type==='touchEnd'){await page.mouse.up()}};
  const row={profile:cfg.profile,variant,trials:[]};report.rows.push(row);
  // Prepare second pick at the exact first predicted pose, without a page evaluation
  // in the measured inter-gesture gap. Same camera and actual trusted touch points.
  await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);
  const p1=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));assert(p1);
  await page.evaluate(({c,p})=>__qaCap.setup({side:'right',elev:p.prediction[0],plane:p.prediction[1]},c),{c:cfg.camera,p:p1});
  const p2=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));assert(p2);
  for(const [name,fence]of [['natural',false]]){
   await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);
   // Establish initial high-quality draw before tracing; not part of measured trial.
   await page.evaluate(()=>__qaQualityHandoff.setMode('auto'));await page.waitForTimeout(450);
   await page.evaluate(()=>__qa83.capture());
   const before=await page.evaluate(()=>__qaGuard.meta());assert(!before.auto&&!before.protect);
   await page.evaluate(f=>{__qaGuard.reset();__qaQualityHandoff.start(f)},fence);
   const begin=performance.now();const swipes=[];
   for(const [i,p] of [p1,p2].entries()){
    const st=performance.now();await send('touchStart',p.x,p.y);
    for(let j=1;j<=8;j++){await send('touchMove',p.x,p.y-80*j/8);await new Promise(r=>setTimeout(r,16))}
    await send('touchEnd',p.x,p.y-80);swipes.push({i,wall:performance.now()-st,at:performance.now()-begin});
    if(i===0)await new Promise(r=>setTimeout(r,120));
   }
   const released=performance.now();
   await page.waitForFunction(()=>{const a=__qaGuard.meta(),q=__qaQualityHandoff.state(),last=__qaQualityHandoff.last();return a.actual===a.requested&&!a.moving&&q.scale===q.high&&last&&last.angle===a.actual&&!last.moving&&last.scale===q.high},{},{timeout:120000});
   const settled=performance.now(),paint=await page.evaluate(()=>__qaQualityHandoff.stop()),after=await page.evaluate(()=>__qaGuard.meta()),qualityState=await page.evaluate(()=>__qaQualityHandoff.state()),trace=await page.evaluate(()=>__qaCap.trace()),png=await page.evaluate(()=>__qa83.capture());
   fs.writeFileSync(path.join(OUT,tag+'-'+name+'.png'),Buffer.from(png.png.split(',')[1],'base64'));delete png.png;
   const ups=paint.events.filter(e=>e.kind==='pointerup'),downs=paint.events.filter(e=>e.kind==='pointerdown');assert.equal(ups.length,2);assert.equal(downs.length,2);
   const between=paint.frames.filter(f=>f.started>=ups[0].time&&f.started<downs[1].time);
   const trial={name,fence,p1,p2,swipes,before,after,qualityState,trace,png,paint,between,betweenHigh:between.filter(f=>f.scale===qualityState.high).length,pointerGapMs:downs[1].time-ups[0].time,totalInputWall:released-begin,settleWall:settled-released,checks:{final:after.actual===p2.prediction[0]&&after.pose.plane===p2.prediction[1],exactRequested:after.actual===after.requested,defaultOff:!after.auto&&!after.protect,visible:png.visible.length===17,gl:png.err===0,real:ups.every(x=>x.type==='mouse'),renderedFinal:paint.frames.at(-1).angle===after.actual&&paint.frames.at(-1).scale===qualityState.high}};
   row.trials.push(trial);save();console.log('QUALITY_HANDOFF0130',JSON.stringify({profile:cfg.profile,variant,name,after:after.actual,betweenHigh:trial.betweenHigh,pointerGapMs:trial.pointerGapMs,settle:trial.settleWall,checks:trial.checks,hash:png.sha}));
  }
  // Explicit quality selection must bypass the deferred auto policy.
  row.explicitModes=await page.evaluate(()=>{const high=__qaQualityHandoff.setMode('high'),light=__qaQualityHandoff.setMode('light');__qaQualityHandoff.setMode('auto');return {high,light}});
  assert.equal(row.explicitModes.high.scale,Math.min(Math.max(devices[cfg.profile].deviceScaleFactor,.5),2));
  assert.equal(row.explicitModes.light.scale,Math.min(row.explicitModes.high.scale,1));
  save();await ctx.close();
 }
 report.comparisons=[];for(const c of configs.slice(0,1)){const b=report.rows.find(r=>r.profile===c.profile&&r.variant==='base'),v=report.rows.find(r=>r.profile===c.profile&&r.variant==='hold');for(const t of v.trials){const o=b.trials.find(x=>x.name===t.name);report.comparisons.push({profile:c.profile,mode:t.name,pose:JSON.stringify(o.after.pose)===JSON.stringify(t.after.pose),camera:JSON.stringify(o.after.camera)===JSON.stringify(t.after.camera),pixels:o.png.sha===t.png.sha,baseBetweenHigh:o.betweenHigh,holdBetweenHigh:t.betweenHigh,baseGap:o.pointerGapMs,holdGap:t.pointerGapMs})}}
 report.complete=report.rows.length===2&&report.rows.every(r=>r.trials.length===1)&&report.errors.length===0;report.allChecks=report.rows.every(r=>r.trials.every(t=>Object.values(t.checks).every(Boolean)))&&report.comparisons.every(t=>t.pose&&t.camera&&t.pixels);save();assert(report.complete&&report.allChecks)
}finally{save();if(browser)await browser.close();server.close()}
