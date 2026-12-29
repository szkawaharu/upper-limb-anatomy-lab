import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-paint-cadence-0100'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
import {materializeShoulderCandidate} from './shoulder-control-candidate-1500.mjs';
const candidate=materializeShoulderCandidate(OUT);let original=candidate.html;const at=original.lastIndexOf('})();');assert(at>0);
const htmlGuarded=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/gain-guard-hook-0930-v077.js','utf8')+'\n'+fs.readFileSync('research/shoulder-candidate-observer-1500.js','utf8')+'\n'+fs.readFileSync('research/paint-cadence-hook-0100.js','utf8')+'\n'+original.slice(at);
const html=htmlGuarded,researchEngine=candidate.engine;
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(u.searchParams.get('guard')==='1'?htmlGuarded:html)}
if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(researchEngine)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});


const configs=[
{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const report={scope:'Research-only actual Chromium trusted touch with iPhone/iPad-sized profiles: matched 80px trusted touch, sixteen spaced events, natural frame submissions versus explicit gl.finish GPU completion; timings are diagnostic software GPU only. No physical-device or product claim.',rows:[],errors:[],complete:false,releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page),tag=cfg.profile.replaceAll(' ','-');
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html?guard=1',{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const send=(type,x,y)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'?[]:[{x,y,id:1,radiusX:2,radiusY:2,force:1}]});
  const row={profile:cfg.profile,trials:[]};report.rows.push(row);
  for(const [name,count,pause,pipeline,fence]of [['natural',16,16,false,false],['gpu-fence',16,16,false,true]]){
   await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);
   const before=await page.evaluate(()=>__qaGuard.meta()),p=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));assert(p);
   await page.evaluate(f=>{__qaGuard.reset();__qaPaintCadence.start(f)},fence);const begin=performance.now();await send('touchStart',p.x,p.y);const press=await page.evaluate(()=>({pressed:__qaCap.pressed(),meta:__qaGuard.meta()}));assert(press.pressed.field==='elev'&&press.pressed.side==='right');
   const inputStart=await page.evaluate(()=>__qaPaintCadence.mark('inputStart'));const motionBegin=performance.now();if(pipeline){const jobs=[];for(let j=1;j<=count;j++)jobs.push(send('touchMove',p.x,p.y-80*j/count));await Promise.all(jobs)}else for(let j=1;j<=count;j++){await send('touchMove',p.x,p.y-80*j/count);if(pause)await new Promise(r=>setTimeout(r,pause))}
   const motionWall=performance.now()-motionBegin;await send('touchEnd',p.x,p.y-80);const released=performance.now();const inputEnd=await page.evaluate(()=>__qaPaintCadence.mark('inputEnd'));
   await page.waitForFunction(()=>{const m=__qaGuard.meta();const last=__qaPaintCadence.last();return m.actual===m.requested&&!m.moving&&last&&last.angle===m.actual&&!last.moving},{},{timeout:120000});
   const settled=performance.now(),paint=await page.evaluate(()=>__qaPaintCadence.stop()),after=await page.evaluate(()=>__qaGuard.meta()),trace=await page.evaluate(()=>__qaCap.trace()),png=await page.evaluate(()=>__qa83.capture());fs.writeFileSync(path.join(OUT,tag+'-'+name+'.png'),Buffer.from(png.png.split(',')[1],'base64'));delete png.png;
   const t={name,count,pause,pipeline,fence,p,before,after,trace,png,paint,inputStart,inputEnd,motionWall,totalInputWall:released-begin,settleWall:settled-released,checks:{expected:after.actual===p.prediction[0]&&after.pose.plane===p.prediction[1],exactRequested:after.actual===after.requested,defaultOff:!after.auto&&!after.protect,visible:png.visible.length===17,real:trace.events.some(e=>e.event==='pointerup'&&e.trusted&&e.type==='touch'),gl:png.err===0,renderedFinal:paint.frames.at(-1)?.angle===after.actual&&!paint.frames.at(-1)?.moving,finiteTimings:paint.frames.every(x=>x.submitted>=x.started&&(!fence||x.completed>=x.submitted))}};row.trials.push(t);save();console.log('PAINT_CADENCE0100',JSON.stringify({profile:cfg.profile,name,after:after.actual,expected:p.prediction[0],motionWall:t.motionWall,settle:t.settleWall,checks:t.checks,capture:png.sha}));
  }
  const first=row.trials[0];row.exactComparison=row.trials.map(t=>({name:t.name,pose:JSON.stringify(t.after.pose)===JSON.stringify(first.after.pose),camera:JSON.stringify(t.after.camera)===JSON.stringify(first.after.camera),pixels:t.png.sha===first.png.sha}));save();await ctx.close();
 }
 report.complete=report.rows.length===2&&report.rows.every(r=>r.trials.length===2)&&report.errors.length===0;report.allChecks=report.rows.every(r=>r.trials.every(t=>Object.values(t.checks).every(Boolean))&&r.exactComparison.every(t=>t.pose&&t.camera&&t.pixels));save();assert(report.complete&&report.allChecks)
}finally{save();if(browser)await browser.close();server.close()}
