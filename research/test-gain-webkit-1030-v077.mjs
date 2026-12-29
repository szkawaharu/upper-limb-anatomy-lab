import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-gain-webkit-1030'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();let changed=original.replace('const normal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),mag=Math.hypot(dx,dy);','const fullNormal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),normal=Math.min(160,fullNormal),mag=Math.hypot(dx,dy);').replace('return {stroke:normal,min:120};','return {stroke:normal,min:120,gainLimited:fullNormal>160};').replace('return {stroke,min:Math.min(120,stroke)};','return {stroke,min:Math.min(120,stroke),gainLimited:Math.min(fullNormal,Math.max(floor,available-12))>160+1e-9};').replace('strokePixels:g.stroke,minStrokePixels:g.min});','strokePixels:g.stroke,minStrokePixels:g.min,gainLimited:g.gainLimited});');assert.notEqual(changed,original);original=changed;const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/gain-guard-hook-0930-v077.js','utf8')+'\n'+original.slice(at);
const enginePath='joint-drag-v077-edge.js';assert.equal(G(fs.readFileSync(enginePath)),'44ab2e2bc2fe3647b300d36c547249f6393bb882');const researchEngine=fs.readFileSync('research/joint-drag-gain-guard-0930-v077.js');
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(researchEngine)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const configs=[
{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const close={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,-1.7834504135985016,-.37325138310752354],zoom:7.02};
const report={scope:'Research-only cap160 with conditional per-axis no-worse discrete gain redistribution, actual original 17-muscle WebGL1 model, camera on Linux WebKit with trusted mouse-pointer input (not touch), plus actual-kinematic numerical matrix; no physical iOS claim',profiles:[],errors:[],complete:false,releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});
 for(const cfg of configs){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage();
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);
  const matrix=await page.evaluate(()=>__qaCap.matrix());const tag=cfg.profile.replaceAll(' ','-');
  fs.writeFileSync(path.join(OUT,tag+'-matrix.json'),JSON.stringify(matrix,null,2));
  const row={profile:cfg.profile,matrix:{count:matrix.count,fail:matrix.fail.length,edgeUnchanged:matrix.edgeUnchanged,capChanged:matrix.capChanged,rect:matrix.rect,file:tag+'-matrix.json',sha:H(fs.readFileSync(path.join(OUT,tag+'-matrix.json')))},touch:[]};
  report.profiles.push(row);save();console.log('CAP_MATRIX',cfg.profile,JSON.stringify(row.matrix));
  const send=async(type,x,y)=>{if(type==='touchStart'){await page.mouse.move(x,y);await page.mouse.down()}else if(type==='touchMove'){await page.mouse.move(x,y)}else await page.mouse.up()};
  const scenarios=[
   {id:'small-return',side:'right',elev:47,plane:53,dx:0,dy:-16,round:true},
   {id:'diagonal-left',side:'left',elev:0,plane:0,dx:-48,dy:-64},
   {id:'diagonal-right',side:'right',elev:0,plane:0,dx:48,dy:-64},
   {id:'edge40',side:'left',elev:0,plane:90,dx:0,dy:-40,edgeTarget:40,camera:close},
   {id:'edge80',side:'left',elev:0,plane:90,dx:0,dy:-80,edgeTarget:80,camera:close},
   {id:'reverse160',side:'right',elev:180,plane:55,dx:0,dy:160}];
  for(const s of scenarios){
   const before=await page.evaluate(({s,c})=>__qaCap.setup(s,c),{s,c:s.camera||cfg.camera});
   const p=await page.evaluate(s=>__qaCap.pick(s.dx,s.dy,s.side,s.edgeTarget??null),s);
   if(!p){row.touch.push({scenario:s.id,reachable:false,before});save();console.log('CAP_TOUCH_UNREACHABLE',cfg.profile,s.id);continue}
   await page.evaluate(()=>__qaCap.reset());await send('touchStart',p.x,p.y);const pressed=await page.evaluate(()=>__qaCap.pressed());
   let seq=s.round?[.5,1,.5,0]:[.25,.5,.75,1];for(const t of seq)await send('touchMove',p.x+s.dx*t,p.y+s.dy*t);await send('touchEnd',p.x+s.dx*seq.at(-1),p.y+s.dy*seq.at(-1));
   const after=await page.evaluate(()=>__qaCap.meta()),trace=await page.evaluate(()=>__qaCap.trace());const actualRenderTrace=await page.evaluate(()=>__qa83.status().last);
   const png=await page.evaluate(()=>__qa83.capture());fs.writeFileSync(path.join(OUT,tag+'-'+s.id+'.png'),Buffer.from(png.png.split(',')[1],'base64'));delete png.png;
   const exact=s.round?after.pose.elev===s.elev&&after.pose.plane===s.plane:after.pose.elev===p.prediction[0]&&after.pose.plane===p.prediction[1];
   const checks={picker:pressed.field==='elev'&&pressed.side===s.side,actual:after.actual===after.requested&&after.actual===after.pose.elev,exact,camera:JSON.stringify(before.camera)===JSON.stringify(after.camera)&&!after.auto&&!after.protect,trustedPointer:trace.events.some(x=>x.event==='pointerup'&&x.trusted&&x.type==='mouse'),visible:after.visible===17&&png.visible.length===17,smallMotion:s.round?trace.locks.some(x=>x.requested[0]!==s.elev):true,edge:s.edgeTarget!==undefined?after.actual===180&&p.stroke===p.oldStroke:true,gl:png.err===0&&after.glError===0};
   row.touch.push({scenario:s.id,reachable:true,before,after,p,pressed,trace,checks,png,actualRenderTrace});save();console.log('CAP_TOUCH',cfg.profile,s.id,JSON.stringify({before:before.pose,after:after.pose,prediction:p.prediction,stroke:p.stroke,oldStroke:p.oldStroke,checks}))
  }await ctx.close()
 }
 report.complete=report.profiles.length===2&&report.errors.length===0;report.numericGood=report.profiles.every(x=>x.matrix.fail===0);report.touchGood=report.profiles.every(x=>x.touch.every(t=>t.reachable&&Object.values(t.checks).every(Boolean)));save();assert(report.complete&&report.numericGood&&report.touchGood)
}finally{save();if(browser)await browser.close();server.close()}
