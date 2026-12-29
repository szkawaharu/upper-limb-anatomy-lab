import fs from 'node:fs';import {gunzipSync} from 'node:zlib';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-rig-planes-1000'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const html=original.slice(0,at)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/p53-visible-hook-0430-v077.js','utf8')+'\n' +fs.readFileSync('research/rig-planes-hook-1000-v077.js','utf8')+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});





const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};const report={scope:'Original actual viewer shoulder rig and atlas GH–EL proxy angle across nominal plane0/30/45/90; not measured ISB axes or clinical validation',rows:[],frames:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 await page.evaluate(c=>__qaP53.setup(0,90,c),camera);report.rows=await page.evaluate(()=>__qaRigPlanes.sweep([0,30,45,90]));assert.equal(report.rows.length,4);save();console.log('RIG_SWEEP',JSON.stringify(report.rows.map(p=>({plane:p.plane,neutral:p.neutral,range:p.range,monotonicViolations:p.monotonicViolations,nominalProxy:Object.fromEntries(Object.entries(p.nominal).map(([k,v])=>[k,v.proxyHT])),proxyNominal:Object.fromEntries(Object.entries(p.brackets).map(([k,v])=>[k,v.pose?.nominalElev??null]))}))));
 for(const r of report.rows){
  assert(r.brackets[90].qualified);const p=r.brackets[90].pose;const prep=await page.evaluate(([e,pl,c])=>__qaP53.setup(e,pl,c),[p.nominalElev,r.plane,camera]);
  let max=0;for(const k of ['clavicle','scapula','humerus'])for(let i=0;i<4;i++)max=Math.max(max,Math.abs(prep.bones[k].q[i]-p.bones[k].q[i]));assert(max<1e-4);assert.equal(prep.visible.length,17);
  const shots={};for(const mode of ['none','shoulder','none']){const x=await page.evaluate(m=>__qaP53.capture(m),mode);assert.equal(x.capture.err,0);assert.deepEqual(x.bones,prep.bones);assert.deepEqual(x.camera,prep.camera);const tag=mode==='none'&&shots.none?'restore':mode;const b=Buffer.from(x.capture.png.split(',')[1],'base64');fs.writeFileSync(path.join(OUT,'plane'+r.plane+'-'+tag+'.png'),b);delete x.capture.png;shots[tag]=x}
  assert.equal(shots.none.capture.sha,shots.restore.capture.sha);report.frames.push({plane:r.plane,proxyNominal:p.nominalElev,proxyHT:p.proxyHT,prep,orientationMaxComponentError:max,shots});save()
 }
 report.complete=report.rows.length===4&&report.frames.length===4&&report.errors.length===0;save();assert(report.complete);await ctx.close()
}finally{save();if(browser)await browser.close();server.close()}
