import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-mesh-pack-0830'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const original=b.toString(),at=original.lastIndexOf('})();');assert(at>0);
const hook=fs.readFileSync('research/mesh-pack-0830-v077.js','utf8');const html=original.slice(0,at)+hook+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Real ordinary WebKit stock model, CPU mesh exact double accumulation + direct typed array packing. Same app path; no chart or physical phone claim.',rows:[],motion:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});

 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});try{await ready()}catch(e){report.startupRetry=String(e);save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.ready=await page.evaluate(()=>__qa83.status());assert(!report.ready.software);console.log('READY',report.ready);
 const cases=[[0,225,0,0,0,'opaque',true,true],[90,315,45,-30,0,'opaque',true,true],[180,270,60,30,25,'translucent',true,true]];
 async function capture(mode,i,args){
   await page.evaluate(([m,a])=>{__qa83.mode(m);__qa83.config(a[0]===0?25:0,225,0,0,0);__qa83.mode(m);__qa83.config(...a)},[mode,args]);
   const x=await page.evaluate(()=>__qa83.capture());const f='case'+i+'-'+mode+'.png';fs.writeFileSync(path.join(OUT,f),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;x.file=f;return x;
 }
 for(let i=0;i<cases.length;i++){
   const a=await capture('base',i,cases[i]),b=await capture('verify',i,cases[i]),c=await capture('fast',i,cases[i]);
   const pixelExact=a.sha===b.sha&&a.sha===c.sha&&a.w===b.w&&a.h===b.h&&a.err===0&&b.err===0&&c.err===0;
   report.rows.push({case:cases[i],base:a,verify:b,fast:c,pixelExact});save();console.log('STATIC',i,pixelExact,b.totals,c.totals);
   assert(pixelExact&&b.totals.verifiedMesh>0&&b.totals.verifiedGpu>0&&b.totals.verifyBytes>0&&c.pose===cases[i][0]&&c.neck===cases[i][4]&&c.visible.length===17&&c.torso===79);
 }
 if(await page.locator('#edgeMenuButton').isVisible())await page.locator('#edgeMenuButton').tap();
 const details=page.locator('details.control-fold').filter({has:page.locator('summary').getByText('肩・肘・前腕',{exact:true})});if(await details.count()===1&&!(await details.evaluate(d=>d.open)))await page.getByText('肩・肘・前腕',{exact:true}).tap();
 for(const mode of ['base','fast','fast','base']){
  await page.evaluate(m=>{__qa83.mode(m);__qa83.config(88,225,0,0,0);document.getElementById('elev').step='1';__qa83.mode(m)},mode);await page.locator('#elev').focus();
  const start=Date.now(),states=[];
  for(const [key,e] of [['ArrowRight',89],['ArrowRight',90],['ArrowLeft',89],['ArrowLeft',88]]){
    await page.locator('#elev').press(key);await page.waitForFunction(e=>{const s=__qa83.status();return s.pose===e&&s.requested===e&&s.last?.angle===e},e,{timeout:60000});states.push(await page.evaluate(()=>__qa83.status()));
  }
  const elapsed=Date.now()-start;await page.waitForTimeout(250);const final=await page.evaluate(()=>__qa83.capture());delete final.png;
  report.motion.push({mode,elapsed,states,final});save();console.log('TRUSTED',mode,elapsed,states.map(x=>x.pose),final.sha,final.totals);
  assert(final.err===0&&states.map(s=>s.pose).join(',')==='89,90,89,88'&&!final.auto&&final.totals.meshCalls>0&&final.totals.gpuCalls>0);
 }
 report.complete=report.rows.length===3&&report.rows.every(x=>x.pixelExact)&&report.motion.length===4&&report.motion.every(x=>x.final.sha===report.motion[0].final.sha)&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}

