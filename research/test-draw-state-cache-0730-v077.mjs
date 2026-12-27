import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-draw-state-cache-0730'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const original=b.toString(),at=original.lastIndexOf('})();');assert(at>0);
let hook=fs.readFileSync('research/precise-three-browser-hook-0630-v077.js','utf8');
const track=`const qa63BufferData=gl.bufferData.bind(gl),qa63Uploads=new WeakMap();let qa63Record=false;
gl.bufferData=function(target,data,...args){if(qa63Record&&ArrayBuffer.isView(data)){const binding=gl.getParameter(target===gl.ARRAY_BUFFER?gl.ARRAY_BUFFER_BINDING:gl.ELEMENT_ARRAY_BUFFER_BINDING);if(binding)qa63Uploads.set(binding,new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice())}return qa63BufferData(target,data,...args)};
const qa63BaseImpl=qa63BaseGeometry,qa63FastImpl=qa63FastGeometry;
qa63BaseGeometry=function(d){qa63Record=true;try{return qa63BaseImpl(d)}finally{qa63Record=false}};
qa63FastGeometry=function(d){qa63Record=true;try{return qa63FastImpl(d)}finally{qa63Record=false}};
`;
const oldRead='gl.getBufferSubData(target,0,x);';assert(hook.includes(oldRead));
hook=hook.replace(oldRead,"if(typeof gl.getBufferSubData==='function')gl.getBufferSubData(target,0,x);else{const bytes=qa63Uploads.get(buffer);if(!bytes||bytes.length!==x.length)throw Error('upload witness missing');x.set(bytes)}");
hook=hook.replace("v56ChooseSide('left');$('v56Both').checked=true;","v56ChooseSide('left');$('v56Both').checked=true;$('v56Back').checked=true;for(const s of V60_ALL)$(s.id).checked=true;");
hook+=track+'\n'+fs.readFileSync('research/stock-browser-hook-0630-v077.js','utf8')+'\n'+fs.readFileSync('research/draw-state-cache-0730-v077.js','utf8');
const html=original.slice(0,at)+hook+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Original normal WebKit1 app exact redundant GL uniform/state submission experiment. All ordinary stock body geometry, default antialias, no precision chart or physical device claim.',rows:[],motion:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa63?.state()?.torso===79,{},{timeout:120000});try{await ready()}catch(e){report.startupRetry=String(e);save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.ready=await page.evaluate(()=>__qa73draw.status());assert(!report.ready.software);report.readyState=await page.evaluate(()=>__qa63.state());console.log('READY',report.ready,report.readyState);
 const config=async args=>{await page.evaluate(a=>__qa73draw.config(...a),args);await page.waitForTimeout(300)};
 async function capture(mode,label,saveImage=false){
  await page.evaluate(m=>__qa73draw.mode(m),mode);const x=await page.evaluate(()=>__qa73draw.capture());
  if(saveImage){const f=label+'-'+mode+'.png';fs.writeFileSync(path.join(OUT,f),Buffer.from(x.png.split(',')[1],'base64'));x.file=f}delete x.png;return x;
 }
 const cases=[[0,225,0,'opaque',true,true],[45,315,0,'opaque',true,true],[90,225,0,'opaque',true,true],[180,315,0,'opaque',true,true],[90,270,25,'opaque',true,true],[90,225,0,'translucent',true,true],[90,225,0,'opaque',false,true],[90,225,0,'opaque',true,false]];
 for(let n=0;n<cases.length;n++){
  await config(cases[n]);const base=await capture('off','case'+n,true),count=await capture('count','case'+n),cand=await capture('cache','case'+n,true);
  const same=(a,b)=>a.sha===b.sha&&a.w===b.w&&a.h===b.h&&a.err===0&&b.err===0;
  const pixelExact=same(base,count)&&same(base,cand);
  const skips=Object.values(cand.row?.skipped||{}).reduce((x,y)=>x+y,0),submitted=Object.values(cand.row?.submitted||{}).reduce((x,y)=>x+y,0),original=Object.values(count.row?.submitted||{}).reduce((x,y)=>x+y,0);
  report.rows.push({case:cases[n],base,count,cand,pixelExact,skips,submitted,original});save();console.log('STATIC',n,pixelExact,original,submitted,skips,base.finish,cand.finish);
  assert(pixelExact&&skips>0&&original===submitted+skips);
 }
 // Repeat ABBA direct steady frame timing without changing the user's quality/DPR.
 await config([90,225,0,'opaque',true,true]);report.timing=[];
 for(const mode of ['off','cache','cache','off','cache','off','off','cache']){
  const x=await capture(mode,'timing');report.timing.push({mode,...x});save();assert.equal(x.sha,report.rows[2].base.sha);assert.equal(x.err,0);
 }
 // Real trusted range inputs on the ordinary app. End frame/pose must match.
 if(await page.locator('#edgeMenuButton').isVisible())await page.locator('#edgeMenuButton').tap();
 const details=page.locator('details.control-fold').filter({has:page.locator('summary').getByText('肩・肘・前腕',{exact:true})});if(await details.count()===1&&!(await details.evaluate(d=>d.open)))await page.getByText('肩・肘・前腕',{exact:true}).tap();
 for(const mode of ['off','cache','cache','off']){
  await config([88,225,0,'opaque',true,true]);await page.evaluate(m=>{__qa73draw.mode(m);document.getElementById('elev').step='1'},mode);await page.locator('#elev').focus();
  const start=Date.now(),states=[];for(const [key,e] of [['ArrowRight',89],['ArrowRight',90],['ArrowLeft',89],['ArrowLeft',88]]){await page.locator('#elev').press(key);await page.waitForFunction(e=>__qa73draw.status().pose===e&&__qa73draw.status().requested===e,e,{timeout:60000});states.push(await page.evaluate(()=>__qa73draw.status()))}
  const elapsed=Date.now()-start;await page.waitForTimeout(300);const records=await page.evaluate(()=>__qa73draw.records());const final=await page.evaluate(()=>__qa73draw.capture());delete final.png;
  report.motion.push({mode,elapsed,states,final,records});save();console.log('TRUSTED',mode,elapsed,states.map(x=>x.pose),final.sha);
  assert(final.err===0&&states.map(s=>s.pose).join(',')==='89,90,89,88'&&!final.auto);
 }
 report.complete=report.rows.length===8&&report.rows.every(x=>x.pixelExact)&&report.motion.every(x=>x.final.sha===report.motion[0].final.sha)&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
