import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-exact-chart-runtime-0630'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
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
hook+=track+'\n'+fs.readFileSync('research/stock-browser-hook-0630-v077.js','utf8');
const html=original.slice(0,at)+hook+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual normal app WebKit display path with original 17 body muscles (stock-derived test chart, not locally refined precise charts). Test exact CPU mesh reference vs typed arrays with same bytes submitted to WebGL buffers (WebGL2 readback when available) and same rendered framebuffer pixels. iPhone-equivalent browser only, not physical device. No production adoption or release.',rows:[],motion:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa63?.state()?.torso===79,{},{timeout:120000});try{await ready()}catch(e){report.startupRetry=String(e);save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.ready=await page.evaluate(()=>__qa63.state());assert(!report.ready.software);report.bufferWitness=report.ready.webgl2?'GPU readback':'WebGL1 submitted bytes and GL buffer sizes';console.log('READY',report.ready);report.load=await page.evaluate(()=>__qa63.loadStock());save();console.log('STOCK CHART',report.load);
 const poses=[];report.motionOnly=true;report.priorStaticCI=52175764701;report.priorStaticPassCount=7;
 const make=async(mode,e)=>{await page.evaluate(([m,e])=>{__qa63.mode(m);__qa63.pose(e);__qa63.measure(true)},[mode,e]);const t=Date.now(),r=await page.evaluate(()=>__qa63.read());r.wallMs=Date.now()-t;const file=mode+'-'+e+'.png';fs.writeFileSync(path.join(OUT,file),Buffer.from(r.png.split(',')[1],'base64'));r.image=file;delete r.png;r.mode=mode;r.angle=e;r.log=await page.evaluate(()=>__qa63.logs());return r};
 for(const e of poses){const a=await make('base',e);report.rows.push(a);save();console.log('BASE',e,Object.keys(a.rows),a.err,a.glError,a.bones,a.wallMs);assert.equal(a.err,0);assert.equal(a.glError,0);assert.equal(Object.keys(a.rows).length,3);assert.equal(a.state.visible.length,17);assert.equal(a.state.torso,79);assert.equal(a.errors.length,0);
  const f=await make('fast',e);f.bufferWitnessExact=Object.keys(a.rows).every(k=>JSON.stringify(f.rows[k]?.hashes)===JSON.stringify(a.rows[k].hashes)&&JSON.stringify(f.rows[k]?.box)===JSON.stringify(a.rows[k].box));f.pixelExact=a.pixelSHA===f.pixelSHA;report.rows.push(f);save();console.log('FAST',e,f.bufferWitnessExact,f.pixelExact,f.wallMs);assert(f.bufferWitnessExact&&f.pixelExact&&f.err===0&&f.glError===0&&f.errors.length===0);
 }
 report.staticPassedThisRun=false;save();
 // Real keyboard input to the ordinary range (limited chart; no extrapolation).
 if(await page.locator('#edgeMenuButton').isVisible())await page.locator('#edgeMenuButton').tap();
 const details=page.locator('details.control-fold').filter({has:page.locator('summary').getByText('肩・肘・前腕',{exact:true})});
 if(await details.count()===1&&!(await details.evaluate(d=>d.open)))await page.getByText('肩・肘・前腕',{exact:true}).tap();
 for(const mode of ['base','fast']){
  await page.evaluate(m=>{__qa63.mode(m);__qa63.pose(88);__qa63.measure(true);document.getElementById('elev').step='1';},mode);await page.locator('#elev').focus();
  const t=Date.now();const states=[];
  for(const [key,e] of [['ArrowRight',89],['ArrowRight',90],['ArrowLeft',89],['ArrowLeft',88]]){await page.locator('#elev').press(key);await page.waitForFunction(e=>__qa63.state().e===e&&__qa63.state().requested===e,e,{timeout:60000});states.push(await page.evaluate(()=>__qa63.state()))}
  await page.waitForTimeout(300);const q=await page.evaluate(()=>__qa63.read()),logs=await page.evaluate(()=>__qa63.logs());delete q.png;report.motion.push({mode,elapsed:Date.now()-t,states,frames:logs.frames,rows:logs.rows,final:q});save();console.log('MOTION',mode,states.map(s=>[s.requested,s.e]),Object.keys(q.rows));
 }
 report.motionPassed=report.motion.length===2&&report.motion.every(x=>x.states.map(s=>s.e).join(',')==='89,90,89,88'&&x.final.err===0&&x.final.glError===0&&Object.keys(x.final.rows).length===3&&x.final.errors.length===0)&&report.motion[0].final.pixelSHA===report.motion[1].final.pixelSHA;report.complete=report.motionPassed&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
