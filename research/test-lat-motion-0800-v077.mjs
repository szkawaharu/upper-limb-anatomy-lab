import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-lat-motion-0800'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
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
hook=hook.replace('e>=87.53125&&e<=90','e>=82.75&&e<=83.75');hook+=track+'\n'+fs.readFileSync('research/lat-motion-hook-0800-v077.js','utf8');
const html=original.slice(0,at)+hook+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Actual ordinary WebKit research-only corrected latissimus source-bound chart, 33 native knots spanning exact return to stock, original 17 muscles and 79 thorax. Actual range input and native/fractional submitted F32 hashes, same CPU chart path for both. No product or physical device approval.',rows:[],motion:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});
 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa63?.state()?.torso===79,{},{timeout:120000});try{await ready()}catch(e){report.startupRetry=String(e);save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}

 report.ready=await page.evaluate(()=>__qa63.state());assert(!report.ready.software);report.load=await page.evaluate(()=>__qa80load());assert.equal(report.load.knots,33);save();console.log('EXACT SOURCE',report.load.knots,report.load.elapsed);
 async function cap(mode,e,label){
  await page.evaluate(([m,e])=>{__qa80set(m);__qa63.pose(e);__qa63.measure(true)},[mode,e]);
  const x=await page.evaluate(()=>__qa63.read());const expected=await page.evaluate(([m,e])=>__qa80expected(m,e),[mode,e]);
  assert.equal(Object.keys(x.rows).length,1);assert.equal(x.rows.v59Lat.hashes[0].sha,expected);assert.equal(x.err,0);assert.equal(x.glError,0);assert.equal(x.state.visible.length,17);assert.equal(x.state.torso,79);assert.equal(x.errors.length,0);
  const file=label+'-'+mode+'.png';fs.writeFileSync(path.join(OUT,file),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return {...x,mode,e,expected,file}
 }
 for(const e of [83.5,83.625,83.75]){
  const a=await cap('source',e,String(e)),b=await cap('candidate',e,String(e));report.rows.push({e,source:a,candidate:b,pixelExact:a.pixelSHA===b.pixelSHA,positionEqual:a.expected===b.expected});save();console.log('STATIC',e,a.pixelSHA===b.pixelSHA,a.expected===b.expected);
  if(e>=83.625)assert(a.pixelSHA===b.pixelSHA&&a.expected===b.expected);else assert(a.expected!==b.expected);
 }
 report.fractional=await cap('candidate',83.51,'fractional');save();
 if(await page.locator('#edgeMenuButton').isVisible())await page.locator('#edgeMenuButton').tap();
 const details=page.locator('details.control-fold').filter({has:page.locator('summary').getByText('肩・肘・前腕',{exact:true})});
 if(await details.count()===1&&!(await details.evaluate(d=>d.open)))await page.getByText('肩・肘・前腕',{exact:true}).tap();
 for(const mode of ['source','candidate']){
  await page.evaluate(m=>{__qa80set(m);__qa63.pose(83.5);__qa63.measure(true);document.getElementById('elev').step='0.125'},mode);await page.locator('#elev').focus();const start=Date.now(),states=[];
  for(const [key,e]of [['ArrowRight',83.625],['ArrowRight',83.75],['ArrowLeft',83.625],['ArrowLeft',83.5]]){
   await page.locator('#elev').press(key);await page.waitForFunction(e=>{const x=__qa63.state();return x.e===e&&x.requested===e&&x.last.v59Lat?.e===e},e,{timeout:60000});const x=await page.evaluate(()=>__qa63.state());states.push({requested:x.requested,admitted:x.e,rendered:x.last.v59Lat?.e})
  }
  const elapsed=Date.now()-start;const final=await page.evaluate(()=>__qa63.read()),expected=await page.evaluate(m=>__qa80expected(m,83.5),mode);delete final.png;assert.equal(final.rows.v59Lat.hashes[0].sha,expected);assert.equal(final.err,0);assert.equal(final.glError,0);report.motion.push({mode,elapsed,states,final,expected});save();console.log('TRUSTED',mode,states,elapsed);
 }
 report.complete=report.rows.length===3&&report.motion.length===2&&report.motion.every(x=>x.states.map(z=>z.admitted).join(',')==='83.625,83.75,83.625,83.5')&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
