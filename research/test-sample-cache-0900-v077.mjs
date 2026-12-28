import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-sample-cache-0900'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const at=original.lastIndexOf('})();');assert(at>0);
const qualityHook=fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+`
window.__qa83.backend=function(){return {version:gl.getParameter(gl.VERSION),rendererBackend:v73Renderer?.backend,reason:v73Renderer?.reason||null,backendControl:$('v73Backend').value,glError:gl.getError()}};
window.__qa83.drawStats=function(){let g=0,c=0,rejected=0;const renderer=v73Renderer;if(!renderer)throw Error('renderer unavailable');
 const draw=renderer.draw, cpu=renderer.cpuGeometry;
 renderer.draw=function(...a){const r=draw.apply(this,a);g+=r?1:0;rejected+=r?0:1;return r};
 renderer.cpuGeometry=function(...a){c++;return cpu.apply(this,a)};
 try{gl.finish();render();gl.finish()}finally{renderer.draw=draw;renderer.cpuGeometry=cpu}
 return {gpu:g,cpu:c,rejected};
};
`;
const inject=(h,hook)=>{const a=h.lastIndexOf('})();');return h.slice(0,a)+hook+'\n'+h.slice(a)};
const html1=inject(original,qualityHook);
let gl2=original;const patch=(a,b)=>{assert.equal(gl2.split(a).length,2,a);gl2=gl2.replace(a,()=>b)};
patch("canvas.getContext('webgl',{antialias:true,alpha:false,preserveDrawingBuffer:false})||canvas.getContext('experimental-webgl',{antialias:true,alpha:false})","canvas.getContext('webgl2',{antialias:true,alpha:false,preserveDrawingBuffer:false})");
patch("if(longIndex&&!gl.getExtension('OES_element_index_uint'))","if(longIndex&&!(gl instanceof WebGL2RenderingContext)&&!gl.getExtension('OES_element_index_uint'))");
const conversion="const qaConvert=(isVertex,src)=>{\n if(src.startsWith('#version'))return src;\n let x=src.replace(/\\btexture2D\\b/g,'texture').replace(/\\btextureCube\\b/g,'texture');\n if(isVertex){\n  x=x.replace(/\\battribute\\b/g,'in').replace(/\\bvarying\\b/g,'out');\n  if(!x.includes('gl_Position=mvp*p;'))throw Error('vertex source mismatch');\n  x=x.replace('gl_Position=mvp*p;','gl_Position=mvp*p;if(qa91Shift.x!=0.||qa91Shift.y!=0.)gl_Position.xy+=qa91Shift*2./qa91Viewport*gl_Position.w;');\n  x='uniform highp vec2 qa91Shift,qa91Viewport;\\n'+x;\n }else{\n  x=x.replace(/\\bvarying\\b/g,'in').replace(/\\bgl_FragColor\\b/g,'qaFragColor');\n  x=x.replace(/precision\\s+(?:lowp|mediump|highp)\\s+float\\s*;/,m=>m+' out vec4 qaFragColor; uniform highp vec2 qa91Shift;uniform highp float qa91Correct;');\n  if(!x.includes('out vec4 qaFragColor;')||!x.includes('vec3 n=normalize(N);'))throw Error('fragment source mismatch');\n  x=x.replace(/\\bW\\./g,'qaW.').replace('vec3 n=normalize(N);','vec3 qaN=N,qaW=W;if(qa91Correct>.5){highp vec3 hn=N,hw=W;hn+=qa91Shift.x*dFdx(hn)+qa91Shift.y*dFdy(hn);hw+=qa91Shift.x*dFdx(hw)+qa91Shift.y*dFdy(hw);qaN=hn;qaW=hw;}vec3 n=normalize(qaN);');\n }\n return '#version 300 es\\n'+x;\n};";
patch("function shader(type,src){let s=gl.createShader(type);gl.shaderSource(s,src);",conversion+"\nfunction shader(type,src){let s=gl.createShader(type);gl.shaderSource(s,qaConvert(type===gl.VERTEX_SHADER,src));");
patch("if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}","if(settings.rib&&window.__qa91TorsoHook)window.__qa91TorsoHook();else if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}");
const html2=inject(gl2,(qualityHook+'\n'+fs.readFileSync('research/sample-cache-0900-v077.js','utf8')).replace("if(p.long&&!gl.getExtension('OES_element_index_uint'))","if(p.long&&!(gl instanceof WebGL2RenderingContext)&&!gl.getExtension('OES_element_index_uint'))"));
const rb=fs.readFileSync('engine/renderer.js');assert.equal(G(rb),'4c9d98349e86929c2cff7b19060a2172119f386a');
const rendererOriginal=rb.toString(),where='gl.shaderSource(x, src);';assert.equal(rendererOriginal.split(where).length,2);
const renderer2=rendererOriginal.replace(where,conversion+"gl.shaderSource(x,qaConvert(kind===gl.VERTEX_SHADER,src));");
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){const v=u.searchParams.get('gl')==='2';res.writeHead(200,{'Content-Type':types['.html']});return res.end(v?html2.replace('src="./engine/renderer.js?v=0760"','src="./engine/renderer.js?v=0760&gl=2"'):html1)}if(u.pathname==='/engine/renderer.js'&&u.searchParams.get('gl')==='2'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(renderer2)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Actual four calibrated sample points with separate color+depth buffers, ordinary model unchanged, derivative-corrected W/N, exact source shaders with zero-shift baseline. Test actual ordinary moving AA against direct sample separation and per-sample torso cache. No physical device or product claim.',rows:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 



 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html?gl=2',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.ready=await page.evaluate(()=>__qa91.status());save();
 const cases=[[0,225,0,0,0,'opaque',true,true],[90,315,45,-30,0,'opaque',true,true],[180,270,60,30,25,'translucent',true,true]];
 async function cap(mode,round,i,label){const x=await page.evaluate(([m,r])=>{__qa91.mode(m,r);__qa91.moving(true);return __qa83.capture()},[mode,round]);
  const st=await page.evaluate(()=>__qa91.status()),file='case'+i+'-'+label+'.png';fs.writeFileSync(path.join(OUT,file),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;
  assert(x.err===0&&st.backend==='gpu'&&st.moving&&x.visible.length===17);return {...x,st,file};
 }
 for(const [i,c]of cases.entries()){
  await page.evaluate(a=>{__qa91.mode('ordinary');__qa83.mode('base');__qa83.config(...a)},c);
  const a=await cap('ordinary',false,i,'ordinary'),b=await cap('direct',false,i,'direct'),d=await cap('cache',false,i,'cache'),e=await cap('cache',true,i,'cache-even');
  report.rows.push({i,c,ordinary:a,direct:b,cache:d,cacheEven:e,directCacheExact:b.sha===d.sha});save();console.log('SAMPLE',i,a.sha,b.sha,d.sha,e.sha,[a.finish,b.finish,d.finish,e.finish],d.st.stats,e.st.stats);
  assert.equal(b.sha,d.sha,'per-sample torso cache may not change direct four-sample pixels');assert([a,b,d,e].every(x=>x.pose===c[0]&&x.neck===c[4]&&x.w===a.w&&x.h===a.h));
 }
 // Exercise warm torso cache across actual trusted range changes, with ordinary
 // baseline at the same final pose. Same camera, no changes to torso geometry.
 await page.evaluate(()=>{__qa91.mode('ordinary');__qa83.mode('base');__qa83.config(88,225,0,0,0)});
 if(await page.locator('#edgeMenuButton').isVisible())await page.locator('#edgeMenuButton').tap();
 const details=page.locator('details.control-fold').filter({has:page.locator('summary').getByText('肩・肘・前腕',{exact:true})});if(await details.count()===1&&!(await details.evaluate(d=>d.open)))await page.getByText('肩・肘・前腕',{exact:true}).tap();
 report.motion=[];
 for(const mode of ['ordinary','cache']){
  await page.evaluate(m=>{__qa91.mode(m,false);__qa83.mode('base');__qa83.config(88,225,0,0,0);document.getElementById('elev').step='1'},mode);
  await page.locator('#elev').focus();const start=Date.now(),states=[];
  for(const [key,e]of [['ArrowRight',89],['ArrowRight',90],['ArrowLeft',89],['ArrowLeft',88]]){await page.locator('#elev').press(key);await page.waitForFunction(e=>{const s=__qa83.status();return s.pose===e&&s.requested===e&&s.last?.angle===e},e,{timeout:60000});states.push(await page.evaluate(()=>({pose:__qa83.status().pose,requested:__qa83.status().requested,last:__qa83.status().last,qa:__qa91.status()})))}
  const elapsed=Date.now()-start;await page.waitForTimeout(250);const final=await page.evaluate(()=>__qa83.capture());delete final.png;report.motion.push({mode,elapsed,states,final});save();console.log('RANGE',mode,elapsed,states.map(x=>x.pose),final.sha);
  assert.equal(final.err,0);assert.equal(final.pose,88);
 }
 report.complete=report.rows.length===3&&report.motion.length===2&&report.errors.length===0;report.exact=report.rows.every(x=>x.ordinary.sha===x.cache.sha&&x.ordinary.sha===x.cacheEven.sha)&&report.motion.every(x=>x.final.sha===report.motion[0].final.sha);save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}

