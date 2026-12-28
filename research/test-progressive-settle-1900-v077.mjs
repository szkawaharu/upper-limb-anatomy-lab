import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-progressive-settle-1900'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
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
patch("if($('v56Both').checked){v56DrawMirror=v56Inactive()==='left';v56WithOther(()=>{drawArm();v76DrawRigDiagnostics()})}","if($('v56Both').checked){v56DrawMirror=v56Inactive()==='left';const dd=()=>v56WithOther(()=>{drawArm();v76DrawRigDiagnostics()});if(window.__qaInactiveHook)window.__qaInactiveHook(dd);else dd()}");
patch('function releasePointer(e){','function releasePointer(e){const qa1900Start=performance.now(),qa1900Elev=directDrag?.pointerId===e.pointerId&&directDrag.field===\'elev\';');
patch('if(!pointers.size)v572FinishInteraction();}','if(!pointers.size){if(window.__qa1900Finish)window.__qa1900Finish(e,qa1900Elev,qa1900Start);else v572FinishInteraction()}}');
const html2base=inject(gl2,(qualityHook+'\n'+fs.readFileSync('research/sample-cache-0900-v077.js','utf8')+'\n'+fs.readFileSync('research/sample-inactive-cache-1830-v077.js','utf8')+'\n'+ "\n// Trusted pointer test using the app's original picker and camera projection.\nwindow.__qa83.prepareGesture=function(mode,edge){\n this.mode(mode);$('v572Quality').value='auto';setEdgeWorkspace(true);if(v56Side!=='left')v56ChooseSide('left');\n for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;\n $('cuffOnly').checked=false;$('v62Mode').value='common';medicalFocus=null;\n for(const [k,v]of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}\n $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();\n v572Moving=false;v572Pending=false;update();state.yaw=2.4504422698000385;state.pitch=.1;state.target=[-.02525276088939632,-1.7834504135985016,-.37325138310752354];state.zoom=7.02;\n render();gl.finish();const r=canvas.getBoundingClientRect();let x=r.left+241.13467698303992,y=r.top+68,hit=v621Pick(x,y,false),edgeFound=false;if(edge){for(const dy of [52,51,50,49,48]){for(let off=0;off<=160;off+=4){for(const sign of [-1,1]){const xx=r.left+241.13467698303992+sign*off,yy=r.top+dy;if(xx<r.left+12||xx>r.right-12)continue;const q=v621Pick(xx,yy,false);if(q?.field==='elev'&&q?.side==='left'){x=xx;y=yy;hit=q;edgeFound=true;break}}if(edgeFound)break}if(edgeFound)break}}return {x,y,rect:[r.left,r.top,r.width,r.height],hit,edgeFound,available:y-Math.max(0,r.top),expectedStroke:v73ViewportStroke({origin:[x,y],anchorPose:v622Pose()},0,-40)};\n};\nwindow.__qa83.fullFrame=function(){\n const out=this.prepareGesture('base',false);\n const pts=[];for(const a of [0,30,60,90,120,150,180]){ $('elev').value=String(a);update();pts.push(...poseBoundingPoints()); }\n $('elev').value='0';update();\n const w=Math.max(1,canvas.clientWidth),h=Math.max(1,canvas.clientHeight);\n const f=CameraFraming.fit(pts,state,w,h,v64Insets(w,h,true),{zoomScale:1});\n if(!f)throw Error('full motion camera fit unavailable');\n state.target=f.target;state.zoom=f.zoom;render();gl.finish();\n return {camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},fit:f,points:pts.length};\n};\nwindow.__qa83.framePick=function(dir){\n const r=canvas.getBoundingClientRect(),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom),hs=v621Handles().filter(x=>x.id==='elev'&&x.side==='left'),rows=[];\n for(const h of hs)for(const t of [.35,.5,.65,.25,.75,.15,.85]){\n  const x=r.left+h.a[0]+t*(h.b[0]-h.a[0]),y=r.top+h.a[1]+t*(h.b[1]-h.a[1]),hit=v621Pick(x,y,false);\n  const available=dir<0?y-top:bottom-y;if(x<r.left+10||x>r.right-10||y<top+12||y>bottom-12||hit?.field!=='elev'||hit?.side!=='left')continue;\n  const g=v73ViewportStroke({origin:[x,y],anchorPose:v622Pose()},0,dir*40);\n  rows.push({x,y,hit,available,stroke:g.stroke,distance:Math.floor(Math.min(available-4,g.stroke+10))});\n }\n rows.sort((a,b)=>b.distance-a.distance||b.available-a.available);const hit=rows[0];if(!hit||hit.distance<20)throw Error('no actual full frame arm picker '+JSON.stringify(rows));\n return {...hit,rect:[r.left,r.top,r.width,r.height],dir,elev:settings.elev,plane:settings.plane};\n};\n\nwindow.__qa83.gestureRows=()=>qa83Rows.slice();\nwindow.__qa83.gestureState=()=>({elev:settings.elev,requested:+$('elev').value,plane:settings.plane,moving:v572Moving,field:directDrag?.field||null,side:v56Side,last:qa83Last,lock:directDrag?.directionLock?{strokePixels:directDrag.directionLock.strokePixels,mode:directDrag.directionLock.mode,deadzonePixels:directDrag.directionLock.deadzonePixels,end:directDrag.directionLock.travelTable?.[1]?.at(-1)?.[1]}:null});\n\nconst qa1630Scene=drawScene;let qa1630Frames=[];\ndrawScene=function(){const t=performance.now();const v=qa1630Scene();qa1630Frames.push({angle:settings.elev,moving:v572Moving,mode:qa91Mode,stats:{...qa91Stats},other:__qaInactive.status(),jsMs:performance.now()-t,at:performance.now()});if(qa1630Frames.length>240)qa1630Frames.shift();return v};\nwindow.__qa1630={reset(){qa1630Frames=[]},frames(){return qa1630Frames.slice()},dispose(){qa91Dispose()},async prewarm(){__qa91.mode('cache');__qa91.moving(true);const p=await __qa83.capture();__qa91.moving(false);return {finish:p.finish,pose:p.pose,stats:{...qa91Stats},w:p.w,h:p.h,err:p.err}}};\n").replace("if(p.long&&!gl.getExtension('OES_element_index_uint'))","if(p.long&&!(gl instanceof WebGL2RenderingContext)&&!gl.getExtension('OES_element_index_uint'))"));
const html2=inject(html2base,fs.readFileSync('research/progressive-settle-1900-v077.js','utf8'));
const rb=fs.readFileSync('engine/renderer.js');assert.equal(G(rb),'4c9d98349e86929c2cff7b19060a2172119f386a');
const rendererOriginal=rb.toString(),where='gl.shaderSource(x, src);';assert.equal(rendererOriginal.split(where).length,2);
const renderer2=rendererOriginal.replace(where,conversion+"gl.shaderSource(x,qaConvert(kind===gl.VERTEX_SHADER,src));");
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){const v=u.searchParams.get('gl')==='2';res.writeHead(200,{'Content-Type':types['.html']});return res.end(v?html2.replace('src="./engine/renderer.js?v=0760"','src="./engine/renderer.js?v=0760&gl=2"'):html1)}if(u.pathname==='/engine/renderer.js'&&u.searchParams.get('gl')==='2'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(renderer2)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Research: immediate high-resolution finish vs one exact low-resolution endpoint followed by interruptible idle refinement, all 17 source muscles with same four-sample torso/inactive cache and ordinary final drawing. Full framed trusted pointer roundtrips; not physical touch or product.',rows:[],static:[],errors:[],atlasFallback:[],releaseReady:false};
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

 
 const prepare=async enabled=>{const camera=await page.evaluate(()=>{__qa91.mode('ordinary');__qa83.fullFrame();return __qa83.gestureState()});const warm=await page.evaluate(async on=>{__qa1630.dispose();__qaInactive.dispose();__qaInactive.mode(true);const p=await __qa1630.prewarm();__qa1900.reset(on);__qa91.mode('cache');__qa1630.reset();return p},enabled);assert.equal(warm.err,0);return {camera,warm}};
 const operate=async(direction,enabled,trial,waitHigh=false)=>{
  const before=await page.evaluate(()=>__qa1900.state()),id=before.events.filter(e=>e.kind==='release').length+1;
  const pick=await page.evaluate(d=>__qa83.framePick(d),direction);
  await page.mouse.move(pick.x,pick.y);await page.mouse.down();for(let k=1;k<=8;k++){await page.mouse.move(pick.x,pick.y+direction*pick.distance*k/8);await page.waitForTimeout(16)}
  await page.mouse.up();
  const stage=enabled?'low':'high';
  await page.waitForFunction(({id,stage})=>__qa1900.state().events.some(e=>e.kind==='frame'&&e.id===id&&e.stage===stage&&e.ready),{id,stage},{timeout:90000});
  const first=await page.evaluate(({id,stage})=>__qa1900.frame(id,stage),{id,stage});assert(first.err===0&&first.angle===(direction===-1?180:0)&&first.requested===first.angle);
  // Save the exact rendered first endpoint. Avoid extra screenshots and
  // forced draws before next pointer, except for isolated high-refinement.
  const name='trial-'+trial+'-'+direction+'-'+stage+'.png';fs.writeFileSync(path.join(OUT,name),Buffer.from(first.png.split(',')[1],'base64'));delete first.png;
  let high=null;if(waitHigh||!enabled){
   await page.waitForFunction(id=>__qa1900.state().events.some(e=>e.kind==='frame'&&e.id===id&&e.stage==='high'&&e.ready),id,{timeout:90000});
   high=await page.evaluate(id=>__qa1900.frame(id,'high'),id);assert(high.err===0&&high.angle===first.angle&&high.requested===high.angle);if(enabled)fs.writeFileSync(path.join(OUT,'trial-'+trial+'-'+direction+'-high.png'),Buffer.from(high.png.split(',')[1],'base64'));delete high.png;
  }
  const row={trial,direction,enabled,id,pick,first,high};report.rows.push(row);save();console.log('SETTLE',trial,direction,enabled,first.stage,first.releaseMs,high?.releaseMs||null,first.sha);return row
 };
 for(const [trial,enabled]of [false,true,true,false].entries()){
  const prep=await prepare(enabled);const up=await operate(-1,enabled,trial,false);const down=await operate(1,enabled,trial,true);const events=await page.evaluate(()=>__qa1900.state());report.rounds=report.rounds||[];report.rounds.push({trial,enabled,prep,events,upCancelled:events.events.some(e=>e.kind==='cancel'&&e.id===up.id),upRefined:events.events.some(e=>e.kind==='frame'&&e.id===up.id&&e.stage==='high')});save();
 }
 await prepare(true);await operate(-1,true,4,true);
 const base=report.rows.filter(r=>!r.enabled);
 // Use the actual baseline gesture endpoint state, including its plane
 // (180° endpoint is plane0, not the neutral starting plane90).
 await prepare(false);
 for(const direction of [-1,1]){
  const b=base.find(x=>x.direction===direction);
  const ref=await page.evaluate(async pose=>{const cfg=__qa1900.reference(pose);const p=await __qa83.capture();return {cfg,p}},b.first.pose);
  assert.equal(ref.p.err,0);assert.deepEqual(ref.cfg.pose,b.first.pose);assert.deepEqual(ref.cfg.camera,b.first.camera);
  report.static.push({angle:b.first.angle,plane:b.first.plane,pose:ref.cfg.pose,camera:ref.cfg.camera,sha:ref.p.sha,w:ref.p.w,h:ref.p.h});
  delete ref.p.png;save()
 }
 report.compare=[-1,1].map(direction=>{const a=report.rows.filter(r=>r.direction===direction),b=a.find(r=>!r.enabled),ref=report.static.find(x=>x.angle===(direction===-1?180:0));return {direction,highExact:a.filter(x=>x.high).every(x=>x.high.sha===b.high.sha&&x.high.w===b.high.w&&x.high.h===b.high.h),lowExact:a.filter(x=>x.enabled).every(x=>x.first.sha===ref.sha&&x.first.w===ref.w&&x.first.h===ref.h&&JSON.stringify(x.first.pose)===JSON.stringify(ref.pose)&&JSON.stringify(x.first.camera)===JSON.stringify(ref.camera)),fullReach:a.every(x=>x.first.angle===(direction===-1?180:0)),firstMs:a.map(x=>({trial:x.trial,enabled:x.enabled,ms:x.first.releaseMs,highMs:x.high?.releaseMs??null}))}});
 report.complete=report.rows.length===9&&report.compare.every(x=>x.highExact&&x.lowExact&&x.fullReach)&&report.rounds.filter(x=>x.enabled).every(x=>x.upCancelled&&!x.upRefined)&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}


