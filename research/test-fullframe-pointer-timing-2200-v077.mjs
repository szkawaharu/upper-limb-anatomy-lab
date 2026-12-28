import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-fullframe-timing-2200'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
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
const html2stage=inject(inject(inject(html2base,fs.readFileSync('research/exact-stopped-frame-cache-1930-v077.js','utf8')),fs.readFileSync('research/native-msaa-offscreen-2030-v077.js','utf8')),fs.readFileSync('research/native-staged-refine-2030-v077.js','utf8'));
const html2prior=inject(inject(inject(inject(html2stage,fs.readFileSync('research/native-fine-source-2030-v077.js','utf8')),fs.readFileSync('research/native-fine-staged-capture-2130-v077.js','utf8')),fs.readFileSync('research/progressive-fine-interaction-2100-v077.js','utf8')),`window.__qa83.shortPick=function(stroke){const p=this.prepareGesture('base',true);const r=canvas.getBoundingClientRect(),top=Math.max(0,r.top),rows=[];for(let dy=stroke+4;dy<=stroke+28;dy+=2){for(let x=r.left+12;x<r.right-12;x+=4){const y=top+dy,hit=v621Pick(x,y,false);if(hit?.field==='elev'&&hit?.side==='left'){const g=v73ViewportStroke({origin:[x,y],anchorPose:v622Pose()},0,-stroke);rows.push({x,y,hit,available:dy,expectedStroke:g.stroke});}}}rows.sort((a,b)=>Math.abs(a.expectedStroke-stroke)-Math.abs(b.expectedStroke-stroke)||a.available-b.available||Math.abs(a.x-p.x)-Math.abs(b.x-p.x));return rows[0]||p};`);
const html2=inject(inject(inject(html2prior,fs.readFileSync('research/exact-moving-frame-lru-2130-v077.js','utf8')),fs.readFileSync('research/exact-high-refinement-replay-2130-v077.js','utf8')),fs.readFileSync('research/fullframe-pointer-timing-2200-v077.js','utf8'));
const rb=fs.readFileSync('engine/renderer.js');assert.equal(G(rb),'4c9d98349e86929c2cff7b19060a2172119f386a');
const rendererOriginal=rb.toString(),where='gl.shaderSource(x, src);';assert.equal(rendererOriginal.split(where).length,2);
const renderer2=rendererOriginal.replace(where,conversion+"gl.shaderSource(x,qaConvert(kind===gl.VERTEX_SHADER,src));");
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){const v=u.searchParams.get('gl')==='2';res.writeHead(200,{'Content-Type':types['.html']});return res.end(v?html2.replace('src="./engine/renderer.js?v=0760"','src="./engine/renderer.js?v=0760&gl=2"'):html1)}if(u.pathname==='/engine/renderer.js'&&u.searchParams.get('gl')==='2'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(renderer2)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Research: actual edge-limited short drags with integrated progressive fine rendering, compare complete pose and actual pixels. Not physical device. Not physical device or product.',rows:[],static:[],invalidation:[],errors:[],atlasFallback:[],releaseReady:false};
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

 
 
 // Fully fitted original body. Start timing only after the high frame is
 // actually displayed and no redundant test preparation draw is pending.
 const savePNG=(name,x)=>{fs.writeFileSync(path.join(OUT,name+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
 for(const phase of ['baseline','exact-replay']){
  const cand=phase==='exact-replay';
  const prep=await page.evaluate(async cand=>{__qa1900.reset(false);__qa1930.mode(false,true);__qa91.mode('ordinary');__qaMoveFrame.resetUI();__qa83.config(0);const frame=__qa83.fullFrame();__qaMoveFrame.mode(cand,true);__qaHighReplay.mode(cand,true);__qa1630.dispose();__qaInactive.dispose();__qaInactive.mode(true);await __qa1630.prewarm();__qa1900.reset(true);__qa91.mode('cache');__qa91.moving(false);const initial=await __qa83.capture();const settled=await __qaTiming2200.settled();return {frame,initial,settled}},cand);
  savePNG(phase+'-initial',prep.initial);report.static.push({phase,prep});save();
  assert.equal(prep.settled.angle,0);assert.equal(prep.settled.moving,false);assert.equal(prep.settled.dirty,false);assert.equal(prep.settled.pending,false);
  const count=cand?6:4;
  for(let i=1;i<=count;i++){
   const up=i%2===1,dir=up?-1:1,target=up?180:0,seq=i;
   const pick=await page.evaluate(dir=>__qa83.framePick(dir),dir);assert(pick.hit?.field==='elev'&&pick.distance>0);
   const before=await page.evaluate(()=>({timing:__qaTiming2200.status(),cache:__qaMoveFrame.status(),fine:__qaHighReplay.status()}));
   // Mouse hover does not change pose. Time after explicit pointer placement.
   await page.mouse.move(pick.x,pick.y);
   const settled=await page.evaluate(()=>__qaTiming2200.settled());assert.equal(settled.moving,false);assert.equal(settled.pending,false);assert.equal(settled.dirty,false);
   await page.evaluate(()=>__qaTiming2200.reset());const start=Date.now();
   await page.mouse.down();for(let k=1;k<=8;k++){await page.mouse.move(pick.x,pick.y+dir*pick.distance*k/8);await page.waitForTimeout(16)}await page.mouse.up();const releaseWall=Date.now()-start;
   try{await page.waitForFunction(seq=>__qa1900.state().events.some(e=>e.id===seq&&e.kind==='frame'&&e.stage==='low'&&e.ready),seq,{timeout:45000})}catch(e){report.timeout=await page.evaluate(()=>({progressive:__qa1900.state(),timing:__qaTiming2200.rows(),high:__qaHighReplay.status()}));save();throw e}
   const low=await page.evaluate(seq=>__qa1900.frame(seq,'low'),seq),lowWall=Date.now()-start,lowAfter=await page.evaluate(()=>__qaMoveFrame.status());
   try{await page.waitForFunction(seq=>__qa1900.state().events.some(e=>e.id===seq&&e.kind==='frame'&&e.stage==='high'&&e.ready),seq,{timeout:45000})}catch(e){report.timeout=await page.evaluate(()=>({progressive:__qa1900.state(),timing:__qaTiming2200.rows(),high:__qaHighReplay.status(),fine:__qaFine.status()}));report.lowTimeout=savePNG(phase+'-'+i+'-low-timeout',low);save();throw e}
   const hi=await page.evaluate(seq=>__qa1900.frame(seq,'high'),seq),actual=await page.evaluate(()=>__qa83.gestureState()),highWall=Date.now()-start,after=await page.evaluate(()=>({timing:__qaTiming2200.rows(),cache:__qaMoveFrame.status(),fine:__qaHighReplay.status()}));
   savePNG(phase+'-'+i+'-low',low);savePNG(phase+'-'+i+'-high',hi);
   const ev=after.timing,starts=ev.filter(e=>e.kind==='pointer-start'),ends=ev.filter(e=>e.kind==='pointer-end'),renders=ev.filter(e=>e.kind==='render'),updates=ev.filter(e=>e.kind==='update'),cacheEvents=lowAfter.events.filter(e=>e.at>=starts[0]?.at),fineEvents=after.fine.events.slice(before.fine.events.length);
   const angles=[...new Set(cand?cacheEvents.map(e=>e.angle):renders.filter(e=>e.moving).map(e=>e.angle))];
   const timing={maxDispatchDelay:Math.max(0,...starts.map(e=>e.dispatchDelay)),maxHandler:Math.max(0,...ends.map(e=>e.handlerMs)),maxRender:Math.max(0,...renders.map(e=>e.ms)),maxUpdate:Math.max(0,...updates.map(e=>e.ms)),maxPointerGap:Math.max(0,...starts.slice(1).map((e,j)=>e.at-starts[j].at)),firstDown:starts.find(e=>e.type==='pointerdown')?.at,lastUp:starts.find(e=>e.type==='pointerup')?.at,pointerCount:starts.length};
   const row={phase,i,up,target,pick,before,settled,actual,low,high:hi,releaseWall,lowWall,highWall,timing,trace:ev,cacheEvents,fineEvents,angles};report.rows.push(row);console.log('TRACE',phase,i,target,actual.elev,releaseWall,lowWall,highWall,low.releaseMs,hi.releaseMs,JSON.stringify(timing),angles,fineEvents.map(e=>e.kind));save();
   assert.equal(actual.elev,target);assert.equal(low.angle,target);assert.equal(hi.angle,target);assert(low.err===0&&hi.err===0);
  }
 }
 // Compare each actual stage against exact ordinary high and original
 // low sample-cache rendering at the complete same pose/camera. No reset
 // between user swipes; references only after both trials are completed.
 await page.evaluate(()=>{__qaHighReplay.mode(false);__qaMoveFrame.mode(false,false);__qa1900.reset(false);__qa1930.mode(false,true)});
 const refs=new Map();
 for(const row of report.rows){
  const key=JSON.stringify([row.high.pose,row.high.camera]);if(!refs.has(key)){
   const x=await page.evaluate(async p=>{__qa1900.reference(p.pose);__qa91.mode('cache');__qa91.moving(true);const l=await __qa83.capture();__qa91.moving(false);__qa91.mode('ordinary');const h=await __qa83.capture();return {l,h}},row.high);
   savePNG('reference-'+refs.size+'-low',x.l);savePNG('reference-'+refs.size+'-high',x.h);refs.set(key,x)
  }
  const x=refs.get(key);row.sameLow=row.low.sha===x.l.sha&&row.low.w===x.l.w&&row.low.h===x.l.h;row.sameHigh=row.high.sha===x.h.sha&&row.high.w===x.h.w&&row.high.h===x.h.h;row.reference=x;
 }
 report.complete=report.rows.length===10&&report.rows.every(x=>x.actual.elev===x.target&&x.low.angle===x.target&&x.high.angle===x.target&&x.sameLow&&x.sameHigh&&x.timing.pointerCount>=3)&&report.errors.length===0;save();assert(report.complete);assert(report.rows.filter(x=>x.phase==='exact-replay').some(x=>x.fineEvents.some(e=>e.kind==='hit')));

}finally{save();if(browser)await browser.close();server.close()}




