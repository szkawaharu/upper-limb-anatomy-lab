// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='webkit';const out='test-results/v077-lane-shader-20261226';mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaShortCanvas=()=>{render();const q=gl.getError();if(q!==0)throw Error('canvas readback GL '+q);return canvas.toDataURL('image/png')};window.__qaInputRecords=[];for(const type of ['pointerdown','pointermove','pointerup','pointercancel'])canvas.addEventListener(type,e=>window.__qaInputRecords.push({type,pointerType:e.pointerType,trusted:e.isTrusted,x:e.clientX,y:e.clientY}),true);
window.__qaPoleEdge={
 ready(){return {real:realReady,hand:handReady,thorax:v57State.mode,loaded:v58Meshes.size,expected:V60_ALL.length,software:SOFTWARE,overlay:$('v63Loading').hidden,headVisible:$('v73HeadVisible').checked,autoFit:$('cameraAuto').checked,autoProtect:$('v572Fit').checked}},
 configure(elev,yaw,plane=0,draw=true){v56ChooseSide('right');disableCameraAuto();state.yaw=yaw;state.pitch=.12;state.zoom=6;
  for(const [k,v] of Object.entries({elev,plane,elbow:41,axial:12,pronation:27}))$(k).value=String(v);
  if(!$('v58Drag2D').checked)$('v58Drag2D').click();if(twistMode)setTwistMode(false);$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if($('v73HeadVisible').checked)$('v73HeadVisible').click();
  v572FlushPose();update();if(draw)render();
 },
 point(avail,sign,pointerSafe=false){const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom);
  const y=sign<0?top+avail+1:bottom-avail-1,endY=y+sign*avail;
  if(y<=top||y>=bottom||endY<=top||endY>=bottom)return null;
  for(const f of [.5,.35,.65,.2,.8,.1,.9]){const x=left+(right-left)*f;
   if(!pointerSafe||((document.elementFromPoint(x,y)===canvas)&&(document.elementFromPoint(x,endY)===canvas)&&!v73RouteHead(x,y).head))return {x,y,endY,top,bottom}}
  return null;
 },
 read(){return {elev:Number($('elev').value),plane:Number($('plane').value),elbow:Number($('elbow').value),axial:Number($('axial').value),pronation:Number($('pronation').value),cameraAuto:$('cameraAuto').checked,protect:$('v572Fit').checked,grab:grabMode,active:!!directDrag,gl:gl.getError(),snapshotElev:settings.elev}},
 trace(elev,yaw,available){this.configure(elev,yaw,0,false);const sign=elev===0?-1:1,p=this.point(available,sign);if(!p)throw Error('canvas travel unavailable');
  const start=this.read(),d={field:'elev',side:'right',origin:[p.x,p.y],last:[p.x,p.y],anchorPose:v622Pose(),directionLock:null,accum:0,planeAccum:0};
  let maxOnePixel=0,previous=elev,values=[],elapsed=performance.now();
  for(let i=1;i<=available;i++){d.last=[p.x,p.y+sign*i];v622Drag(d,0,sign);const e=Number($('elev').value);maxOnePixel=Math.max(maxOnePixel,Math.abs(e-previous));previous=e;values.push(e);}
  const end=this.read();elapsed=performance.now()-elapsed;
  d.last=d.origin.slice();v622Drag(d,0,0,true);const returned=this.read();
  return {elev,yaw,available,start,end,returned,maxOnePixel,values,elapsed,scope:'direct source solver with real rig, no pointer timing claim'};
 }
};

window.__qaIntegratedVersion=()=>v71DragEngine?.version;
window.__qaLaneTest=function(elev,both,moving){
 const oldMoving=v572Moving;
 $('v56Both').checked=both;window.__qaPoleEdge.configure(elev,Math.PI,90,false);v572Moving=moving;
 // Keep the shader generator and actual renderer object unchanged except for
 // a second private renderer used solely in this diagnostic.
 render();gl.finish();const original=v73Renderer,api=globalThis.MuscleGPU;
 if(!original||original.backend!=='gpu')throw Error('ordinary GPU engine not ready');
 function sparseSample(shader,name,array){
  const start=shader.indexOf('void '+name+'('),end=shader.indexOf('float u=1.-t;',start);
  if(start<0||end<0||shader.indexOf('void '+name+'(',start+1)>=0)throw Error('sample marker');
  const old=shader.slice(start,end),head='void '+name+'(float l,float t,out vec3 c,out vec3 T){vec3 a=vec3(0.),b=a,d=a,e=a;';
  let expected=head;for(let i=0;i<9;i++)expected+='float w'+i+'=max(0.,1.-abs(l-'+i+'.));a+='+array+'['+(i*4)+']*w'+i+';b+='+array+'['+(i*4+1)+']*w'+i+';d+='+array+'['+(i*4+2)+']*w'+i+';e+='+array+'['+(i*4+3)+']*w'+i+';';
  if(old!==expected)throw Error('source sample differs');
  const term=i=>'float w'+i+'=max(0.,1.-abs(l-'+i+'.));a+='+array+'['+(i*4)+']*w'+i+';b+='+array+'['+(i*4+1)+']*w'+i+';d+='+array+'['+(i*4+2)+']*w'+i+';e+='+array+'['+(i*4+3)+']*w'+i+';';
  let patch=head;for(let i=0;i<8;i++)patch+=(i===0?'if':i===7?'else':'else if')+(i===7?'':'(l<'+(i+1)+'.)')+'{'+term(i)+term(i+1)+'}';
  return shader.slice(0,start)+patch+shader.slice(end);
 }
 let candidate=window.__qaLaneRenderer;
 if(!candidate){let vs=api.vertexShader();vs=sparseSample(vs,'restCurve','restControls');vs=sparseSample(vs,'nowCurve','nowControls');globalThis.MuscleGPU={...api,vertexShader:()=>vs};try{candidate=new MuscleRenderer(gl,shaderFS,(v,f)=>gpu(mesh(v,f)))}finally{globalThis.MuscleGPU=api}if(candidate.backend!=='gpu')throw Error('pilot GPU compile '+candidate.reason);window.__qaLaneRenderer=candidate}
 const snap=()=>JSON.stringify({pose:v622Pose(),settings,side:v56Side,both:$('v56Both').checked,yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target});
 const exact=snap(),stats=[];
 function sample(tag,use){
  v73Renderer=use?candidate:original;let draws=0,indices=0,muscle=0;const old=gl.drawElements,draw=v73Renderer.draw;const w=function(...args){draws++;indices+=args[1];return old.apply(this,args)};const d=function(...args){const ok=draw.apply(this,args);if(ok)muscle++;return ok};gl.drawElements=w;v73Renderer.draw=d;
  let renderMs,waitMs,png;try{let t=performance.now();render();renderMs=performance.now()-t;t=performance.now();gl.finish();waitMs=performance.now()-t;png=canvas.toDataURL('image/png')}finally{gl.drawElements=old;v73Renderer.draw=draw}
  if(gl.getError()!==0)throw Error('lane draw GL error '+tag);if(snap()!==exact)throw Error('pose or camera changed');
  return {tag,use,renderMs,waitMs,draws,indices,muscle,w:canvas.width,h:canvas.height,png};
 }
 try{
  stats.push(sample('baseline-warm',false));stats.push(sample('pilot-warm',true));
  stats.push(sample('baseline',false));stats.push(sample('pilot',true));stats.push(sample('baseline-after',false));
  const expected=stats[2];const pixelExact=stats.every(x=>x.png===expected.png),drawExact=stats.every(x=>x.draws===expected.draws&&x.indices===expected.indices&&x.muscle===expected.muscle);
  return {elev,both,moving,pixelExact,drawExact,stats};
 }finally{v73Renderer=original;v572Moving=oldMoving;gl.useProgram(program)}
};

`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Research: bounded adjacent-lane shader sample, exact original geometry and draw order. Ordinary WebKit actual source atlas; not physical device.',releaseEligible:false,readiness:null,profiles:[],assetLog};
const persist=()=>writeFileSync(out+'/result.json',JSON.stringify(result,null,2)+'\n');persist();
const server=await staticServer(),browser=await (browserName==='webkit'?webkit:chromium).launch(browserName==='webkit'?{headless:true}:{headless:true,args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
try{
 const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});try{
  const page=await context.newPage(),errors=[],assetFailures=[],html=readFileSync(new URL('../index.html',import.meta.url),'utf8');const cdp=browserName==='chromium'?await context.newCDPSession(page):null;
  page.on('pageerror',e=>{errors.push(String(e));console.log('pageerror '+String(e))});
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{await route.fulfill({body:await getAsset(name),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){assetFailures.push(String(e));console.log('asset error '+String(e));await route.abort()}});
  await page.route(server.url+'*',route=>route.fulfill({body:hooked(html),contentType:'text/html'}));
  await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
  for(let attempt=0;attempt<10;attempt++){
   try{await page.waitForFunction(()=>{const q=window.__qaPoleEdge?.ready();return q&&q.real&&q.hand&&q.thorax==='atlas'&&q.loaded===q.expected&&q.overlay&&!q.software},null,{timeout:30000});break}catch(e){
    const q=await page.evaluate(()=>({ready:window.__qaPoleEdge?.ready()??null,status:document.getElementById('v63LoadDetail')?.textContent,title:document.getElementById('v63LoadTitle')?.textContent}));result.loading=q;result.pageErrors=errors;result.assetFailures=assetFailures;persist();console.log('Loading '+JSON.stringify({q,assetCount:Object.keys(assetLog).length,errors,assetFailures}));if(attempt===9||errors.length)throw e;
   }
  }
  result.readiness=await page.evaluate(()=>window.__qaPoleEdge.ready());result.version=await page.evaluate(()=>window.__qaIntegratedVersion());assert.equal(result.version,'0.77.0-short-edge');assert.equal(result.readiness.autoFit,false);assert.equal(result.readiness.autoProtect,false);persist();console.log('Actual atlas ready '+JSON.stringify(result.readiness));

  for(const [elev,both,moving] of [[0,false,false],[45,true,true],[90,true,false],[90,true,true]]){
   const r=await page.evaluate(([e,b,m])=>window.__qaLaneTest(e,b,m),[elev,both,moving]);
   for(const q of r.stats){const png=Buffer.from(q.png.split(',')[1],'base64');delete q.png;q.sha256=createHash('sha256').update(png).digest('hex');if(q.tag==='baseline'||q.tag==='pilot')writeFileSync(out+'/'+elev+'-'+both+'-'+moving+'-'+q.tag+'.png',png)}
   result.profiles.push(r);persist();console.log('Lane shader trial '+JSON.stringify(r));assert(r.pixelExact,'candidate not pixel-exact');assert(r.drawExact,'candidate draw count changed');
  }
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);assert.equal(result.profiles.length,4);
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
