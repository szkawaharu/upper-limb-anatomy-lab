// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='webkit';const out='test-results/v077-deltmid-mask-pilot-20261226';mkdirSync(out,{recursive:true});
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
window.__qaDeltMidTest=function(elev,yaw){
 const orig=highlightColor;const spec=V60_ALL.find(x=>x.id==='v60DeltMid'),m=v58Meshes.get(spec.id);
 if(!m?.common)throw Error('middle deltoid source binding absent');
 $('v56Both').checked=false;window.__qaPoleEdge.configure(elev,yaw,90,false);
 for(const [k,v] of Object.entries({elev,plane:90,axial:0,elbow:0,pronation:0}))$(k).value=String(v);
 if($('sync')&&!$('sync').checked)$('sync').click();
 v572FlushPose();update();highlightColor=function(id,base,side){if(id==='v60DeltMid')return [.05,.50,.21];return orig(id,base,side)};
 try{render();gl.finish();if(gl.getError()!==0)throw Error('draw error');
 const B=m.common,f=v73MuscleState(spec,m,v56Side);if(!f)throw Error('no state');const Q=MuscleDeformation.deform(f),X=B.rest,F=B.faces,w=B.weights,n=w.length;
 if(Q.length!==X.length||F.length%3||X.length!==n*3)throw Error('shape mismatch');
 const V=(p,i)=>[p[i*3],p[i*3+1],p[i*3+2]],sub=(a,b)=>a.map((v,j)=>v-b[j]),len=a=>Math.hypot(...a),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 const scale=atlasScale;
 const area=(p,i,j,k)=>len(cross(sub(V(p,j),V(p,i)),sub(V(p,k),V(p,i))));
 const graph=Array.from({length:n},()=>new Set()),faceRows=[];let degenerate=0,low=0,high=0;
 for(let i=0;i<F.length;i+=3){const ids=Array.from(F.subarray?F.subarray(i,i+3):F.slice(i,i+3)),[a,b,c]=ids;for(const [u,v] of [[a,b],[a,c],[b,c]]){graph[u].add(v);graph[v].add(u)}
  const ar=area(X,a,b,c),now=area(Q,a,b,c);if(ar<1e-12){degenerate++;continue}const ratio=now/ar;if(ratio<.5)low++;if(ratio>2)high++;
  faceRows.push({face:i/3,vertices:ids,ratio,weights:ids.map(j=>w[j]),restAreaMm2:ar/(2*scale*scale),posedAreaMm2:now/(2*scale*scale)});
 }
 function screen(p){const a=pv;const x=a[0]*p[0]+a[4]*p[1]+a[8]*p[2]+a[12],y=a[1]*p[0]+a[5]*p[1]+a[9]*p[2]+a[13],z=a[3]*p[0]+a[7]*p[1]+a[11]*p[2]+a[15];return [(x/z+1)*canvas.width/2,(1-y/z)*canvas.height/2]}
 const candidates=[];let fixedA=0,fixedB=0;const restMean=[0,0,0];
 for(let i=0;i<n;i++){if(w[i]===0)fixedA++;if(w[i]===1)fixedB++;const ns=[...graph[i]];if(!ns.length)continue;
  const mean=P=>{const s=[0,0,0];for(const j of ns){s[0]+=P[j*3];s[1]+=P[j*3+1];s[2]+=P[j*3+2]}return s.map(v=>v/ns.length)};
  const a=V(X,i),b=V(Q,i),r0=len(sub(a,mean(X)))/scale,r1=len(sub(b,mean(Q)))/scale;
  const c=screen(b),m0=screen(mean(Q));
  candidates.push({vertex:i,weight:w[i],neighbors:ns.length,restResidualMm:r0,posedResidualMm:r1,additionalResidualMm:r1-r0,screen:c,upwardApexPx:m0[1]-c[1],rest:a,posed:b});
 }
 const extreme=candidates.slice().sort((a,b)=>b.additionalResidualMm-a.additionalResidualMm).slice(0,32);
 const topScreen=candidates.slice().sort((a,b)=>b.upwardApexPx-a.upwardApexPx).slice(0,32);
 const maxfaces=faceRows.slice().sort((a,b)=>b.ratio-a.ratio).slice(0,32),minfaces=faceRows.slice().sort((a,b)=>a.ratio-b.ratio).slice(0,16);
 const attach=B.definition.attachments.map(a=>({kind:a.kind,bone:a.bone,count:a.indices.length,verticesInExtreme:extreme.filter(v=>a.indices.includes(v.vertex)).map(v=>v.vertex)}));
 const raw=a=>{const b=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let x='';for(let k=0;k<b.length;k+=32768)x+=String.fromCharCode(...b.subarray(k,k+32768));return btoa(x)};
 return {raw:{positions:raw(Q),rest:raw(Float32Array.from(X)),faces:raw(Uint32Array.from(F)),weights:raw(Float32Array.from(w))},elev,plane:+$('plane').value,axial:+$('axial').value,yaw,vertexCount:n,faces:F.length/3,fixedA,fixedB,smallFace:low,largeFace:high,degenerate,field:B.fieldMethod,attach,extreme,topScreen,maxfaces,minfaces,pose:{a:f.a,b:f.b},png:canvas.toDataURL('image/png'),scope:'Actual ordinary GPU full atlas screenshot; independent CPU forward geometry diagnostic, not GPU vertex readback or qualified geometric correction.'};
 }finally{highlightColor=orig}
};

// Research-only immutable-seed regularizer. The original implementation
// alternates its work buffers with the input copy, unintentionally changing
// the alleged 1% original seed every second iteration. Keep it separate.
function immutableRegularize0000(values,attachmentWeights,graph,passes=80,weightRetain=.01){
 const seed=Float64Array.from(values),a=Float64Array.from(seed),b=new Float64Array(a.length);
 const {offsets,indices,weights}=graph,weightPass=values===attachmentWeights,retain=weightPass?weightRetain:.01;
 let cur=a,next=b;
 for(let n=0;n<passes;n++){for(let i=0;i<a.length;i++){const w=attachmentWeights[i];if(w===0||w===1){next[i]=w;continue}
  let x=0,sum=0;for(let k=offsets[i];k<offsets[i+1];k++){x+=cur[indices[k]]*weights[k];sum+=weights[k]}
  next[i]=sum>0?(1-retain)*x/sum+retain*seed[i]:seed[i];
 }[cur,next]=[next,cur]}
 const out=Float32Array.from(cur);
 // Only the bone-weight pass uses exact endpoint values as fixed labels.
 // A genuinely free weight must not become a fixed label by rounding.
 if(weightPass)for(let i=0;i<out.length;i++)if(attachmentWeights[i]>0&&attachmentWeights[i]<1){if(out[i]===0)out[i]=2**-24;if(out[i]===1)out[i]=1-2**-24}
 return out;
}
window.__qaDeltMidPrepare=function(variants){
 const spec=V60_ALL.find(x=>x.id==='v60DeltMid'),m=v58Meshes.get(spec.id),orig=m.common;
 const verts=Array.from({length:orig.weights.length},(_,i)=>Array.from(orig.rest.subarray(3*i,3*i+3))),faces=Array.from(orig.faces);if(verts.length*3!==orig.rest.length||faces.length%3)throw Error('source mesh layout');
 const a=v58Anchor(spec.a),b=v58Anchor(spec.b),bindings={original:orig},summary={};
 for(const [name,v]of Object.entries(variants)){
  const w=Float32Array.from(v.weights);if(w.length!==orig.weights.length)throw Error('candidate weight count');
  // Keep non-pins strictly within float32 interior after the graph regularizer.
  // The regularizer retains 1% of the input; 1e-4 avoids accidental rounding to 0/1.
  let clampCount=0,maxClamp=0;for(let i=0;i<w.length;i++){if(w[i]===0||w[i]===1)continue;const old=w[i];w[i]=Math.max(1e-4,Math.min(1-1e-4,old));if(w[i]!==old){clampCount++;maxClamp=Math.max(maxClamp,Math.abs(w[i]-old));}}
  const def=MuscleDefinitions.create(spec,verts,faces,w,[a,b]);def.attachmentFieldSource={research:true,restOnly:true,estimated:true};
  const exactPins=Array.from(w,x=>x===0?1:x===1?2:0);
  const weightRetain=({bothRetention05:.05,bothRetention20:.2,bothRetention100:1})[name]??.01;
  const reg=(values,pins,graph,passes=80)=>immutableRegularize0000(values,pins,graph,passes,weightRetain);
  const originalCoordinates=window.MaterialCoordinates,graph=originalCoordinates.adjacency(verts,faces),originalRegularized=originalCoordinates.regularize(w,w,graph),regularized=reg(w,w,graph),before=Float32Array.from(w);
  // Temporarily replace only the research bind, never the ordinary app initialization.
  let candidate;try{window.MaterialCoordinates=Object.freeze({adjacency:originalCoordinates.adjacency,regularize:reg});if(window.MaterialCoordinates.regularize!==reg)throw Error('research override not active');candidate=MuscleDeformation.bind(def,w)}finally{window.MaterialCoordinates=originalCoordinates}
  if(window.MaterialCoordinates!==originalCoordinates)throw Error('research override not restored');if(candidate.rest.length!==orig.rest.length||candidate.faces.length!==orig.faces.length||candidate.rest.some((v,i)=>v!==orig.rest[i])||candidate.faces.some((v,i)=>v!==orig.faces[i]))throw Error('candidate source mesh changed');
  const mismatches=[];for(let i=0;i<before.length;i++){const actual=candidate.weights[i],pin=exactPins[i];if((pin===1)!==(actual===0)||(pin===2)!==(actual===1)){
   const neighbors=[];let sum=0;for(let k=graph.offsets[i];k<graph.offsets[i+1];k++){sum+=graph.weights[k];neighbors.push([graph.indices[k],graph.weights[k],before[graph.indices[k]],regularized[graph.indices[k]]])}
   mismatches.push({i,input:before[i],inputAfterBind:w[i],pin,regularized:regularized[i],bound:actual,graphSum:sum,neighbors:neighbors.slice(0,32),degree:neighbors.length});
  }}
  if(candidate.weights.some((x,i)=>x!==regularized[i]))throw Error('candidate bind not exact independent regularization');
  const mismatchBeforeBind=Array.from(regularized).filter((x,i)=>(x===0)!==(exactPins[i]===1)||(x===1)!==(exactPins[i]===2)).length;
  summary[name]={weightRetain,materialRetain:.01,qualifiedBinding:mismatches.length===0,changedInputs:Array.from(w).filter((x,i)=>x!==before[i]).length,originalRegularizedMismatch:Array.from(originalRegularized).filter((x,i)=>(x===0)!==(exactPins[i]===1)||(x===1)!==(exactPins[i]===2)).length,regularizedMismatch:mismatchBeforeBind,seedRetentionAt3389:[before[3389],originalRegularized[3389],regularized[3389]],boundMismatch:mismatches.length,mismatches:mismatches.slice(0,50),fixedA:Array.from(candidate.weights).filter(x=>x===0).length,fixedB:Array.from(candidate.weights).filter(x=>x===1).length,field:candidate.fieldMethod,clampCount,maxClamp};
  if(!mismatches.length)bindings[name]=candidate;
 }window.__qaDeltBindings=bindings;window.__qaDeltSelect=name=>{if(!bindings[name])throw Error('candidate missing');m.common=bindings[name];request()};return summary;
};

`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Research: source middle deltoid actual high-angle rendering and CPU forward geometry apex diagnostics. Not physical device or qualified correction.',releaseEligible:false,readiness:null,profiles:[],assetLog};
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

  const input=JSON.parse(readFileSync('test-results/deltmid-mask-input/weights.json','utf8'));
  const prior=await page.evaluate(()=>window.__qaDeltMidTest(0,Math.PI*1.25));
  for(const k of ['rest','faces','weights'])assert.equal(createHash('sha256').update(Buffer.from(prior.raw[k],'base64')).digest('hex'),input.sourceRaw[k].sha256,'source mismatch '+k);
  const variants={...input.variants,bothRetention05:input.variants.bothEstimated,bothRetention20:input.variants.bothEstimated,bothRetention100:input.variants.bothEstimated};
  result.bindings=await page.evaluate(v=>window.__qaDeltMidPrepare(v),variants);
  console.log('BIND_DIAGNOSTIC '+JSON.stringify(result.bindings));result.sourceReceiptSHA=input.sourceReceiptSHA;result.origin=input.origin;result.insertionEstimate=input.insertionEstimate;result.variants={};persist();
  for(const name of ['original','originOnly','bothEstimated','bothRetention05','bothRetention20','bothRetention100']){
   if(name!=='original'&&!result.bindings[name]?.qualifiedBinding){console.log('REJECT_BIND '+name);continue}
   await page.evaluate(m=>window.__qaDeltSelect(m),name);const dir=out+'/'+name;mkdirSync(dir,{recursive:true});const profiles=[];
   for(const elev of [0,45,85,90]){
    const yaw=Math.PI*1.25,r=await page.evaluate(([e,y])=>window.__qaDeltMidTest(e,y),[elev,yaw]);const png=Buffer.from(r.png.split(',')[1],'base64');delete r.png;const raw=r.raw;delete r.raw;r.raw={};
    for(const [k,v]of Object.entries(raw)){const b=Buffer.from(v,'base64'),name=elev+'-'+yaw+'-'+k+'.bin';writeFileSync(dir+'/'+name,b);r.raw[k]={name,bytes:b.length,sha256:createHash('sha256').update(b).digest('hex')}}
    r.pngSHA=createHash('sha256').update(png).digest('hex');writeFileSync(dir+'/'+elev+'-'+yaw+'.png',png);assert.equal(r.plane,90);assert.equal(r.axial,0);profiles.push(r);
    console.log('MASK_PILOT '+JSON.stringify({name,elev,smallFace:r.smallFace,largeFace:r.largeFace,fixedA:r.fixedA,fixedB:r.fixedB,extreme:r.extreme.slice(0,2),pngSHA:r.pngSHA}));
    result.variants[name]=profiles;persist();
   }
   writeFileSync(dir+'/result.json',JSON.stringify({readiness:result.readiness,profiles,pageErrors:errors,assetFailures,scope:'Actual source stock mesh, neutral candidate attachment mask only'})+'\n');
  }
  await page.evaluate(()=>window.__qaDeltSelect('original'));
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);assert(Object.keys(result.variants).includes('original'));assert(Object.entries(result.bindings).every(([name,v])=>v.qualifiedBinding===Object.keys(result.variants).includes(name)));
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
// Independent existing source-relative vertex bone-depth checks for additional controlled variants.
for(const name of ['bothRetention05','bothRetention20','bothRetention100']){if(!result.bindings?.[name]?.qualifiedBinding)continue;console.log('EXTRA_DEPTH '+name);execFileSync('python',['research/v077-deltmid-mask-depth-20261226.py',out+'/'+name,'test-results/deltmid-mask-depth/'+name],{stdio:'inherit'})}

