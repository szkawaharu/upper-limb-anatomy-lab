import assert from 'node:assert/strict';
import {readFile,writeFile,unlink} from 'node:fs/promises';
import {chromium,devices} from 'playwright';

const dir='test-results/trap-same-model';
const diagnostic='_site/trap-switch-test.html';
const html=await readFile('_site/index.html','utf8');
const anchor='v76InitDiagnostics();initMuscleHighlight();';
assert.equal(html.split(anchor).length,2);
const probe=`
// Test page only. No override is staged for the distributable build.
let v77EdgeTrialOn=false,v77EdgeTrialRendered=false,v77EdgeTrialGeometry=null;
const v77EdgeTrialEnabled=()=>v77EdgeTrialOn&&v77TrapRef&&$('normalTrapEnable').checked&&v73Enabled()&&realReady&&
  !v56DrawMirror&&v56Side==='right'&&settings.sync&&settings.plane===0&&
  settings.axial===0&&v73NeckAngleValue()===0&&Number.isFinite(settings.elev)&&settings.elev>9;
function v77EdgeBase(pose,i){
 const B=pose.binding,p=B.rest.subarray(3*i,3*i+3),t=B.weights[i],A=AnatomyMath;
 const a=pose.originAt?pose.originAt(p):pose.a;
 const skin=A.mix(A.apply(a,p),A.apply(pose.b,p),t);
 return t>0&&t<1?ContactConstraint.project(p,skin,t,pose.contact):skin;
}
function v77EdgeTrialDraw(spec,m){
 if(spec.id!=='v59TrapUpper'||!m.common||!v77EdgeTrialEnabled())return false;
 const pose=v73MuscleState(spec,m,'right');
 if(!pose)return false;
 if(v77EdgeTrialGeometry?.key!==pose.key){
  const vertices=Array.from({length:pose.binding.weights.length},(_,i)=>v77EdgeBase(pose,i));
  if(v77EdgeTrialGeometry)v76DeleteGeometry(v77EdgeTrialGeometry.g);
  v77EdgeTrialGeometry=null;
  const g=gpu(mesh(vertices,pose.binding.faces));
  v77EdgeTrialGeometry={key:pose.key,g};
 }
 gl.useProgram(program);
 drawPart(v77EdgeTrialGeometry.g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
 v77EdgeTrialRendered=true;return true;
}
function v77EdgeTrialFinish(){
 if(!v77EdgeTrialRendered&&v77EdgeTrialGeometry){
  v76DeleteGeometry(v77EdgeTrialGeometry.g);v77EdgeTrialGeometry=null;
 }
}
window.__trapEdgeContactSample=()=>{
 const angle=settings.elev;
 const spec=V60_ALL.find(s=>s.id==='v59TrapUpper'),m=v58Meshes.get(spec.id);
 const pose=m?.common&&v73MuscleState(spec,m,'right');
 if(!pose||!realReady||v56Side!=='right'||settings.plane!==0||settings.axial!==0||v73NeckAngleValue()!==0)throw Error('Unexpected contact pose');
 return {angle,scale:atlasScale, atlasOrigin:atlasToWorld([0,0,0]),
   positions:Array.from({length:pose.binding.weights.length},(_,i)=>v77EdgeBase(pose,i)).flat(),
   ...(angle===0?{faces:Array.from(pose.binding.faces),fixed:Array.from(pose.binding.weights).flatMap((w,i)=>w===0||w===1?[i]:[])}:{}),
   bones:Object.fromEntries(['clavicle','scapula'].map(name=>[name,v58Anchor(name)])),
   drawn:v77EdgeTrialRendered,qualified:v77TrapRendered};
};
window.__trapEdgeTrial=(enable)=>{
 if(typeof enable==='boolean'){v77EdgeTrialOn=enable;request();}
 return {on:v77EdgeTrialOn,rendered:v77EdgeTrialRendered,angle:settings.elev,
   qualified:!!v77TrapRendered};
};
window.__trapBoundaryProbe=()=>{
 if(!realReady||!v73Enabled()||SOFTWARE||v56Side!=='right'||!v77TrapRef)return null;
 const spec=V60_ALL.find(s=>s.id==='v59TrapUpper'),m=v58Meshes.get(spec.id);
 const pose=m?.common&&v73MuscleState(spec,m,'right');
 if(!pose)return null;
 const angle=settings.elev,legacy=Array.from(MuscleDeformation.deform(pose));
 let variants=null;
 if([0,5,9,10].includes(angle)){
  const B=pose.binding,base=[],bounded=[],noContact=[],fixed=[];
  const A=AnatomyMath,free={...pose,contact:null};
  for(let i=0;i<B.weights.length;i++){
   const p=B.rest.subarray(3*i,3*i+3),t=B.weights[i],a=pose.originAt?pose.originAt(p):pose.a;
   const skin=A.mix(A.apply(a,p),A.apply(pose.b,p),t);
   const field=MuscleDeformation.point(free,p,t,B.lane[i],B.material[i]);
   const offset=A.sub(field,skin),magnitude=A.len(offset),limit=2*atlasScale;
   const controlled=A.add(skin,A.mul(offset,magnitude>limit?limit/magnitude:1));
   const applyContact=x=>ContactConstraint.project(p,x,t,pose.contact);
   const active=t>0&&t<1;
   if(!active)fixed.push(i);
   const original=legacy.slice(3*i,3*i+3);
   noContact.push(...field);
   base.push(...(active?v77EdgeBase(pose,i):original));
   bounded.push(...(active?applyContact(controlled):original));
  }
  variants={base,bounded,noContact,fixed,faces:angle===0?Array.from(B.faces):null,contact:!!pose.contact};
 }
 return {angle,legacy,variants,scale:atlasScale,
   rendered:v77TrapRendered,cacheAngle:v77TrapCache?.angle??null,
   verified:angle<=9?v77TrapRef.geometry(angle).vertices.flat():null};
};
`;
let instrumented=html;
const inject=(from,to)=>{
 assert.equal(instrumented.split(from).length,2,'Missing or ambiguous test injection: '+from);
 instrumented=instrumented.replace(from,()=>to);
};
inject(anchor,probe+anchor);
inject('  if(v77TrapDraw(spec))continue;', '  if(v77EdgeTrialDraw(spec,m))continue;\n  if(v77TrapDraw(spec))continue;');
inject(' v77TrapRendered=false;v76NormalRendered=false;',' v77EdgeTrialRendered=false;v77TrapRendered=false;v76NormalRendered=false;');
inject(' v77TrapFinishFrame();',' v77EdgeTrialFinish();v77TrapFinishFrame();');
await writeFile(diagnostic,instrumented,{flag:'wx'});

function tree(points, indices, depth=0){
 if(!indices.length)return null;
 const axis=depth%3;
 indices.sort((a,b)=>points[3*a+axis]-points[3*b+axis]||a-b);
 const half=indices.length>>1;
 return {i:indices[half],axis,left:tree(points,indices.slice(0,half),depth+1),right:tree(points,indices.slice(half+1),depth+1)};
}
function nearest(from,to,scale){
 const t=tree(to,Array.from({length:to.length/3},(_,i)=>i));
 const d=[];
 for(let i=0;i<from.length;i+=3){
  let least=Infinity,best=-1;
  const visit=n=>{
   if(!n)return;
   const k=3*n.i,dx=from[i]-to[k],dy=from[i+1]-to[k+1],dz=from[i+2]-to[k+2];
   const d2=dx*dx+dy*dy+dz*dz;
   if(d2<least||(d2===least&&n.i<best)){least=d2;best=n.i;}
   const offset=from[i+n.axis]-to[k+n.axis];
   visit(offset<0?n.left:n.right);
   if(offset*offset<=least)visit(offset<0?n.right:n.left);
  };
  visit(t);d.push({mm:Math.sqrt(least)/scale,target:best});
 }
 return d;
}
function stats(d){
 assert.ok(d.length>0&&d.every(Number.isFinite));
 d.sort((a,b)=>a-b);
 const q=p=>d[Math.floor(p*(d.length-1))];
 return {count:d.length,medianMm:q(.5),p95Mm:q(.95),p99Mm:q(.99),maxMm:q(1)};
}
function point(v,i){return v.slice(3*i,3*i+3);}
function regionalDistance(ar,br,an,bn,scale){
 const baseline=nearest(ar,br,scale),back=nearest(br,ar,scale),posed=nearest(an,bn,scale);
 const widths=ar.reduce((o,x,i)=>(o[i%3]=[Math.min(o[i%3][0],x),Math.max(o[i%3][1],x)],o),Array.from({length:3},()=>[Infinity,-Infinity]));
 const where=i=>point(ar,i).map((x,k)=>(x-widths[k][0])/(widths[k][1]-widths[k][0]));
 const ranked=posed.map((p,i)=>({i,...p})).sort((a,b)=>b.mm-a.mm||a.i-b.i);
 const worst=ranked.slice(0,25).map(({i,target,mm})=>({
   vertex:i,nearestPosedVertex:target,posedNearestMm:mm,
   neutralRelativeXYZ:where(i),
   neutralNearestMm:baseline[i].mm,neutralNearestVertex:baseline[i].target,
   neutralPairPoseMm:Math.hypot(...point(an,i).map((x,k)=>x-bn[3*baseline[i].target+k]))/scale,
 }));
 const close=baseline.flatMap(({mm,target},i)=>mm<=.15&&back[target].target===i?[[i,target]]:[]);
 assert.ok(close.length>=1000,'Not enough tightly registered neutral mutual neighbors');
 const mutualNeutralPairs=stats(close.map(([i,j])=>Math.hypot(...point(an,i).map((x,k)=>x-bn[3*j+k]))/scale));
 const centers=[.25,.5,.75];
 const bands={};
 for(let k=0;k<3;k++){
  const rows=[[],[],[],[]];
  for(let i=0;i<posed.length;i++)rows[centers.filter(t=>where(i)[k]>=t).length].push(posed[i].mm);
  bands['xyz'[k]]=rows.map(r=>r.length?stats(r):null);
 }
 return {centers,normalizedNeutralBoundsXYZ:widths,worst,mutualNeutralPairs,quartileBandsXYZ:bands};
}

let b;
try {
 b=await chromium.launch({args:['--enable-unsafe-swiftshader','--use-angle=swiftshader']});
 const p=await b.newPage(devices['iPhone 13']);
 await p.goto('http://127.0.0.1:8730/trap-switch-test.html',{waitUntil:'domcontentloaded'});
 await p.waitForFunction(()=>typeof window.__trapBoundaryProbe==='function');
 const change=(id,value)=>p.locator('#'+id).evaluate((x,v)=>{
  if(typeof v==='boolean')x.checked=v;else x.value=String(v);
  x.dispatchEvent(new Event('input',{bubbles:true}));
  x.dispatchEvent(new Event('change',{bubbles:true}));
 },value);
 await change('normalTrapEnable',true);
 await p.waitForFunction(()=>window.__labNormalTrapReference().rendered,{},{timeout:90000});
 // The legacy comparison uses the exact CPU deformation implementation,
 // independent of the display by default using the GPU.
 const snapshots=[];
 for(const angle of [0,1,3,5,7,8,9,10,9]){
  await change('elev',angle);
  await p.waitForFunction(a=>{
   const s=window.__labNormalTrapReference();
   return a<=9?(s.rendered&&s.angle===a):!s.rendered&&s.angle===null;
  },angle,{timeout:20000});
  const sample=await p.evaluate(()=>window.__trapBoundaryProbe());
  assert.equal(sample?.angle,angle);
  assert.equal(sample.scale,.00555);
  assert.ok(sample.legacy.length>0&&sample.legacy.length%3===0&&sample.legacy.every(Number.isFinite));
  if(angle<=9)assert.ok(sample.verified.length===23187*3&&sample.verified.every(Number.isFinite));
  snapshots.push(sample);
 }
 const [z,one,three,five,seven,e,n,t,back]=snapshots;
 assert.deepEqual(back.verified,n.verified);
 assert.deepEqual(back.legacy,n.legacy);
 // Sample beyond the extension endpoint before enabling any candidate renderer.
 const later=[];
 for(const angle of [11,12,15,20,30]){
   await change('elev',angle);
   await p.waitForFunction(a=>{
     const s=window.__trapBoundaryProbe();
     return s?.angle===a&&!s.rendered&&s.verified===null;
   },angle,{timeout:20000});
   const sample=await p.evaluate(()=>window.__trapBoundaryProbe());
   assert.equal(sample.angle,angle);
   assert.equal(sample.scale,z.scale);
   assert.equal(sample.legacy.length,z.legacy.length);
   assert.ok(sample.legacy.every(Number.isFinite));
   later.push({angle,scale:sample.scale,positions:sample.legacy});
 }
 const measure=(label,a,bb)=>({label,forward:stats(nearest(a,bb,n.scale).map(x=>x.mm)),reverse:stats(nearest(bb,a,n.scale).map(x=>x.mm))});
 const edgeRatios=(rest,now,faces)=>{
   const d=[];
   for(let i=0;i<faces.length;i+=3)for(let j=0;j<3;j++){
    const ia=3*faces[i+j],ib=3*faces[i+((j+1)%3)];
    const edge=p=>Math.hypot(p[ia]-p[ib],p[ia+1]-p[ib+1],p[ia+2]-p[ib+2]);
    const base=edge(rest);
    if(base>1e-6)d.push(edge(now)/base);
   }
   const s=stats(d);
   return {count:s.count,median:s.medianMm,p95:s.p95Mm,p99:s.p99Mm,max:s.maxMm};
 };
 const alternatives={};
 for(const p of [five,n,t]){
   const {variants:v}=p;
   for(const key of ['base','bounded','noContact']){
    assert.equal(v[key].length,p.legacy.length);
    assert.ok(v[key].every(Number.isFinite));
    for(const i of v.fixed)assert.ok(point(v[key],i).every((x,k)=>Math.abs(x-p.legacy[3*i+k])<1e-6));
   }
   const edges=shape=>edgeRatios(z.legacy,shape,z.variants.faces);
   alternatives[p.angle]={
     fixedVertices:v.fixed.length,
     contactEnabled:v.contact,
     noContactDeltaMaxMm:v.noContact.reduce((max,x,i)=>Math.max(max,Math.abs(x-p.legacy[i])/p.scale),0),
     edgeStretch:{legacy:edges(p.legacy),base:edges(v.base),bounded2Mm:edges(v.bounded)},
     ...(p.verified?{samePose:[
       measure('legacy vs verified',p.legacy,p.verified),
       measure('base vs verified',v.base,p.verified),
       measure('bounded vs verified',v.bounded,p.verified),
     ]}:{actualSwitch:[
       measure('verified 9° to legacy 10°',n.verified,p.legacy),
       measure('verified 9° to base 10°',n.verified,v.base),
       measure('verified 9° to bounded 10°',n.verified,v.bounded),
     ]}),
   };
 }
 const report={schema:'v077/trap-switch-nearest-vertex/1',diagnosticOnly:true,
   methodology:'bidirectional nearest surface-vertex distances in model mm; not continuous surface distance, collision certification or actual device result',
   comparisons:[
    ...[z,one,three,five,seven,e].map(p=>measure(p.angle+'°: verified vs legacy',p.verified,p.legacy)),
    measure('9°: verified vs legacy, exact same angle',n.verified,n.legacy),
    measure('verified motion: 8° to 9°',e.verified,n.verified),
    measure('legacy motion: 9° to 10°',n.legacy,t.legacy),
    measure('mixed display: verified 9° to legacy 10°',n.verified,t.legacy),
   ],
   edgeVariantsDiagnosticOnly:alternatives,
   regionNote:'Neutral mutual nearest pairs below 0.15 model mm are diagnostics, not anatomical point correspondences. XYZ quartiles are neutral bounding-box fractions.',
   switchLocalization:{
    verifiedToLegacy:regionalDistance(z.verified,z.legacy,n.verified,n.legacy,n.scale),
    legacyToVerified:regionalDistance(z.legacy,z.verified,n.legacy,n.verified,n.scale),
   }};
 // Compare the measured base with the actual same-scene renderer. This is
 // an internal trial only; it makes no broader contact or volume claim.
 await p.evaluate(()=>window.__trapEdgeTrial(true));
 for(const [angle,on,verified] of [[10,true,false],[11,true,false],[30,true,false],[9,false,true],[10,true,false]]){
  await change('elev',angle);
  await p.waitForFunction(([a,b,c])=>{
   const s=window.__trapEdgeTrial();return s.angle===a&&s.rendered===b&&s.qualified===c;
  },[angle,on,verified],{timeout:20000});
 }
 await change('plane',10);
 await p.waitForFunction(()=>!window.__trapEdgeTrial().rendered);
 await change('plane',0);
 await p.waitForFunction(()=>window.__trapEdgeTrial().rendered);
 await change('v59TrapUpper',false);
 await p.waitForFunction(()=>!window.__trapEdgeTrial().rendered);
 await p.evaluate(()=>window.__trapEdgeTrial(false));
 // Freeze the actual candidate vertices and bone transforms before contact QA.
 await change('v59TrapUpper',true);
 await p.evaluate(()=>window.__trapEdgeTrial(true));
 const samples=[];
 for(const angle of [0,9,10,11,30]){
  await change('elev',angle);
  await p.waitForFunction(a=>{
   const r=window.__trapEdgeTrial();return r.angle===a&&(a>9?r.rendered:r.qualified);
  },angle,{timeout:20000});
  samples.push(await p.evaluate(()=>window.__trapEdgeContactSample()));
 }
 // Retain the existing contact-screen input unchanged. The additional
 // snapshots are for same-point surface diagnostics, not contact approval.
 assert.deepEqual(samples[0].faces,z.variants.faces);
 const legacyFrames=[z,e,n,t].map(({angle,legacy,rendered,scale})=>{
   assert.equal(legacy.length,13455*3);
   assert.equal(Boolean(rendered),angle<=9);
   return {angle,scale,verifiedWasRendered:Boolean(rendered),positions:legacy};
 });
 await writeFile(dir+'/edge-contact-input.json',JSON.stringify({
   schema:'v077/edge-contact-input/1',samples,
   legacyReference:{schema:'v077/legacy-cpu-surface-samples/1',diagnosticOnly:true,
     description:'Browser CPU evaluation of the legacy deformation; not GPU readback or a deployment artifact',
     frames:legacyFrames,laterFrames:later},
 })+'\n');
 report.edgeTrialRendered={posesDegrees:[10,11,30,9,10],testedExcludedPlaneDegrees:10,
  hiddenRespected:true,productionAccepted:false};
 await writeFile(dir+'/boundary-report.json',JSON.stringify(report,null,2)+'\n');
 console.log('V077_TRAP_SWITCH_DIAGNOSTIC',JSON.stringify({...report,switchLocalization:
   Object.fromEntries(Object.entries(report.switchLocalization).map(([k,v])=>[k,{
     worst:v.worst.slice(0,3),mutualNeutralPairs:v.mutualNeutralPairs,quartileBandsXYZ:v.quartileBandsXYZ,
   }]))}));
} finally {
 await b?.close();
 await unlink(diagnostic);
}
