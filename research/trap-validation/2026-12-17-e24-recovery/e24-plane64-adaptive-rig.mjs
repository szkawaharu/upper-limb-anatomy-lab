import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
for(const id of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames','engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076','engine/convex-contact','engine/shoulder-kinematics'])await import('../preview/'+id+'.js');
const digest=x=>createHash('sha256').update(x).digest('hex');
const raw=readFileSync('../preview/docs/validation/v076/contact-rms/rig-calibration.json');
assert.equal(digest(raw),'128ba4a142da025d3b392923bd18e4c3ab25fff285e1d0c10010afaa7f590c32');
const raw2=readFileSync('dense-midstart-e17-to22-plane61to63-rig-bounds.json');
const raw3=readFileSync('mid-start-e13-to23-plane59to66-rig-bounds.json');
const fixture=JSON.parse(raw),model=new ShoulderKinematics.ShoulderModel(fixture);
const f=model.field,E=f.elevationKnots,P=f.planeKnots;
assert.equal(f.signature,'fnv1a32-6fa804f7');
const plane=64, h0=P.findIndex((v,k)=>v<=plane&&plane<P[k+1]),scale=fixture.scale,rad=Math.PI/180;
assert.ok(h0>=0);
const norm=v=>Math.hypot(...v),sub=(a,b)=>a.map((v,i)=>v-b[i]),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const add=(a,b)=>a.map((v,i)=>v+b[i]),mix=(a,b,t)=>a.map((v,i)=>v*(1-t)+b[i]*t),unit=a=>a.map(v=>v/norm(a));
const align=(a,b)=>dot(a,b)<0?b.map(v=>-v):b;
const gap=(a,b)=>4*Math.asin(Math.min(1,norm(sub(unit(a),align(unit(a),unit(b))))/2));
function slerp(a,b,t){a=unit(a);b=align(a,unit(b));const q=Math.acos(Math.min(1,Math.max(-1,dot(a,b))));
 if(q<1e-5)return unit(mix(a,b,t));const v=Math.sin(q);return unit(a.map((e,i)=>(e*Math.sin((1-t)*q)+b[i]*Math.sin(t*q))/v));}
const {SC,AC}=fixture.landmarks;
const ac=sub(AC,SC).map(v=>v/scale), clavPivot=[-14.91024,-129.66467,1341.37453],
 scapPivot=add(clavPivot,[-ac[0],ac[2],ac[1]]);
const atlas=[['clavicle','FMA13322','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',clavPivot],
 ['scapula','FMA13395','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b',scapPivot]];
const start=23+27/32; const segments=Array.from({length:27},(_,i)=>[23+i/32,23+(i+1)/32]).concat(Array.from({length:10},(_,i)=>[start+i/64,start+(i+1)/64])),rows=[];
function coeff(a,b,c,d,k,K){const h=K[k+1]-K[k],m=k===0?0:(c-a)*h/(K[k+1]-K[k-1]),n=k===K.length-2?0:(d-b)*h/(K[k+2]-K[k]);return [b,m,3*(c-b)-2*m-n,2*(b-c)+m+n];}
const value=([y,m,a,b],t)=>y+t*(m+t*(a+t*b));
function eff(e,c){
 const cell=(p)=>f.values[(Math.max(0,Math.min(E.length-1,e))*P.length+Math.max(0,Math.min(P.length-1,p)))*6+c];
 return value(coeff(cell(h0-1),cell(h0),cell(h0+1),cell(h0+2),h0,P),(plane-P[h0])/(P[h0+1]-P[h0]));
}
function cubic(k,c){return coeff(eff(k-1,c),eff(k,c),eff(k+1,c),eff(k+2,c),k,E);}
const pose=elev=>{const p=model.pose({elev,plane,axial:0,sync:true,fit:true});assert.equal(p.diagnostics.backend,'validated-field');return p;};

const sourceFixture=readFileSync('e23-integer-slider-ci-parts/manifest.json');assert.equal(digest(sourceFixture),'7914d1e72a06aa4ce457dbfdc501b086cbb3e9f9b5714c6565589285a9261b61');
for(const [bone,id,expected,pivot] of atlas){
 const b=readFileSync('atlas/'+id+'.stl');assert.equal(digest(b),expected);
 const faceCount=b.readUInt32LE(80); assert.equal(b.length,84+50*faceCount);
 let radius=0;
 for(let n=0;n<faceCount;n++)for(let j=0;j<3;j++){const o=96+n*50+j*12;radius=Math.max(radius,norm(sub([b.readFloatLE(o),b.readFloatLE(o+4),b.readFloatLE(o+8)],pivot)))}
 const radi=radius+1e-7, scap=bone==='scapula';
 function visit(fromIndex,lo,hi,depth){
   const i=E.findIndex((v,k)=>v<=lo&&hi<=E[k+1]);assert.ok(i>=0);const h=hi-lo,width=E[i+1]-E[i], u=(lo-E[i])/width,v=(hi-E[i])/width;
   const C=Array.from({length:scap?6:3},(_,ci)=>cubic(i,ci));
   const lim=C.map(([,m,a,b])=>{
     const xx=[u,v],p=b===0?Infinity:-a/(3*b);
     if(u<p&&p<v)xx.push(p);
     return [Math.max(...xx.map(t=>Math.abs(m+t*(2*a+3*b*t))))*rad/width+1e-11,Math.max(...[u,v].map(t=>Math.abs(2*a+6*b*t)))*rad/(width*width)+1e-11];
   });
   const accel=q=>q.reduce((s,t)=>s+t[1],0)+q.reduce((s,t)=>s+t[0],0)**2;
   const first=pose(lo).bones[bone],last=pose(hi).bones[bone],theta=gap(first.q,last.q);
   const pivotBoundMm=scap?norm(ac)*h*h*accel(lim.slice(0,3))/8:0;
   const pointBoundMm=pivotBoundMm+radi*(h*h*accel(lim)+theta*theta)/8+1e-8;
   if(pointBoundMm>.004||h>.25){assert.ok(depth<12);const m=(lo+hi)/2;visit(fromIndex,lo,m,depth+1);visit(fromIndex,m,hi,depth+1);return;}
   let sampleMaxMm=0;
   for(let k=0;k<=16;k++){
     const t=k/16,x=lo+t*h,p=pose(x);
     for(let j=0;j<C.length;j++)assert.ok(Math.abs(value(C[j],(x-E[i])/width)-p.parameters[j])<1e-10);
     const a=p.bones[bone];
     sampleMaxMm=Math.max(sampleMaxMm,norm(sub(a.p,mix(first.p,last.p,t)))/scale+radi*2*Math.sin(gap(a.q,slerp(first.q,last.q,t))/2));
   }
   assert.ok(sampleMaxMm<=pointBoundMm);
   rows.push({bone,fromIndex,lo,hi,first,last,pointBoundMm,sampleMaxMm,roundedReserveMm:Math.ceil(pointBoundMm*1000)/1000,radiusMm:radi,atlasSha256:expected});
 }
 for(let k=0;k<segments.length;k++){
  const [lo,hi]=segments[k];
  const breaks=[lo,...E.filter(v=>lo<v&&v<hi),hi];
  for(let j=0;j<breaks.length-1;j++)visit(k,breaks[j],breaks[j+1],0);
 }
}
const summary={plane,segments,fieldSignature:f.signature,fixtureManifestSHA:digest(sourceFixture),guardMethod:'piecewise cubic derivatives plus rigid-rotation and pivot second-derivative chord envelope, with floating-point reserve',rows};
writeFileSync('e24-plane64-adaptive-rig.json',JSON.stringify(summary,null,2)+'\n');
for(const [name] of atlas){const a=rows.filter(x=>x.bone===name);console.log(name,'intervals',a.length,'largestreserve',Math.max(...a.map(x=>x.roundedReserveMm)),'max probe',Math.max(...a.map(x=>x.sampleMaxMm)));}
