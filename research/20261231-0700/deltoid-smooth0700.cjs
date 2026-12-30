'use strict';
const fs=require('fs'),path=require('path'),crypto=require('crypto'),vm=require('vm'),assert=require('assert');
const D=process.cwd(),W=path.resolve('/tmp/deltoid-smooth0700');fs.mkdirSync(W,{recursive:true});
const source=fs.readFileSync(path.join(D,'index.html'),'utf8'),old=JSON.parse(fs.readFileSync('research/20261230-0530/stock-90-source-manifest0530.json')),actual=JSON.parse(fs.readFileSync('research/20261230-0530/stock-seven-source-manifest0530.json'));
const sha=a=>crypto.createHash('sha256').update(a).digest('hex'),git=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),rawBuf=a=>Buffer.from(a.buffer,a.byteOffset,a.byteLength);
for(const file of ['engine/math.js','engine/material-coordinates.js','anatomy/rest-attachments-v076.js','muscle-fiber-v064.js','pectoral-fan-v070.js','engine/fiber-path.js','engine/volume-constraint.js','engine/contact-constraint.js','engine/tendon-deformation.js','anatomy/muscle-definitions.js','anatomy/shoulder-rig-data.js','engine/muscle-deformation.js','serratus-v065.js']){
 const b=fs.readFileSync(path.join(D,file));assert.equal(git(b),require('child_process').execFileSync('git',['ls-tree','HEAD',file],{encoding:'utf8'}).trim().split(/\s+/)[2]);vm.runInThisContext(b.toString(),{filename:file});
}
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],mul=(a,s)=>[a[0]*s,a[1]*s,a[2]*s],dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],len=a=>Math.hypot(...a),clamp=(x,a,b)=>Math.max(a,Math.min(b,x)),smooth=t=>t*t*(3-2*t);
const atlasScale=.00555,SOURCE_ORIGIN=[-14,-72,1341];
function atlasToWorld(p){return [-(p[0]-SOURCE_ORIGIN[0])*atlasScale,1.70+(p[2]-SOURCE_ORIGIN[2])*atlasScale,(p[1]-SOURCE_ORIGIN[1])*atlasScale+.08]}
function extract(name){
 const st=source.indexOf('function '+name+'(');assert(st>=0);let i=source.indexOf('{',st),depth=1;for(let j=i+1;j<source.length;j++){if(source[j]==='{')depth++;if(source[j]==='}')depth--;if(!depth)return source.slice(st,j+1)}throw Error(name)
}
const parts=[],realSurfaceVertices={},realAnchors=Object.fromEntries(Object.entries(ShoulderRigData.landmarks).map(([id,p])=>[id,atlasToWorld(p)])),anchorFor={scapula:'AC',clavicle:'SC',humerus:'GH'};
const funcs=['v58Box','v58Weight','v59PointIndex','v59SegmentDistance','v59PathDistance','v59Weight','v601Weight','v601SmoothWeights','v61FitThorax','v59LocalSamples','v59WeightContext','v60WeightContext','v60Weight','v65BuildSerratus'];
const api=new Function('v57State','realSurfaceVertices','realAnchors','anchorFor','v65Engine','v65GPU','atlasScale','atlasToWorld','add','sub','mul','dot','len','clamp','smooth', 'const V59_MEDIAL=[[-63,-48,1350],[-62,-46,1321],[-80,-47,1223],[-106,-53,1169]].map(atlasToWorld);const V59_SCAP_SPINE=[[-62,-46,1321],[-134,-53,1345],[-137,-92,1342]].map(atlasToWorld);\n'+funcs.map(extract).join('\n')+'\nreturn {'+funcs.join(',')+'}')({parts},realSurfaceVertices,realAnchors,anchorFor,SerratusEngineV065,true,atlasScale,atlasToWorld,add,sub,mul,dot,len,clamp,smooth);
function parse(b,grid){
 const d=new DataView(b.buffer,b.byteOffset,b.byteLength),count=d.getUint32(80,true);assert.equal(d.byteLength,84+50*count);
 const lookup=new Map(),vertices=[],faces=[],counts=[],seen=new Set();
 for(let i=0;i<count;i++){
  const tri=[];for(let j=0;j<3;j++){const k=96+i*50+j*12,p=atlasToWorld([d.getFloat32(k,true),d.getFloat32(k+4,true),d.getFloat32(k+8,true)]),key=grid?p.map(x=>Math.round(x/grid)).join(','):p.map(x=>Math.round(x*50000)).join(',');let n=lookup.get(key);if(n===undefined){n=vertices.length;lookup.set(key,n);vertices.push(p);counts.push(1)}else if(grid){const c=++counts[n],v=vertices[n];for(let a=0;a<3;a++)v[a]+=(p[a]-v[a])/c}tri.push(n)}
  if(!grid)continue;
  if(new Set(tri).size!==3)continue;const key=tri.slice().sort((a,b)=>a-b).join(',');if(!seen.has(key)){seen.add(key);faces.push(...tri)}
 }
 return {vertices,faces,count};
}
const manifest=JSON.parse(source.match(/const V57_MANIFEST=Object.freeze\((\[.*?\])\);/)[1]),ribPoints=[],right912=[],ribReceipt=[];
for(const e of manifest.filter(x=>x.group==='ribs')){
 const b=fs.readFileSync(path.join('/tmp/atlas0530',e.file));assert.equal(git(b),e.sha);assert.equal(b.length,e.bytes);
 const {vertices}=parse(b,null),stride=Math.max(1,Math.ceil(vertices.length/1600)),sample=vertices.filter((_,i)=>i%stride===0);
 parts.push({...e,sample});ribPoints.push(...sample);if(e.side==='right'&&e.level>=9&&e.level<=12)right912.push(...sample);ribReceipt.push({id:e.id,count:vertices.length,sample:sample.length})
}

const bone=fs.readFileSync(path.join('/tmp/atlas0530','FMA13395.stl')),bd=new DataView(bone.buffer,bone.byteOffset,bone.byteLength),ct=bd.getUint32(80,true),bl=new Map(),scap=[];
for(let i=0;i<ct;i++)for(let j=0;j<3;j++){
 const k=96+i*50+j*12,p=sub(atlasToWorld([bd.getFloat32(k,true),bd.getFloat32(k+4,true),bd.getFloat32(k+8,true)]),realAnchors.AC),key=p.map(x=>Math.round(x*50000)).join(',');
 if(!bl.has(key)){bl.set(key,scap.length);scap.push(p)}
}
realSurfaceVertices.scapula=scap;
const specList=new Function(source.slice(source.indexOf('const V58_DEEP='),source.indexOf('const V60_DELT='))+'return V60_ALL;')();
const e=api.v61FitThorax(ribPoints),r0=ShoulderRigData.headSphere.radiusMm*atlasScale,trunk={q:[0,0,0,1],p:[0,0,0],rest:[0,0,0]},ctr=realAnchors.GH;
const sourceD=path.resolve('/tmp/deltoid-smooth0700/reference');fs.mkdirSync(sourceD,{recursive:true});
const archived=JSON.parse(require('zlib').gunzipSync(fs.readFileSync('research/20261230-2330/stock-next-receipt2330.json.gz')));assert(archived.allPassed);
const expectedMap=new Map(archived.poses.map(p=>[p.angle,new Map(Object.entries(p.files).map(([id,r])=>[id,r.sha]))]));
const allRig=JSON.parse(fs.readFileSync('../results/fixed-slab0330.json')).actualRig;const selected=[0,30,60,90,135,171];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)])&&[0].every(x=>expectedMap.has(x)));
const angles=Object.keys(rig).map(Number).sort((a,b)=>a-b),poses=angles.map(angle=>({angle,meta:{angle,plane:90,side:'right',scale:atlasScale,bones:rig[String(angle)]},files:{}}));
const result={scope:'Original CPU modules and actual sampled WebKit bone poses. Source and historical anchor arrays independently matched by SHA; new poses are offline actual-rig replay, not fresh native stock rendering, clinical or real-device test.',poses,source:[],failures:[],releaseReady:false};
const save=(dir,name,b)=>{fs.writeFileSync(path.join(dir,name),b);return {name,sha:sha(b),bytes:b.length}},write=()=>{fs.writeFileSync(path.join(W,'receipt.json'),JSON.stringify(result,null,2));fs.writeFileSync(path.join(sourceD,'receipt.json'),JSON.stringify({source:result.source,allPassed:result.failures.length===0},null,2))};
for(const spec of specList.filter(s=>['v60DeltAnt','v60DeltMid','v60DeltPost'].includes(s.id))){
 const rr=old.poses.find(x=>x.fullPose.elev===90),expected={bones:rr.bones,files:rr.rows.find(x=>x.id===spec.id)},b=fs.readFileSync(path.join('/tmp/atlas0530',spec.file));assert.equal(b.length,spec.bytes);
 const {vertices,faces,count}=parse(b,atlasScale*(spec.id==='v58Serratus'||spec.id==='v59Lat'?1.5:1)),box=api.v58Box(vertices),c=spec.layer?api.v60WeightContext(spec):api.v59WeightContext(spec),oldWeights=vertices.map(p=>spec.layer?api.v60Weight(spec,p,box,c):api.v59Weight(spec,p,box,c)),refined=vertices.map((p,i)=>api.v601Weight(spec,p,box,c,oldWeights[i])),v601Weights=api.v601SmoothWeights(vertices,faces,refined),commonWeights=RestAttachmentsV076.field(spec.id,oldWeights,v601Weights,(values,passes)=>api.v601SmoothWeights(vertices,faces,values,passes));
 const anchor=(id,b)=>id==='trunk'?trunk:b[id],definition=MuscleDefinitions.create(spec,vertices,faces,commonWeights,[anchor(spec.a,expected.bones),anchor(spec.b,expected.bones)]),regional=api.v65BuildSerratus(spec,{vertices,faces},commonWeights),binding=MuscleDeformation.bind(definition,commonWeights,regional),files={};
 const mismatch=[];for(const k of ['rest','faces','weights','lane','material']){
  const f=save(sourceD,spec.id+'-'+k+'.bin',rawBuf(binding[k]));files[k]=f;if(f.sha!==expected.files[k].sha)mismatch.push(k)
 }
 const contact=b=>{
  const k=MuscleDefinitions.configs[spec.id]?.[1];
  if(k==='thorax')return {center:e.c,radii:e.r,scale:atlasScale,proximal:MuscleDefinitions.configs[spec.id]?.[0]==='fan',inMm:2,outMm:6,maxMm:20};
  if(k==='head')return {center:b.p,restCenter:ctr,radii:[r0,r0,r0],scale:atlasScale,inMm:1,outMm:10,maxMm:15,unilateral:true};return null;
 };
 const p0=MuscleDeformation.deform(MuscleDeformation.pose(binding,anchor(spec.a,expected.bones),anchor(spec.b,expected.bones),contact(anchor(spec.b,expected.bones)),null));
 files.positions=save(sourceD,spec.id+'-positions.bin',rawBuf(p0));if(files.positions.sha!==expected.files.positions.sha)mismatch.push('positions');
 console.log('source',spec.id,vertices.length,'mismatch',mismatch,'method',binding.fieldMethod);
 if(mismatch.length){result.failures.push({id:spec.id,source:mismatch});write();continue}
 result.source.push({id:spec.id,scale:atlasScale,vertices:vertices.length,files,bones:expected.bones,bindingMethod:binding.fieldMethod});

 for(const r of poses){
  const bones=r.meta.bones,a=anchor(spec.a,bones),b=anchor(spec.b,bones),state=MuscleDeformation.pose(binding,a,b,contact(b),null),stock=MuscleDeformation.deform(state);
  const stages=['stock','cubic','cubicFD','cubicBal','cubicFDbal','cubicCtrl25','cubicCtrl50','cubicCtrl50bal','cubicCtrl100bal','cubicCtrl50balWide','cubicCtrl100balWide','cubicCtrl50balBase','cubicCtrl100balBase'];const vals=Object.fromEntries(stages.map(n=>[n,new Float32Array(stock.length)]));const diag=[];
  const M=AnatomyMath,P=FiberPath,B=binding;
  // C1 vector-valued Hermite interpolation across the same original
  // six source fiber lanes. The original control positions are interpolated
  // exactly at integer lane coordinates. No attachment weights are altered.
  function cubicLane(cs,l,tension=1){
   const xx=Math.max(0,Math.min(cs.length-1,l)),i=Math.min(cs.length-2,Math.floor(xx)),u=xx-i,u2=u*u,u3=u2*u;
   const at=(j,k)=>cs[Math.max(0,Math.min(cs.length-1,j))][k];
   const slope=(j,k)=>M.mul(M.sub(at(j+1,k),at(j-1,k)),tension*(j===0||j===cs.length-1?1:.5));
   const vals=[],ders=[];
   for(let k=0;k<4;k++){
    const a=at(i,k),b=at(i+1,k),c=slope(i,k),d=slope(i+1,k);
    vals.push(M.add(M.add(M.mul(a,2*u3-3*u2+1),M.mul(c,u3-2*u2+u)),M.add(M.mul(b,-2*u3+3*u2),M.mul(d,u3-u2))));
    ders.push(M.add(M.add(M.mul(a,6*u2-6*u),M.mul(c,3*u2-4*u+1)),M.add(M.mul(b,-6*u2+6*u),M.mul(d,3*u2-2*u))));
   }
   return [vals,ders];
  }
  function smoothFrame(cs,l,t,ref,mode){
   if(mode===0)return P.frame(cs,l,t,ref);
   const [r,dr]=cubicLane(cs,l);
   const T=P.tangent(r,t),tl=M.len(T);if(tl<1e-7)return null;
   const u=M.norm(T);let U;
   if(mode===1)U=P.curve(dr,t);else{
    const l0=Math.max(0,l-.25),l1=Math.min(cs.length-1,l+.25);
    U=M.mul(M.sub(P.curve(cubicLane(cs,l1)[0],t),P.curve(cubicLane(cs,l0)[0],t)),1/Math.max(l1-l0,1e-7));
   }
   let v=M.sub(U,M.mul(u,M.dot(U,u)));const ul=M.len(v);if(ul<1e-7)v=M.sub(ref,M.mul(u,M.dot(ref,u)));if(M.len(v)<1e-7)return null;v=M.norm(v);
   return {c:P.curve(r,t),t:u,u:v,n:M.norm(M.cross(u,v)),tl,ul};
  }

  // Relative SE(3) twist from the original pose; endpoints remain exact.
  const qa=a.q,qb=b.q,qi=[-qa[0],-qa[1],-qa[2],qa[3]],rel0=M.qmul(qi,qb),rel=rel0[3]<0?rel0.map(x=>-x):rel0;
  const sinHalf=Math.hypot(...rel.slice(0,3)),theta=2*Math.atan2(sinHalf,rel[3]),axis=sinHalf>1e-12?rel.slice(0,3).map(x=>x/sinHalf):[1,0,0],om=M.mul(axis,theta);
  const ta=M.sub(a.p,M.qrot(qa,a.rest)),tb=M.sub(b.p,M.qrot(qb,b.rest)),trans=M.qrot(qi,M.sub(tb,ta));
  const c1=M.cross(om,trans),c2=M.cross(om,c1),coef=theta<1e-5?1/12:(1-.5*theta/Math.tan(theta/2))/(theta*theta),vel=M.add(M.sub(trans,M.mul(c1,.5)),M.mul(c2,coef));
  const ov1=M.cross(om,vel),ov2=M.cross(om,ov1);
  const screw=(p,t)=>{if(t<=0)return M.apply(a,p);if(t>=1)return M.apply(b,p);if(theta<1e-7)return M.add(M.apply(a,p),M.qrot(qa,M.mul(trans,t)));const h=theta*t/2,q=[...M.mul(axis,Math.sin(h)),Math.cos(h)],d=M.add(M.add(M.mul(vel,t),M.mul(ov1,(1-Math.cos(theta*t))/(theta*theta))),M.mul(ov2,(theta*t-Math.sin(theta*t))/(theta**3)));return M.add(M.qrot(qa,M.add(M.qrot(q,p),d)),ta)};
  const controls=new Map([[0,state.posed]]);for(const l of [.25,.5,1])controls.set(l,B.field.controls.map((c,i)=>c.map((p,j)=>M.mix(state.posed[i][j],screw(p,M.smooth(B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*j/3)),l))));

  for(let i=0;i<B.weights.length;i++){
   const p=B.rest.subarray(i*3,i*3+3),t=B.weights[i],l=B.lane[i],mt=B.material[i],base=M.mix(M.apply(a,p),M.apply(b,p),t),gate=M.smooth(t/.12)*M.smooth((1-t)/.12),R=P.frame(B.field.controls,l,mt,B.reference),raw=P.frame(state.posed,l,mt,M.qrot(a.q,B.reference));
   function evalStage(materialT,scalesMode,gateWidth,alpha,alignMode,ctrl=0,baseMix=0,sm=0){
    if(t<=0||t>=1)return base;
    const R=smoothFrame(B.field.controls,l,materialT,B.reference,sm),raw=smoothFrame(controls.get(ctrl),l,materialT,M.qrot(a.q,B.reference),sm);if(!R||!raw)return base;
    let S=P.transported(R,raw,a,b,B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*materialT);
    if(alignMode){const q=M.qblendLift(a.q,b.q,M.smooth(materialT));S={...S,t:M.qrot(q,R.t),u:M.qrot(q,R.u),n:M.qrot(q,R.n)}}
    let sc=VolumeConstraint.scales(S.tl/R.tl,raw.ul/Math.max(R.ul,1e-7),B.sheet,TendonDeformation.fraction(t,B.definition.tissues));
    if(scalesMode>0){const l=[Math.log(sc.t),Math.log(sc.u),Math.log(sc.n)].map(x=>x*scalesMode),low=[Math.log(.35),Math.log(.4),Math.log(.4)],hi=[Math.log(2.8),Math.log(2.5),Math.log(1.6)];let x=-3,y=3;for(let z=0;z<48;z++){const m=(x+y)/2,ss=l.map((v,j)=>Math.min(hi[j],Math.max(low[j],v-m))).reduce((a,b)=>a+b,0);if(ss>0)x=m;else y=m}const q=l.map((v,j)=>Math.exp(Math.min(hi[j],Math.max(low[j],v-(x+y)/2))));assert(Math.abs(q[0]*q[1]*q[2]-1)<1e-12);sc={t:q[0],u:q[1],n:q[2]};}

    const off=M.sub(p,R.c),coords=[M.dot(off,R.t),M.dot(off,R.u),M.dot(off,R.n)],candidate=M.add(S.c,M.add(M.add(M.mul(S.t,coords[0]*sc.t),M.mul(S.u,coords[1]*sc.u)),M.mul(S.n,coords[2]*sc.n)));
    return M.mix(M.mix(base,screw(p,t),baseMix),candidate,alpha*M.smooth(t/gateWidth)*M.smooth((1-t)/gateWidth));
   }
   const pre=evalStage(mt,0,.12,1,false),contactPoint=x=>ContactConstraint.project(p,x,t,state.contact);
   const st={stock:contactPoint(pre),cubic:contactPoint(evalStage(mt,0,.12,1,false,0,0,1)),cubicFD:contactPoint(evalStage(mt,0,.12,1,false,0,0,2)),cubicBal:contactPoint(evalStage(mt,.5,.12,1,false,0,0,1)),cubicFDbal:contactPoint(evalStage(mt,.5,.12,1,false,0,0,2)),cubicCtrl25:contactPoint(evalStage(mt,0,.12,1,false,.25,0,1)),cubicCtrl50:contactPoint(evalStage(mt,0,.12,1,false,.5,0,1)),cubicCtrl50bal:contactPoint(evalStage(mt,.5,.12,1,false,.5,0,1)),cubicCtrl100bal:contactPoint(evalStage(mt,.5,.12,1,false,1,0,1)),cubicCtrl50balWide:contactPoint(evalStage(mt,.5,.24,1,false,.5,0,1)),cubicCtrl100balWide:contactPoint(evalStage(mt,.5,.24,1,false,1,0,1)),cubicCtrl50balBase:contactPoint(evalStage(mt,.5,.24,1,false,.5,.5,1)),cubicCtrl100balBase:contactPoint(evalStage(mt,.5,.24,1,false,1,1,1))};
   for(const k of stages)vals[k].set(st[k],i*3);
   if(!R||!raw||t<=0||t>=1){diag.push([t,mt,l,gate,0,0,1,1,1,0,0]);continue;}
   const S=P.transported(R,raw,a,b,mt),sc=VolumeConstraint.scales(S.tl/R.tl,raw.ul/Math.max(R.ul,1e-7),B.sheet,TendonDeformation.fraction(t,B.definition.tissues));
   diag.push([t,mt,l,gate,S.tl/R.tl,raw.ul/Math.max(R.ul,1e-7),sc.t,sc.u,sc.n,M.len(M.sub(pre,base))/atlasScale,M.len(M.sub(st.stock,pre))/atlasScale]);
  }
  let bad=0,max=0,example=[];for(let i=0;i<stock.length;i++)if(stock[i]!==vals.stock[i]){bad++;max=Math.max(max,Math.abs(stock[i]-vals.stock[i]));if(example.length<5)example.push([i,stock[i],vals.stock[i],diag[Math.floor(i/3)]])};console.log('stage reconstruction diff',r.angle,bad,max,JSON.stringify(example));assert.equal(sha(rawBuf(vals.stock)),sha(rawBuf(stock)));
  const root=r.angle<=90?'/tmp/stock-trap0330':'/tmp/stock-trap-high0330';assert.equal(sha(rawBuf(stock)),sha(fs.readFileSync(path.join(root,spec.id+'-'+r.angle+'.f32'))));
  for(const stage of stages)save(W,spec.id+'-'+r.angle+'-'+stage+'.f32',rawBuf(vals[stage]));
  save(W,spec.id+'-'+r.angle+'-diag.f32',rawBuf(Float32Array.from(diag.flat())));
  console.log('STAGE_EXACT',spec.id,r.angle,sha(rawBuf(stock)),diag.length);
 }
}
console.log('COMPLETE',result.source.length,poses.length,result.failures.length)
