'use strict';
const fs=require('fs'),path=require('path'),crypto=require('crypto'),vm=require('vm'),assert=require('assert');
const D=process.cwd(),W=path.resolve('/tmp/trap-field-diagnostic0230');fs.mkdirSync(W,{recursive:true});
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
const sourceD=path.resolve('/tmp/trap-field-diagnostic0230/reference');fs.mkdirSync(sourceD,{recursive:true});
const archived=JSON.parse(require('zlib').gunzipSync(fs.readFileSync('research/20261230-2330/stock-next-receipt2330.json.gz')));assert(archived.allPassed);
const expectedMap=new Map(archived.poses.map(p=>[p.angle,new Map(Object.entries(p.files).map(([id,r])=>[id,r.sha]))]));
const allRig=JSON.parse(fs.readFileSync('../../work0230trap/rig-trap0230.json'));const selected=[0,1.25,30,60,90];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)])&&[0,1.25].every(x=>expectedMap.has(x)));
const angles=Object.keys(rig).map(Number).sort((a,b)=>a-b),poses=angles.map(angle=>({angle,meta:{angle,plane:90,side:'right',scale:atlasScale,bones:rig[String(angle)]},files:{}}));
const result={scope:'Original CPU modules and actual sampled WebKit bone poses. Source and historical anchor arrays independently matched by SHA; new poses are offline actual-rig replay, not fresh native stock rendering, clinical or real-device test.',poses,source:[],failures:[],releaseReady:false};
const save=(dir,name,b)=>{fs.writeFileSync(path.join(dir,name),b);return {name,sha:sha(b),bytes:b.length}},write=()=>{fs.writeFileSync(path.join(W,'receipt.json'),JSON.stringify(result,null,2));fs.writeFileSync(path.join(sourceD,'receipt.json'),JSON.stringify({source:result.source,allPassed:result.failures.length===0},null,2))};
for(const spec of specList.filter(x=>x.id==="v59TrapUpper")){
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
  const bones=r.meta.bones,a=anchor(spec.a,bones),b=anchor(spec.b,bones),p=MuscleDeformation.deform(MuscleDeformation.pose(binding,a,b,contact(b),null)),f=save(W,spec.id+'-'+r.angle+'.f32',rawBuf(p));r.files[spec.id]=f;
  // Same original CPU field and actual stock positions, diagnostic only.
  const oldP=fs.readFileSync('/tmp/stock-trap0230/'+f.name);assert.equal(sha(oldP),f.sha);
  const B=binding,state=MuscleDeformation.pose(B,a,b,contact(b),null),M=AnatomyMath,P=FiberPath;
  const n=B.weights.length,baseOut=new Float32Array(n*3),diag=new Float64Array(n*18);
  const Fgate=fs.readFileSync('../../work0230trap/regularize-pin-gate0230.f32'),pinGate=new Float32Array(Fgate.buffer,Fgate.byteOffset,Fgate.length/4),tests=[2,4,8,16],outs=tests.map(()=>Float32Array.from(p));
  for(let i=0;i<n;i++){
   const t=B.weights[i],l=B.lane[i],mt=B.material[i],v=Array.from(B.rest.subarray(3*i,3*i+3));
   if(t<=0||t>=1||pinGate[i]===0)continue;
   const R=P.frame(B.field.controls,l,mt,B.reference),raw=P.frame(state.posed,l,mt,M.qrot(a.q,B.reference));if(!R||!raw)continue;
   const S=P.transported(R,raw,a,b,B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*mt),tendon=TendonDeformation.fraction(t,B.definition.tissues),sc=VolumeConstraint.scales(S.tl/R.tl,raw.ul/Math.max(R.ul,1e-7),B.sheet,tendon),iso=VolumeConstraint.scales(S.tl/R.tl,1,false,tendon);
   const off=M.sub(v,R.c),coords=[M.dot(off,R.t),M.dot(off,R.u),M.dot(off,R.n)],base=M.mix(M.apply(a,v),M.apply(b,v),t),gate=M.smooth(t/.12)*M.smooth((1-t)/.12);
   for(let k=0;k<tests.length;k++){
    const alpha=(1-M.smooth(M.clamp(R.ul/(tests[k]*atlasScale),0,1)))*pinGate[i];
    if(alpha===0)continue;
    const u=sc.u+(iso.u-sc.u)*alpha,nn=sc.n+(iso.n-sc.n)*alpha;
    const c=M.add(S.c,M.add(M.add(M.mul(S.t,coords[0]*sc.t),M.mul(S.u,coords[1]*u)),M.mul(S.n,coords[2]*nn)));
    const q=ContactConstraint.project(v,M.mix(base,c,gate),t,state.contact);if(!q.every(Number.isFinite))throw Error('nonfinite candidate');outs[k].set(q,3*i);
   }
  }
  tests.forEach((mm,k)=>save(path.resolve('../../work0230trap'),'regularize-'+mm+'-'+r.angle+'.f32',rawBuf(outs[k])));

  for(let i=0;i<n;i++){
   const v=B.rest.subarray(3*i,3*i+3),t=B.weights[i],l=B.lane[i],mt=B.material[i],base=M.mix(M.apply(a,v),M.apply(b,v),t);baseOut.set(base,3*i);
   const R=P.frame(B.field.controls,l,mt,B.reference),raw=P.frame(state.posed,l,mt,M.qrot(a.q,B.reference));let info=[t,l,mt,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0];
   if(R&&raw){const S=P.transported(R,raw,a,b,B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*mt),lift=M.qrot(M.qblendLift(a.q,b.q,M.smooth(B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*mt)),R.t);
    const sc=VolumeConstraint.scales(S.tl/R.tl,raw.ul/Math.max(R.ul,1e-7),B.sheet,TendonDeformation.fraction(t,B.definition.tissues));
    info=[t,l,mt,R.tl,raw.tl,R.ul,raw.ul,M.dot(lift,S.t),sc.t,sc.u,sc.n,...S.t,...S.u,...[M.len(M.sub(Array.from(p.subarray(3*i,3*i+3)),base))]];
   }
   diag.set(info,18*i);
  }
  save(W,'base-'+r.angle+'.f32',rawBuf(baseOut));save(W,'diagnostic-'+r.angle+'.f64',rawBuf(diag));
  const expected=expectedMap.get(r.angle)?.get(spec.id);
  if(expected&&f.sha!==expected){result.failures.push({id:spec.id,angle:r.angle,expected,sha:f.sha});console.log('MISMATCH',spec.id,r.angle)}
 }
 write();console.log('complete poses for',spec.id,poses.length,'fails',result.failures.length);
}
assert.deepEqual(result.source,archived.source.filter(x=>x.id==="v59TrapUpper"));result.allPassed=result.failures.length===0&&result.source.length===1&&poses.every(x=>Object.keys(x.files).length===1);write();console.log('COMPLETE',result.allPassed,result.source.length,poses.length,result.failures.length);
