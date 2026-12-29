'use strict';
const fs=require('fs'),path=require('path'),crypto=require('crypto'),vm=require('vm'),assert=require('assert');
const D=process.cwd(),W=path.resolve('/tmp/stock-native0530');fs.mkdirSync(W,{recursive:true});
const source=fs.readFileSync(path.join(D,'index.html'),'utf8'),old=JSON.parse(fs.readFileSync('../stage/research/20261230-0530/stock-90-source-manifest0530.json')),actual=JSON.parse(fs.readFileSync('../stage/research/20261230-0530/stock-seven-source-manifest0530.json'));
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

const prior=JSON.parse(fs.readFileSync('/tmp/stock-native0530/receipt.json'));assert(prior.allPassed&&prior.source.length===17&&prior.poses.length===97);
const dense=JSON.parse(fs.readFileSync('/tmp/rig1280530.json'));assert(dense.rows.length===385);const rig=new Map(dense.rows.map(r=>[r.elev,r.bones]));
const out=path.resolve(process.env.STOCK_QUARTER_RESULT||'../../work0600/stage/research/20261230-0600/stock-quarter-deviation0600.json');
let result={scope:'Actual original CPU nonlinear stock deformation at 288 quarter native poses, source binding and endpoint hashes verified. Maximum position difference from exact original native endpoint chord. Sampled, not proof of full continuous nonlinear path.',priorReceiptSHA:sha(fs.readFileSync('/tmp/stock-native0530/receipt.json')),rows:[],releaseReady:false};if(fs.existsSync(out)){let prev=JSON.parse(fs.readFileSync(out));assert.equal(prev.priorReceiptSHA,result.priorReceiptSHA);assert(prev.rows.every(r=>r.quarterPoses===288&&r.sourceSHAExact&&r.nativeEndpointHashes===97));result=prev;console.log('resume completed muscles',prev.rows.length);}
for(const spec of specList){
 if(['v59TrapUpper','v59Lat'].includes(spec.id)||result.rows.some(r=>r.muscle===spec.id))continue;
 const rr=old.poses.find(x=>x.fullPose.elev===90),expected={bones:rr.bones,files:rr.rows.find(x=>x.id===spec.id)},b=fs.readFileSync(path.join('/tmp/atlas0530',spec.file));assert.equal(b.length,spec.bytes);
 const {vertices,faces,count}=parse(b,atlasScale*(spec.id==='v58Serratus'||spec.id==='v59Lat'?1.5:1)),box=api.v58Box(vertices),c=spec.layer?api.v60WeightContext(spec):api.v59WeightContext(spec),oldWeights=vertices.map(p=>spec.layer?api.v60Weight(spec,p,box,c):api.v59Weight(spec,p,box,c)),refined=vertices.map((p,i)=>api.v601Weight(spec,p,box,c,oldWeights[i])),v601Weights=api.v601SmoothWeights(vertices,faces,refined),commonWeights=RestAttachmentsV076.field(spec.id,oldWeights,v601Weights,(values,passes)=>api.v601SmoothWeights(vertices,faces,values,passes));
 const anchor=(id,b)=>id==='trunk'?trunk:b[id],definition=MuscleDefinitions.create(spec,vertices,faces,commonWeights,[anchor(spec.a,expected.bones),anchor(spec.b,expected.bones)]),regional=api.v65BuildSerratus(spec,{vertices,faces},commonWeights),binding=MuscleDeformation.bind(definition,commonWeights,regional);
 for(const k of ['rest','faces','weights','lane','material'])assert.equal(sha(rawBuf(binding[k])),expected.files[k].sha);
 const contact=b=>{const k=MuscleDefinitions.configs[spec.id]?.[1];if(k==='thorax')return {center:e.c,radii:e.r,scale:atlasScale,proximal:MuscleDefinitions.configs[spec.id]?.[0]==='fan',inMm:2,outMm:6,maxMm:20};if(k==='head')return {center:b.p,restCenter:ctr,radii:[r0,r0,r0],scale:atlasScale,inMm:1,outMm:10,maxMm:15,unilateral:true};return null;};
 const pose=b=>MuscleDeformation.deform(MuscleDeformation.pose(binding,anchor(spec.a,b),anchor(spec.b,b),contact(anchor(spec.b,b)),null));
 assert.equal(sha(rawBuf(pose(expected.bones))),expected.files.positions.sha);
 const arr=prior.poses.map(p=>{let f=p.files[spec.id],raw=fs.readFileSync(path.join('/tmp/stock-native0530',f.name));assert.equal(sha(raw),f.sha);return new Float32Array(raw.buffer.slice(raw.byteOffset,raw.byteOffset+raw.byteLength))});
 let row={muscle:spec.id,vertices:vertices.length,sourceSHAExact:true,nativeEndpointHashes:arr.length,quarterPoses:0,maxDeviationMm:0,maxAt:null,intervalMax:[]};
 for(let i=0;i<96;i++){const a=arr[i],b=arr[i+1];let im=0;for(let j=1;j<=3;j++){let t=j/4,angle=87+(i+t)/32,p=pose(rig.get(angle));assert.equal(p.length,a.length);for(let k=0;k<p.length;k+=3){const dx=p[k]-((1-t)*a[k]+t*b[k]),dy=p[k+1]-((1-t)*a[k+1]+t*b[k+1]),dz=p[k+2]-((1-t)*a[k+2]+t*b[k+2]),d=Math.sqrt(dx*dx+dy*dy+dz*dz)/atlasScale;if(d>row.maxDeviationMm){row.maxDeviationMm=d;row.maxAt={angle,vertex:k/3}}if(d>im)im=d}row.quarterPoses++}row.intervalMax.push(im)}
 result.rows.push(row);console.log(spec.id,row.maxDeviationMm,row.maxAt);fs.writeFileSync(out,JSON.stringify(result,null,2));
}
result.complete=result.rows.length===15;result.maxDeviationMm=Math.max(...result.rows.map(r=>r.maxDeviationMm));fs.writeFileSync(out,JSON.stringify(result,null,2));console.log('COMPLETE',result.complete,result.maxDeviationMm);
