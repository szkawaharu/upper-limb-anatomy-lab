/* Research only. Split current atlas vertices by exact source-fan connectivity
   inside each original spatial cell. All rest coordinates/face corners and
   original fixed attachment bits remain identical. A diagnostic differential
   graph field is tested, not a production mesh replacement. */
const fs=require('fs'),path=require('path'),vm=require('vm'),crypto=require('crypto'),assert=require('assert');
const W=path.resolve('recovery1227-1930/work'),D=path.resolve('recovery1227-1800/work/dynamic-p90-lat-state1800'),engine=path.resolve('user-review-1222/2300/v7-code-fixture/dist/engine');
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),raw=fs.readFileSync(path.join(D,'lat-state.json')),rec=JSON.parse(raw);
function arr(p,T,sha){let b=fs.readFileSync(p);if(sha)assert.equal(H(b),sha);return new T(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))}
const a=(stem,suf,T)=>arr(path.join(W,stem+suf),T),r=(k,T)=>arr(path.join(D,rec.files[k].name),T,rec.files[k].SHA);
const oldF=r('faces',Uint32Array),oldP=r('rest',Float32Array),oldPose=r('positions',Float32Array),oldW=r('weights',Float32Array),oldM=r('material',globalThis[rec.materialType]),oldL=r('lane',globalThis[rec.laneType]),n=oldW.length;
const rebuiltFaces=a('lat-runtime','.faces.u32',Uint32Array),rebuiltWeights=a('lat-runtime','.weights.f32',Float32Array),rebuiltRest=a('lat-runtime','.positions.f64',Float64Array),renderFaceSource=a('lat-runtime','.first-raw-face.u32',Uint32Array),rawGrid=a('lat-runtime','.raw-to-runtime.u32',Uint32Array),fanF=a('lat-fan','.faces.u32',Uint32Array),fanV=a('lat-fan','.source-vertex.u32',Uint32Array),fanRawFace=a('lat-fan','.source-face.u32',Uint32Array);
assert.equal(rebuiltFaces.length,oldF.length);assert(rebuiltFaces.every((x,i)=>x===oldF[i]));assert(rebuiltWeights.every((x,i)=>Object.is(x,oldW[i])));assert(rebuiltRest.every((x,i)=>Object.is(Math.fround(x),oldP[i])));
const grid=Uint32Array.from(fanV,i=>rawGrid[i]),uf=Int32Array.from(grid,(_,i)=>i);
function root(i){while(uf[i]!==i){uf[i]=uf[uf[i]];i=uf[i]}return i}
for(let j=0;j<fanF.length;j+=3)for(let k=0;k<3;k++){let u=fanF[j+k],v=fanF[j+(k+1)%3];if(grid[u]===grid[v])uf[root(v)]=root(u)}
const rawToFan=new Map(Array.from(fanRawFace,(x,i)=>[x,i])),seen=new Map(),owner=[],sourceGroup=[],splitF=new Uint32Array(oldF.length),missingRaw=[];
function id(g,k){const key=g+'/'+k;let i=seen.get(key);if(i===undefined){i=owner.length;seen.set(key,i);owner.push(g);sourceGroup.push(k)}return i}
for(let f=0;f<renderFaceSource.length;f++){let j=rawToFan.get(renderFaceSource[f]);if(j===undefined){missingRaw.push(renderFaceSource[f]);for(let k=0;k<3;k++)splitF[3*f+k]=id(oldF[3*f+k],'isolated'+f);continue}
 for(let k=0;k<3;k++){const u=fanF[3*j+k],g=oldF[3*f+k];assert.equal(grid[u],g);splitF[3*f+k]=id(g,root(u))}
}
const perGrid=new Uint32Array(n);for(const g of owner)perGrid[g]++;for(let g=0;g<n;g++)if(!perGrid[g]){id(g,'unused');perGrid[g]++}
assert(splitF.every((v,i)=>owner[v]===oldF[i]));
const newN=owner.length,expand=(v,T=v.constructor)=>T.from(owner,i=>v[i]),expand3=(v)=>Float32Array.from({length:3*newN},(_,i)=>v[owner[(i/3)|0]*3+i%3]),P=expand3(oldP),Q=expand3(oldPose),W0=expand(oldW),M0=expand(oldM),L=expand(oldL),fixed=W0.map(x=>x===0||x===1?1:0);
assert(splitF.every((v,i)=>[0,1,2].every(k=>Object.is(P[3*v+k],oldP[3*oldF[i]+k])&&Object.is(Q[3*v+k],oldPose[3*oldF[i]+k]))));
for(const f of ['math.js','fiber-path.js','volume-constraint.js','contact-constraint.js','tendon-deformation.js','muscle-deformation.js','material-coordinates.js'])vm.runInThisContext(fs.readFileSync(path.join(engine,f),'utf8'),{filename:f});
let m=rec.meta;assert(!m.originAt);const B0={rest:P,faces:splitF,weights:W0,lane:L,material:M0,field:{controls:m.field},definition:{id:'v59Lat',tissues:m.definition},reference:m.reference,blendRange:m.blendRange,sheet:m.sheet},state={binding:B0,a:m.a,b:m.b,posed:m.posed,contact:m.contact,originAt:null};
let baseline=MuscleDeformation.deform(state);assert(baseline.every((x,i)=>Object.is(x,Q[i])),'pose reproduction');
const positions=v=>Array.from({length:v.length/3},(_,i)=>Array.from(v.subarray(3*i,3*i+3)));
const originalGraph=MaterialCoordinates.adjacency(positions(oldP),oldF),splitGraph=MaterialCoordinates.adjacency(positions(P),splitF);
function avg(G,v,i){let sum=0;for(let k=G.offsets[i];k<G.offsets[i+1];k++)sum+=G.weights[k]*v[G.indices[k]];return G.offsets[i]===G.offsets[i+1]?v[i]:sum}
function correction(old,v){let d=Float64Array.from(owner,(g,i)=>fixed[i]||perGrid[g]===1?0:avg(splitGraph,v,i)-avg(originalGraph,old,g));let levels=[d];for(let k=0;k<4;k++){d=Float64Array.from(d,(x,i)=>fixed[i]?0:(.65*x+.35*avg(splitGraph,d,i)));levels.push(d)}return levels}
const dw=correction(oldW,W0),dm=correction(oldM,M0),target=[4367,4435,4436,4437,4438,4796,4893,4894,42348,42717,42718,42770,43146,43147,43148,43149,43418,43419,43702],targetSet=new Set(target);
function geom(v){let areas=new Float64Array(splitF.length/3),edges=new Float64Array(splitF.length);for(let k=0;k<splitF.length;k+=3){let i=splitF[k]*3,j=splitF[k+1]*3,l=splitF[k+2]*3;let x=v[j]-v[i],y=v[j+1]-v[i+1],z=v[j+2]-v[i+2],u=v[l]-v[i],t=v[l+1]-v[i+1],w=v[l+2]-v[i+2];areas[k/3]=Math.hypot(y*w-z*t,z*u-x*w,x*t-y*u);edges[k]=Math.hypot(x,y,z);edges[k+1]=Math.hypot(x-u,y-t,z-w);edges[k+2]=Math.hypot(u,t,w)}return {areas,edges}}
const restGeom=geom(P),baseGeom=geom(Q),df=x=>Math.max(.5-x,0)+Math.max(x-2,0);
function rows(before,after,rest,targetFn){let out={before:0,after:0,new:0,worse:0,improved:0,targetBefore:0,targetAfter:0,targetWorse:0};for(let i=0;i<rest.length;i++){if(rest[i]<1e-14)continue;let x=df(before[i]/rest[i]),y=df(after[i]/rest[i]);out.before+=x>0;out.after+=y>0;out.new+=x===0&&y>0;out.worse+=y>x+1e-5;out.improved+=x>y+1e-5;if(targetFn(i)){out.targetBefore+=x;out.targetAfter+=y;out.targetWorse+=y>x+1e-5}}return out}
function topology(F,N){let E=new Map(),p=Int32Array.from({length:N},(_,i)=>i),used=new Uint8Array(N);function rep(x){while(p[x]!==x){p[x]=p[p[x]];x=p[x]}return x}
for(let i=0;i<F.length;i+=3)for(let k=0;k<3;k++){let a=F[i+k],b=F[i+(k+1)%3];used[a]=1;p[rep(a)]=rep(b);let q=Math.min(a,b)*N+Math.max(a,b),e=E.get(q)||[0,0];e[0]++;e[1]+=a<b?1:-1;E.set(q,e)}
let boundary=0,nonmanifold=0,orientation=0;for(let e of E.values()){boundary+=e[0]===1;nonmanifold+=e[0]>2;orientation+=e[1]!==0}return{vertices:N,faces:F.length/3,boundary,nonmanifold,orientation,components:new Set(Array.from(used,(x,i)=>x?rep(i):-1).filter(x=>x>=0)).size}}
const write=(name,v)=>{let b=Buffer.from(v.buffer,v.byteOffset,v.byteLength);fs.writeFileSync(path.join(W,name),b);return H(b)};
const mapping={owner:write('1930-lat-split-owner.u32',Uint32Array.from(owner)),faces:write('1930-lat-split-faces.u32',splitF),rest:write('1930-lat-split-rest.f32',P),before:write('1930-lat-split-before.f32',Q),weights:write('1930-lat-split-weights.f32',W0)},report={scope:'Actual pinned source fan connectivity split; identical original current mesh rest/pose face corners. Graph delta variants static CPU only.',sourceStateSHA:H(raw),old:topology(oldF,n),split:topology(splitF,newN),sourceFanRemovedFaceFallbacks:missingRaw,duplicatedGridCount:Array.from(perGrid).filter(x=>x>1).length,addedVertices:newN-n,exactOriginalFaceCorners:true,exactPoseReproduction:true,mapping,rows:[],releaseReady:false};
const clamp=(x,old)=>old===0||old===1||x===old?old:Math.min(Math.max(old,1-1e-7),Math.max(Math.min(old,1e-7),x));
for(const level of [0,2,4])for(const field of ['weight','material','both'])for(const gain of [.25,1]){
 const w=Float32Array.from(W0,(x,i)=>field==='material'?x:clamp(x+gain*dw[level][i],x)),mat=Float32Array.from(M0,(x,i)=>field==='weight'||fixed[i]?x:Math.min(1,Math.max(0,x+gain*dm[level][i])));
 assert(w.every((x,i)=>!fixed[i]||x===W0[i])&&mat.every((x,i)=>!fixed[i]||x===M0[i]));const q=MuscleDeformation.deform({...state,binding:{...B0,weights:w,material:mat}});assert(q.every(Number.isFinite)&&q.every((x,i)=>!fixed[(i/3)|0]||Object.is(x,Q[i])));const g=geom(q),area=rows(baseGeom.areas,g.areas,restGeom.areas,i=>targetSet.has(i)),edge=rows(baseGeom.edges,g.edges,restGeom.edges,i=>targetSet.has((i/3)|0));let maxMove=0,changed=0;for(let i=0;i<newN;i++){let j=i*3,d=Math.hypot(q[j]-Q[j],q[j+1]-Q[j+1],q[j+2]-Q[j+2])/.00555;maxMove=Math.max(maxMove,d);changed+=d>0}let name='1930-lat-split-'+report.rows.length+'.f32';let row={level,field,gain,area,edge,maxMove,changed,name,sha:write(name,q)};report.rows.push(row);console.log(JSON.stringify(row))
}
fs.writeFileSync(path.join(W,'1930-lat-source-fan-split-result.json'),JSON.stringify(report,null,2));console.log(JSON.stringify({...report,rows:report.rows.length}));
