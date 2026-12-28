
const qaTopoOrig=v73DrawMuscle;let qaTopoMode='ordinary',qaTopoBuffers={},qaTopoHits=[];
v73DrawMuscle=function(spec,m){
 if(qaTopoMode!=='ordinary'&&!v56DrawMirror&&v56Side==='right'&&qaTopoBuffers[spec.id]){
  const g=qaTopoBuffers[spec.id][qaTopoMode];if(!g)throw Error('missing exact direct test buffer');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaTopoHits.push([spec.id,qaTopoMode]);return true
 }return qaTopoOrig(spec,m)
};
const qaTopoDecode=s=>Uint8Array.from(atob(s),x=>x.charCodeAt(0)).buffer;
function qaRawVol(X,F){
 let s=0;for(let i=0;i<F.length;i+=3){const a=3*F[i],b=3*F[i+1],c=3*F[i+2];s+=X[a]*(X[b+1]*X[c+2]-X[b+2]*X[c+1])+X[a+1]*(X[b+2]*X[c]-X[b]*X[c+2])+X[a+2]*(X[b]*X[c+1]-X[b+1]*X[c])}return s/6
}
function qaRawShape(X,Y,F){
 function area(V,a,b,c){a*=3;b*=3;c*=3;const u=[V[b]-V[a],V[b+1]-V[a+1],V[b+2]-V[a+2]],v=[V[c]-V[a],V[c+1]-V[a+1],V[c+2]-V[a+2]];return Math.hypot(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])}
 let areaBad=0,amin=Infinity,amax=0,excess=0,edgeBad=0;const edges=new Set();
 for(let i=0;i<F.length;i+=3){let a=F[i],b=F[i+1],c=F[i+2];let q=area(Y,a,b,c)/Math.max(area(X,a,b,c),1e-20);amin=Math.min(amin,q);amax=Math.max(amax,q);if(q<.5||q>2)areaBad++;excess+=Math.max(.5-q,0)+Math.max(q-2,0);for(const [u,v]of [[a,b],[a,c],[b,c]])edges.add(Math.min(u,v)+','+Math.max(u,v))}
 for(const k of edges){const [a,b]=k.split(',').map(Number).map(x=>3*x);const len=V=>Math.hypot(V[b]-V[a],V[b+1]-V[a+1],V[b+2]-V[a+2]);let q=len(Y)/Math.max(len(X),1e-20);if(q<.5||q>2)edgeBad++}
 return {faces:F.length/3,areaBad,areaExcess:excess,minAreaRatio:amin,maxAreaRatio:amax,edgeBad,signedVolumeRatio:qaRawVol(Y,F)/qaRawVol(X,F)}
}
window.__qaTopo={
 async prepare(items,defs,correction){
  qaTopoMode='ordinary';const result=[];
  for(const p of items){
   const spec=V60_ALL.find(x=>x.id===p.id),m=v58Meshes.get(p.id),f=v73MuscleState(spec,m,'right'),B=f.binding,def=defs.find(x=>x.id===p.id);
   const stock=MuscleDeformation.deform(f);
   for(const [x,y]of [[stock,p.baseSha],[B.faces,p.baseFacesSha],[B.rest,p.baseRestSha],[B.weights,p.baseWeightsSha]])if(await qaP53AltSha(x)!==y)throw Error('source mismatch '+p.id);
   const lift=new Float32Array(qaTopoDecode(p.positionsB64)),faces=new Uint32Array(qaTopoDecode(def.facesB64)),raw=new Float32Array(qaTopoDecode(def.rawRestB64)),map=new Uint32Array(qaTopoDecode(def.mappingB64)),count=new Uint32Array(qaTopoDecode(def.countsB64));
   if(await qaP53AltSha(lift)!==p.positionsSha||await qaP53AltSha(faces)!==p.facesSha||await qaP53AltSha(faces)!==def.rawFacesSha||await qaP53AltSha(raw)!==def.rawRestSha||await qaP53AltSha(map)!==def.clusterMapSha||await qaP53AltSha(count)!==def.countsSha||map.length!==raw.length/3||count.length!==map.length)throw Error('payload mismatch');
   const direct=new Float32Array(raw.length),linear=new Float32Array(raw.length),M=AnatomyMath;const n=B.weights.length,acc=new Float64Array(n*3),cnt=new Float64Array(n);let fixedRaw=0,fixedMax=0;
   for(let i=0;i<map.length;i++){const k=map[i],q=raw.subarray(3*i,3*i+3),w=B.weights[k];if(k>=n)throw Error('map range');const a=MuscleDeformation.point(f,q,w,B.lane[k],B.material[k]);if(!a.every(Number.isFinite))throw Error('nonfinite direct');direct.set(a,i*3);
    const linearP=ContactConstraint.project(q,M.mix(M.apply(f.a,q),M.apply(f.b,q),w),w,f.contact);
    linear.set(w===0||w===1?direct.subarray(3*i,3*i+3):linearP,i*3);
    if(w===0||w===1){const rigid=M.apply(w===0?f.a:f.b,q);fixedMax=Math.max(fixedMax,Math.hypot(...Array.from(rigid,(v,j)=>v-direct[3*i+j]))/atlasScale);fixedRaw++;cnt[k]+=count[i];for(let j=0;j<3;j++)acc[3*k+j]+=direct[3*i+j]*count[i]}
   }
   let centerErr=0,oldFixed=0;for(let k=0;k<n;k++)if(B.weights[k]===0||B.weights[k]===1){oldFixed++;if(!cnt[k])throw Error('fixed raw group absent');centerErr=Math.max(centerErr,Math.hypot(...[0,1,2].map(j=>acc[3*k+j]/cnt[k]-stock[3*k+j]))/atlasScale)}
   if(fixedMax>.0001||centerErr>.0001||fixedRaw!==p.fixedRawCount)throw Error('fixed raw guard '+p.id+' '+fixedMax+' '+centerErr);
   const arrays={stock,topo:lift,direct,linear};let correctedReceipt=null;if(p.id==='v60DeltPost'){if(await qaP53AltSha(linear)!==correction.actualRestSafeBaseSha)throw Error('correction base mismatch');const corrected=new Float32Array(qaTopoDecode(correction.positionsB64));if(corrected.length!==linear.length)throw Error('candidate length');const bits=new Uint32Array(corrected.buffer),oldBits=new Uint32Array(linear.buffer);let changed=0;for(let i=0;i<map.length;i++){let diff=false;for(let j=0;j<3;j++)if(bits[3*i+j]!==oldBits[3*i+j])diff=true;if(diff){changed++;if(B.weights[map[i]]===0||B.weights[map[i]]===1)throw Error('attempted fixed group change')}}if(await qaP53AltSha(corrected)!==correction.candidateSha)throw Error('candidate bytes mismatch');arrays.corrected=corrected;correctedReceipt={sha:correction.candidateSha,changed:changed,shape:qaRawShape(raw,corrected,faces)}}const shapes={stock:qaRawShape(B.rest,stock,B.faces),topo:qaRawShape(raw,lift,faces),direct:qaRawShape(raw,direct,faces),linear:qaRawShape(raw,linear,faces)};const uploads={};qaTopoBuffers[p.id]={};
   for(const [k,v]of Object.entries(arrays)){const a=qaP53AltGPU(v,k==='stock'?B.faces:faces);qaTopoBuffers[p.id][k]=a.g;delete a.g;uploads[k]=a}
   qaTopoBuffers[p.id].postlinear=qaTopoBuffers[p.id][p.id==='v60DeltPost'?'linear':'stock'];qaTopoBuffers[p.id].postcorrected=qaTopoBuffers[p.id][p.id==='v60DeltPost'?'corrected':'stock'];result.push({id:p.id,base:p.baseSha,rawRestSha:def.rawRestSha,newFaces:p.facesSha,shapes,correctedReceipt,uploads,fixedRaw,oldFixed,centroidFixedErrorMm:centerErr,fixedRawRigidErrorMm:fixedMax,directSha:await qaP53AltSha(direct),linearSha:await qaP53AltSha(linear),directB64:qaP53B64(direct),linearB64:qaP53B64(linear)})
  }
  if(result.length!==2)throw Error('both meshes');return result
 },
 async capture(mode,tint){qaTopoMode=mode;qaTopoHits=[];const result=await __qaP53.capture(tint);return {mode,tint,hits:qaTopoHits.slice(),result}}
};