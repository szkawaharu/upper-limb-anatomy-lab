
/* Research-only normal binding comparison. The new masks are rest-source
 * geometric virtual fascia coupling hypotheses, not confirmed attachment
 * footprints. Original source geometry and existing exact masks stay intact. */
const qaOriginOldMaterial=window.MaterialCoordinates;
const qaOriginImmutableRegularize=function(values,attachmentWeights,graph,passes=80){const source=Float64Array.from(values);let current=source.slice(),next=new Float64Array(source.length);const {offsets,indices,weights}=graph;for(let n=0;n<passes;n++){for(let i=0;i<source.length;i++){const w=attachmentWeights[i];if(w===0||w===1){next[i]=w;continue}let x=0;for(let k=offsets[i];k<offsets[i+1];k++)x+=current[indices[k]]*weights[k];next[i]=offsets[i+1]>offsets[i] ? .99*x+.01*source[i] : source[i]}[current,next]=[next,current]}return Float32Array.from(current)};
const qaOriginBindImmutable=(def,w)=>{window.MaterialCoordinates=Object.freeze({...qaOriginOldMaterial,regularize:qaOriginImmutableRegularize});try{return MuscleDeformation.bind(def,w)}finally{window.MaterialCoordinates=qaOriginOldMaterial}};
const qaOriginOldBind=v73Binding,qaOriginOldDraw=v73DrawMuscle;let qaOriginInput=null,qaOriginModes={},qaOriginMode='legacy',qaOriginHits=[];
v73Binding=function(spec,parsed){
 const result=qaOriginOldBind(spec,parsed);
 if(spec.id==='v60DeltPost')qaOriginInput={spec,vertices:parsed.data.vertices,faces:parsed.data.faces,weights:Float32Array.from(parsed.commonWeights||parsed.weights),legacy:result};
 return result;
};
v73DrawMuscle=function(spec,m){
 if(spec.id!=='v60DeltPost'||qaOriginMode==='legacy'||v56DrawMirror||v56Side!=='right')return qaOriginOldDraw(spec,m);
 const orig=m.common,binding=qaOriginModes[qaOriginMode];if(!binding)throw Error('missing research binding');
 m.common=binding;try{qaOriginHits.push({mode:qaOriginMode,side:v56Side,vertices:binding.weights.length});return qaOriginOldDraw(spec,m)}finally{m.common=orig}
};
const qaOriginDecode=s=>Uint8Array.from(atob(s),x=>x.charCodeAt(0)).buffer;
const qaOriginHash=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
function qaOriginShape(R,X,F){
 function area(P,a,b,c){a*=3;b*=3;c*=3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];return Math.hypot(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])}
 const edges=new Set();let areaBad=0,maxArea=0,minArea=Infinity,excess=0,edgeBad=0;
 for(let i=0;i<F.length;i+=3){const a=F[i],b=F[i+1],c=F[i+2],r=area(X,a,b,c)/Math.max(area(R,a,b,c),1e-20);if(r<.5||r>2)areaBad++;minArea=Math.min(minArea,r);maxArea=Math.max(maxArea,r);excess+=Math.max(.5-r,0)+Math.max(r-2,0);for(const [u,v]of [[a,b],[b,c],[a,c]])edges.add(Math.min(u,v)+','+Math.max(u,v))}
 for(const k of edges){const [a,b]=k.split(',').map(x=>3*Number(x));const d=P=>Math.hypot(P[a]-P[b],P[a+1]-P[b+1],P[a+2]-P[b+2]);const r=d(X)/Math.max(d(R),1e-20);if(r<.5||r>2)edgeBad++}
 return {areaBad,edgeBad,minAreaRatio:minArea,maxAreaRatio:maxArea,areaExcess:excess}
}
window.__qaOriginBinding={
 status(){return {captured:!!qaOriginInput,legacy:!!v58Meshes.get('v60DeltPost')?.common}},
 async prepare(fields){
  if(!qaOriginInput)throw Error('original pre-regularization parser data not captured');
  const q=qaOriginInput,m=v58Meshes.get('v60DeltPost'),L=q.legacy; if(m.common!==L)throw Error('binding source mismatch');
  if(await qaOriginHash(L.rest)!==fields.sourceRestSHA||await qaOriginHash(L.faces)!==fields.sourceFacesSHA||await qaOriginHash(L.weights)!==fields.sourceRegularizedWeightsSHA)throw Error('actual immutable source mismatch');
  const report={legacyOrigin:0,legacyInsertion:0,rows:[]};for(let i=0;i<L.weights.length;i++){if(L.weights[i]===0)report.legacyOrigin++;if(L.weights[i]===1)report.legacyInsertion++}
  if(report.legacyOrigin!==0||report.legacyInsertion!==235)throw Error('unexpected source masks');
  qaOriginModes.legacy=L;
  for(const f of [{tag:'legacyFixedReg',virtualAnchorCount:0,control:true},...fields.rows]){
   const M=f.control?new Float32Array(q.weights.length).fill(1):new Float32Array(qaOriginDecode(f.multiplierB64));if(M.length!==q.weights.length||(!f.control&&await qaOriginHash(M)!==f.multiplierSHA))throw Error('field identity mismatch');
   const out=Float32Array.from(q.weights,(w,i)=>w===0||w===1?w:w*M[i]);
   const a=v58Anchor(q.spec.a),b=v58Anchor(q.spec.b),def=MuscleDefinitions.create(q.spec,q.vertices,q.faces,out,[a,b]);
   if(!f.control)def.attachments[0]={...def.attachments[0],kind:'estimated-virtual-fascia-coupling',confidence:'research-geometric-proxy-not-measured'};
   def.attachmentFieldSource={method:'rest-only stable scapular crest and source contact proxy',scope:'research only; no direct measured bone footprint',clinicalValidation:false};
   const B=qaOriginBindImmutable(def,out);if(await qaOriginHash(B.rest)!==fields.sourceRestSHA||await qaOriginHash(B.faces)!==fields.sourceFacesSHA)throw Error('source geometry changed');
   let count0=0,count1=0;for(let i=0;i<B.weights.length;i++){if(L.weights[i]===1&&B.weights[i]!==1)throw Error('old insertion changed');if(L.weights[i]===0&&B.weights[i]!==0)throw Error('old origin changed');if(B.weights[i]===0)count0++;if(B.weights[i]===1)count1++;if((M[i]===0)!==(B.weights[i]===0))throw Error('new mask mismatch '+JSON.stringify({i,tag:f.tag,multiplier:M[i],inputBefore:q.weights[i],inputAfter:out[i],legacyWeight:L.weights[i],candidateWeight:B.weights[i]}))}
   if(count0!==f.virtualAnchorCount||count1!==report.legacyInsertion)throw Error('mask count mismatch');
   qaOriginModes[f.tag]=B;
   report.rows.push({tag:f.tag,origin:count0,insertion:count1,fieldMethod:B.fieldMethod,blendRange:B.blendRange,weightSHA:await qaOriginHash(B.weights),inputSHA:await qaOriginHash(out),laneSHA:await qaOriginHash(B.lane),materialSHA:await qaOriginHash(B.material),restSHA:await qaOriginHash(B.rest),faceSHA:await qaOriginHash(B.faces),weightsB64:qaP53B64(B.weights),laneB64:qaP53B64(B.lane),materialB64:qaP53B64(B.material)});
  }return report
 },
 async state(mode){
  const spec=V60_ALL.find(x=>x.id==='v60DeltPost'),m=v58Meshes.get(spec.id),orig=m.common,B=qaOriginModes[mode];if(!B)throw Error('unknown mode');m.common=B;
  try{
   const f=v73MuscleState(spec,m,'right'),p=MuscleDeformation.deform(f);let O=0,I=0,eo=0,ei=0;
   for(let i=0;i<B.weights.length;i++){
    const w=B.weights[i];if(w!==0&&w!==1)continue;
    const a=w===0?f.a:f.b,x=AnatomyMath.apply(a,Array.from(B.rest.subarray(i*3,i*3+3)));const d=Math.hypot(x[0]-p[i*3],x[1]-p[i*3+1],x[2]-p[i*3+2])/atlasScale;
    if(w===0){O++;eo=Math.max(eo,d)}else{I++;ei=Math.max(ei,d)}
   }return {mode,positionSHA:await qaOriginHash(p),positionsB64:qaP53B64(p),originCount:O,insertionCount:I,maxOriginRigidErrorMm:eo,maxInsertionRigidErrorMm:ei,shape:qaOriginShape(B.rest,p,B.faces),bones:qaP53Bones(),fieldMethod:B.fieldMethod};
  }finally{m.common=orig}
 },
 async capture(mode,tint){qaOriginMode=mode;qaOriginHits=[];const result=await __qaP53.capture(tint);qaOriginMode='legacy';return {mode,tint,hits:qaOriginHits.slice(),result}}
};
