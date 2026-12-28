
const qaTopoOrig=v73DrawMuscle;let qaTopoMode='ordinary',qaTopoBuffers={},qaTopoHits=[];
v73DrawMuscle=function(spec,m){
 if(qaTopoMode!=='ordinary'&&!v56DrawMirror&&v56Side==='right'&&qaTopoBuffers[spec.id]){
  const g=qaTopoBuffers[spec.id][qaTopoMode];if(!g)throw Error('missing exact topology test buffer');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaTopoHits.push([spec.id,qaTopoMode]);return true
 }return qaTopoOrig(spec,m)
};
const qaTopoDecode=s=>Uint8Array.from(atob(s),x=>x.charCodeAt(0)).buffer;
window.__qaTopo={
 async prepare(items){
  qaTopoMode='ordinary';const result=[];
  for(const p of items){
   const spec=V60_ALL.find(x=>x.id===p.id),m=v58Meshes.get(p.id),f=v73MuscleState(spec,m,'right'),B=f.binding;
   const stock=MuscleDeformation.deform(f);
   for(const [x,y]of [[stock,p.baseSha],[B.faces,p.baseFacesSha],[B.rest,p.baseRestSha],[B.weights,p.baseWeightsSha]])if(await qaP53AltSha(x)!==y)throw Error('source topology lift mismatch '+p.id);
   const q=new Float32Array(qaTopoDecode(p.positionsB64)),faces=new Uint32Array(qaTopoDecode(p.facesB64));
   if(await qaP53AltSha(q)!==p.positionsSha||await qaP53AltSha(faces)!==p.facesSha||q.length!==3*p.vertices||faces.length!==3*p.triangles)throw Error('lift payload mismatch');
   const a=qaP53AltGPU(stock,B.faces),b=qaP53AltGPU(q,faces);qaTopoBuffers[p.id]={stock:a.g,topo:b.g};delete a.g;delete b.g;
   result.push({id:p.id,base:p.baseSha,positions:p.positionsSha,newFaces:p.facesSha,stockUpload:a,topologyUpload:b,fixedRawCount:p.fixedRawCount,centroidFixedErrorMm:p.centroidFixedErrorMm})
  }
  if(result.length!==2)throw Error('must test both meshes');return result
 },
 async capture(mode,tint){
  qaTopoMode=mode;qaTopoHits=[];const result=await __qaP53.capture(tint);return {mode,tint,hits:qaTopoHits.slice(),result}
 }
};