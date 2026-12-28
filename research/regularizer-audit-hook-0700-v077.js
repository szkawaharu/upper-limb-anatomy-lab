
/* Actual original input and output of graph regularization across 17 declared
 * source muscles; corrected computation is read-only, no binding is replaced. */
const qaRegOld=v73Binding;const qaRegSource=new Map();
v73Binding=function(spec,parsed){const result=qaRegOld(spec,parsed);qaRegSource.set(spec.id,{spec,vertices:parsed.data.vertices,faces:parsed.data.faces,input:Float32Array.from(parsed.commonWeights||parsed.weights),original:result});return result};
function qaRegImmutable(values,attachment,graph,passes=80){
 const src=Float64Array.from(values);let a=src.slice(),b=new Float64Array(src.length);
 for(let pass=0;pass<passes;pass++){for(let i=0;i<src.length;i++){const w=attachment[i];if(w===0||w===1){b[i]=w;continue}let x=0;for(let k=graph.offsets[i];k<graph.offsets[i+1];k++)x+=a[graph.indices[k]]*graph.weights[k];b[i]=graph.offsets[i+1]>graph.offsets[i] ? .99*x+.01*src[i] : src[i]}[a,b]=[b,a]}
 return Float32Array.from(a);
}
const qaRegSha=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
window.__qaRegAudit={
 async audit(){
  const graph={offsets:new Uint32Array([0,1,2]),indices:new Uint32Array([1,0]),weights:new Float32Array([1,1])},x=new Float32Array([0,.0005823789979331195]);
  const a=MaterialCoordinates.regularize(x,x,graph),b=qaRegImmutable(x,x,graph);if(a[1]!==0||!(b[1]>0))throw Error('expected exact two-vertex reproducer mismatch');
  const rows=[];
  for(const spec of V60_ALL){
   const t=qaRegSource.get(spec.id);if(!t||!t.original)throw Error('missing exact input '+spec.id);const B=t.original,X=t.input,gr=MaterialCoordinates.adjacency(t.vertices,t.faces),old=MaterialCoordinates.regularize(X,X,gr),now=qaRegImmutable(X,X,gr);
   if(old.length!==B.weights.length||!old.every((w,i)=>Object.is(w,B.weights[i])))throw Error('legacy output mismatch '+spec.id);
   const cnt={inputZero:0,inputOne:0,legacyZero:0,legacyOne:0,immutableZero:0,immutableOne:0,legacyAddedZero:0,legacyAddedOne:0,immutableAddedZero:0,immutableAddedOne:0,legacyLostExact:0,immutableLostExact:0};
   let rms=0,max=0,changed=0;for(let i=0;i<X.length;i++){
    const p=X[i],q=old[i],r=now[i];if(p===0)cnt.inputZero++;if(p===1)cnt.inputOne++;if(q===0){cnt.legacyZero++;if(p!==0)cnt.legacyAddedZero++}if(q===1){cnt.legacyOne++;if(p!==1)cnt.legacyAddedOne++}if(r===0){cnt.immutableZero++;if(p!==0)cnt.immutableAddedZero++}if(r===1){cnt.immutableOne++;if(p!==1)cnt.immutableAddedOne++}if((p===0||p===1)&&q!==p)cnt.legacyLostExact++;if((p===0||p===1)&&r!==p)cnt.immutableLostExact++;const d=Math.abs(q-r);rms+=d*d;max=Math.max(max,d);if(d>1e-6)changed++;
   }
   rows.push({id:spec.id,vertices:X.length,...cnt,changedOver1e6:changed,rmsWeightDifference:Math.sqrt(rms/X.length),maxWeightDifference:max,inputSHA:await qaRegSha(X),legacySHA:await qaRegSha(old),immutableSHA:await qaRegSha(now),inputB64:qaP53B64(X),immutableB64:qaP53B64(now)});
  }return {twoVertex:{input:[...x],legacy:[...a],immutable:[...b]},rows,releaseReady:false}
 }
};
