
window.__qaP53Local={
 async prepare(patch){
  const spec=V60_ALL.find(x=>x.id===patch.id),m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right'),B=f.binding;
  const stock=MuscleDeformation.deform(f),q=stock.slice(),bits=new Uint32Array(q.buffer);
  const start=await qaP53AltSha(stock),faces=await qaP53AltSha(B.faces),rest=await qaP53AltSha(B.rest),weights=await qaP53AltSha(B.weights);
  if(start!==patch.baseSha||faces!==patch.facesSha||rest!==patch.restSha||weights!==patch.weightsSha)throw Error('same source mismatch');
  const fixed=Array.from(B.weights).filter(x=>x===0||x===1).length;if(fixed!==patch.pinCount)throw Error('pin count mismatch');
  for(const [i,x,y,z]of patch.deltaUint32){if(B.weights[i]===0||B.weights[i]===1)throw Error('fixed patch');bits[3*i]=x;bits[3*i+1]=y;bits[3*i+2]=z}
  for(let i=0;i<B.weights.length;i++)if(B.weights[i]===0||B.weights[i]===1)for(let j=0;j<3;j++)if(!Object.is(q[3*i+j],stock[3*i+j]))throw Error('pin changed');
  if(await qaP53AltSha(q)!==patch.candidateSha)throw Error('candidate bits mismatch');
  const a=qaP53AltGPU(q,B.faces);qaP53AltBuffers.local=a.g;delete a.g;return {baseSha:start,candidateSha:patch.candidateSha,facesSha:faces,points:patch.deltaUint32.length,pins:fixed,upload:a}
 }
};
