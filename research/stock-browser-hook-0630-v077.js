// Stock-derived source arrays used in CI (not the locally retained precise chart).
// Derive the five poses with the real application solver, no private chart upload.
window.__qa63.loadStock=function(){
 const ids=['v59TrapUpper','v60DeltMid','v60DeltPost'],angles=[87.53125,88,89,89.5,90];qa63Manifest={bones:{},source:{}};
 qa63Mode='stock';qa63Data.clear();const t=performance.now();
 for(const e of angles){
  qa63SetPose(e);const bones={};for(const id of ['clavicle','scapula','humerus'])bones[id]=v58Anchor(id);qa63Manifest.bones[String(e)]=JSON.parse(JSON.stringify(bones));
  for(const id of ids){
   const spec=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,'left');if(!f)throw Error('missing '+id);
   const p=MuscleDeformation.deform(f),idx=m.common.faces;let d=qa63Data.get(id);
   if(!d){const count=p.length/3;if(count>65535||idx.some(i=>i>=count))throw Error('index wrong');d={id,angles,vertices:count,triangles:idx.length/3,positions:new Float32Array(angles.length*p.length),faces:new Uint16Array(idx),xyz:new Float64Array(p.length),acc:new Float64Array(p.length),vf:new Float32Array(p.length),nf:new Float32Array(p.length),g:null,lastA:null,lastMode:null};qa63Data.set(id,d)}
   if(p.length!==d.xyz.length)throw Error('topology changed');d.positions.set(p,angles.indexOf(e)*p.length);
  }
 }
 qa63SetPose(88);
 return {ms:performance.now()-t,ids:[...qa63Data.keys()],bytes:[...qa63Data.values()].reduce((s,d)=>s+d.positions.byteLength+d.faces.byteLength,0),counts:[...qa63Data].map(([id,d])=>({id,vertices:d.vertices,triangles:d.triangles}))};
};
