// Diagnostic new-candidate comparison and original source export. All
// candidate geometry only used at the exact prevalidated discrete poses.
let qa0530Corrected=new Map(),qa0530Base=new Map(),qa0530Variant='base';
const qa0530B64=a=>{const u=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let t='';for(let i=0;i<u.length;i+=16384)t+=String.fromCharCode(...u.subarray(i,i+16384));return btoa(t)};
window.__qa0530={
 async load(){qa0530Base=new Map(qa0500Positions);const m=await(await fetch('/payload/corrected-manifest.json')).json();for(const r of m.rows){const b=await(await fetch('/payload/'+r.file)).arrayBuffer();if(await sha1730(b)!==r.sha)throw Error('corrected SHA mismatch');if(await sha1730(qa0530Base.get(r.angle))!==r.baseSHA)throw Error('baseline mismatch');qa0530Corrected.set(r.angle,new Float32Array(b))}return m},
 variant(v){if(v!==qa0530Variant){if(!['base','corrected'].includes(v))throw Error('wrong variant');qa0500Positions=v==='corrected'?qa0530Corrected:qa0530Base;qa0530Variant=v;if(qa0500Trap)qa0500Trap.angle=null}},
 async frame(a,v){this.variant(v);return __qa0500.frame(a,'dual',90)},
 source(){
  const rows=[];
  for(const spec of V60_ALL){const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right');if(!f)throw Error('missing state '+spec.id);
   const b=f.binding,p=MuscleDeformation.deform(f);rows.push({id:spec.id,positions:qa0530B64(p),rest:qa0530B64(b.rest),faces:qa0530B64(b.faces),vertices:p.length/3,facesCount:b.faces.length/3});
  }
  return {fullPose:v56ReadPose(),bones:qa2230Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),rows};
 }
};
