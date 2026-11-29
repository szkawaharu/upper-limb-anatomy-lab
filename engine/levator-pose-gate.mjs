// Strict opt-in compatibility gate for the experimental stored levator path.
// Matching user control angles is insufficient: require the actual five bone
// transforms at an audited knot, the canonical right side and atlas mapping.
// No automatic substitution for unsupported poses or unvalidated interpolation.
const keys=['C1','C2','C3','C4','scapula'];
const finite=(v,n)=>Array.isArray(v)&&v.length===n&&v.every(Number.isFinite);
const norm=v=>Math.hypot(...v);
function distance(a,b){return norm(a.map((x,i)=>x-b[i]));}
function sameTransform(a,b,s){
  if(!a||!b||!finite(a.q,4)||!finite(b.q,4)||!finite(a.p,3)||!finite(b.p,3)||!finite(a.rest,3)||!finite(b.rest,3))return false;
  if(Math.abs(norm(a.q)-1)>1e-8||Math.abs(norm(b.q)-1)>1e-8)return false;
  const qa=a.q.map(x=>x/norm(a.q)),qb=b.q.map(x=>x/norm(b.q));
  const chord=Math.min(distance(qa,qb),distance(qa,qb.map(x=>-x)));
  return chord<=1e-9&&distance(a.p,b.p)/s<=1e-6&&distance(a.rest,b.rest)/s<=1e-6;
}
export function createLevatorPoseGate(m){
  if(!m||m.schema!=='levator-stored-surface-v1'||m.experimental!==true||m.productAccepted!==false||
     !Array.isArray(m.boneFrames)||m.boneFrames.length!==m.frameIndices?.length||
     !Number.isFinite(m.scale)||m.scale<=0||!finite(m.sourceOrigin,3))throw new Error('Missing reference bone frames');
  const frames=new Map();
  m.boneFrames.forEach((f,i)=>{
    if(f.index!==m.frameIndices[i]||!Number.isFinite(f.plane)||typeof f.backend!=='string'||!keys.every(k=>sameTransform(f.bones?.[k],f.bones?.[k],m.scale)))throw new Error('Invalid reference bone frame');
    frames.set(f.index,{...f,control:m.frameControls[i]});
  });
  return pose=>{
    if(!pose||pose.side!=='right'||pose.optIn!==true)return {ok:false,reason:'opt-in-canonical-right-only'};
    if(!Number.isFinite(pose.elev)||!Number.isFinite(pose.neck))return {ok:false,reason:'invalid-control'};
    const index=Math.round(pose.elev/.375),f=frames.get(index);
    if(!f||Math.abs(pose.elev-index*.375)>1e-9||Math.abs(pose.neck-f.control.neck)>1e-9||Math.abs(pose.plane-f.plane)>1e-9||!Number.isFinite(pose.plane))return {ok:false,reason:'outside-audited-knot'};
    if(f.backend!==pose.backend)return {ok:false,reason:'backend-mismatch'};
    if(!Number.isFinite(pose.scale)||Math.abs(pose.scale-m.scale)>1e-12||!finite(pose.sourceOrigin,3)||distance(pose.sourceOrigin,m.sourceOrigin)>1e-9)return {ok:false,reason:'atlas-mismatch'};
    for(const k of keys)if(!sameTransform(pose.bones?.[k],f.bones[k],m.scale))return {ok:false,reason:'bone-transform-mismatch',bone:k};
    return {ok:true,index,experimental:true,productAccepted:false};
  };
}
