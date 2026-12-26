/* Conservative clip-space rejection for a rigid mesh with a verified local
 * AABB. No mesh or pose changes. Never apply to GPU-skinned or unbounded data.
 * Matrix is the actual column-major Float32 MVP passed to the shader. */
(function(root,factory){const api=factory();if(typeof module==='object'&&module.exports)module.exports=api;else root.RigidFrustumCull=api})(typeof globalThis==='object'?globalThis:this,function(){
'use strict';
const EPS32=2**-23;
// Return true only if an entire local AABB lies outside one clip half-space.
function outside(box,mvp,{skinned=false,margin=1e-4}={}){
 if(skinned||!box||box.length!==2||!mvp||mvp.length!==16||!Number.isFinite(margin)||margin<0)return false;
 const lo=box[0],hi=box[1];if(!lo||!hi||lo.length!==3||hi.length!==3)return false;
 const m=new Float32Array(mvp);if(!m.every(Number.isFinite))return false;
 const L=new Float64Array(3),H=new Float64Array(3);
 for(let i=0;i<3;i++){
  if(!Number.isFinite(lo[i])||!Number.isFinite(hi[i])||lo[i]>hi[i])return false;
  // Covers source Float32 conversion and original double box values.
  const pad=4*EPS32*Math.max(1,Math.abs(lo[i]),Math.abs(hi[i]));L[i]=lo[i]-pad;H[i]=hi[i]+pad;
 }
 for(let axis=0;axis<3;axis++)for(const sign of [-1,1]){
  // w +/- coordinate >=0 is the visible half-space.
  let upper=m[15]+sign*m[12+axis],mag=Math.abs(m[15])+Math.abs(m[12+axis]);
  for(let i=0;i<3;i++){
   const a=m[4*i+3]+sign*m[4*i+axis];upper+=a*(a>=0?H[i]:L[i]);
   mag+=(Math.abs(m[4*i+3])+Math.abs(m[4*i+axis]))*Math.max(Math.abs(L[i]),Math.abs(H[i]));
  }
  // Conservative reserve for GPU Float32 multiply/add and subtraction;
  // also retains exact clip boundaries and uncertain cases.
  if(upper < -(margin+32*EPS32*Math.max(1,mag)))return true;
 }
 return false;
}
return {outside};
});
