// Research-only actual render path. No source geometry, UI, poses or release
// files are modified. Optional LAT backface culling and bone-only reference.
let qa1030Cull=false,qa1030BoneOnly=false,qa1030Counters={bone:0,skipped:0,culled:0};
const qa1030OriginalDraw=drawPart,qa1030OriginalDeep=v58DrawDeep;
drawPart=function(g,q,p,c,a,k,skin=null){
 if(qa1030BoneOnly&&k!==0){qa1030Counters.skipped++;return}
 if(qa1030BoneOnly)qa1030Counters.bone++;
 if(qa1030Cull&&g===qa1430Dyn){
  const old=gl.isEnabled(gl.CULL_FACE),oldMode=gl.getParameter(gl.CULL_FACE_MODE);
  gl.enable(gl.CULL_FACE);gl.cullFace(gl.BACK);qa1030Counters.culled++;
  try{return qa1030OriginalDraw(g,q,p,c,a,k,skin)}finally{gl.cullFace(oldMode);if(!old)gl.disable(gl.CULL_FACE)}
 }
 return qa1030OriginalDraw(g,q,p,c,a,k,skin)
};
v58DrawDeep=function(){if(qa1030BoneOnly){qa1030Counters.skipped++;return}return qa1030OriginalDeep()};
window.__qa1030Visual={
 config(cull,boneOnly){qa1030Cull=!!cull;qa1030BoneOnly=!!boneOnly;qa1030Counters={bone:0,skipped:0,culled:0};},
 stats(){return{...qa1030Counters,cull:qa1030Cull,boneOnly:qa1030BoneOnly,cullEnabled:gl.isEnabled(gl.CULL_FACE)}}
};
