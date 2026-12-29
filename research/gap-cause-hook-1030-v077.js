/* Research-only source-vs-posed visibility and occlusion diagnostic.
   The ordinary render path is left intact outside explicit capture modes.
   No attachment/geometry edits; source-only images are diagnostic, not poses. */
const qaGapOldHighlight=highlightColor,qaGapOldPart=drawPart,qaGapOldMuscle=v73DrawMuscle,qaGapOldHead=v73DrawHead;
let qaGapMode='normal';const qaGapRaw=new Map(),qaGapCommon=new Map(),qaGapRawReceipt=[];
const qaGapPec=new Set(['v60PecClav','v60PecStern','v60PecAbd']);const qaGapLat=new Set(['v59Lat']);
const COLOR_PEC=[1,0,0],COLOR_LAT=[0,0,1],COLOR_BONE=[0,1,0],COLOR_OTHER=[0,0,0];
function qaGapGroup(id){return qaGapPec.has(id)?'pec':qaGapLat.has(id)?'lat':null}
function qaGapColor(g){return g==='pec'?COLOR_PEC:g==='lat'?COLOR_LAT:COLOR_OTHER}
function qaGapIsSolo(){return qaGapMode!=='normal'&&qaGapMode!=='full'}
function qaGapSelected(id){return qaGapGroup(id)===qaGapMode.split('-').at(-1)}
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(qaGapMode==='normal')return qaGapOldHighlight(id,base,side);
 return side==='right'?qaGapColor(qaGapGroup(id)):COLOR_OTHER;
};
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(qaGapMode==='normal')return qaGapOldPart(g,q,p,color,alpha,kind,skin);
 if(qaGapIsSolo()){
   // All non-target procedural, bone and skull draws are suppressed only in
   // the explicit diagnostic pass. Right atlas target CPU fallback has its
   // exact palette color; GPU target is handled in v73DrawMuscle.
   if(v56DrawMirror||kind!==1||!(color===COLOR_PEC||color===COLOR_LAT))return;
   return qaGapOldPart(g,q,p,color,alpha,kind,skin);
 }
 return qaGapOldPart(g,q,p,(kind===0||kind===3)?COLOR_BONE:color===COLOR_PEC||color===COLOR_LAT?color:COLOR_OTHER,alpha,kind,skin);
};
v73DrawHead=function(){if(!qaGapIsSolo())return qaGapOldHead()};
v73DrawMuscle=function(spec,m){
 if(!qaGapIsSolo())return qaGapOldMuscle(spec,m);
 if(v56DrawMirror||!qaGapSelected(spec.id))return true;
 if(qaGapMode.startsWith('common-')||qaGapMode.startsWith('raw-')){
   const g=(qaGapMode.startsWith('raw-')?qaGapRaw:qaGapCommon).get(spec.id);
   if(!g)throw Error('missing exact source diagnostic geometry '+spec.id);
   gl.useProgram(program);qaGapOldPart(g,ID,OR,qaGapColor(qaGapGroup(spec.id)),1,1);return true;
 }
 return qaGapOldMuscle(spec,m);
};
window.__qaGap={
 async prepare(){
   const H=async x=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',x)),v=>v.toString(16).padStart(2,'0')).join('');
   for(const spec of V60_ALL.filter(m=>qaGapGroup(m.id))){
    const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right'),b=f.binding;
    const common=Array.from({length:b.rest.length/3},(_,i)=>Array.from(b.rest.subarray(i*3,i*3+3))),faces=Array.from(b.faces);
    qaGapCommon.set(spec.id,qa83FastGpu(qa83FastMesh(common,faces),false));
    const response=await fetch('/__qa_atlas/'+spec.file);if(!response.ok)throw Error('source load '+spec.file);
    const data=await response.arrayBuffer();const view=new DataView(data),n=view.getUint32(80,true);if(data.byteLength!==spec.bytes||84+n*50!==data.byteLength)throw Error('source bytes '+spec.id);
    const v=[],F=[],lookup=new Map();
    for(let i=0;i<n;i++)for(let j=0;j<3;j++){
      const k=96+50*i+12*j,raw=[view.getFloat32(k,true),view.getFloat32(k+4,true),view.getFloat32(k+8,true)],key=raw.join(',');
      let a=lookup.get(key);if(a===undefined){a=v.length;lookup.set(key,a);v.push(atlasToWorld(raw))}F.push(a)
    }
    if(F.length!==3*n)throw Error('source faces missing');
    qaGapRaw.set(spec.id,qa83FastGpu(qa83FastMesh(v,F),false));
    qaGapRawReceipt.push({id:spec.id,file:spec.file,sourceBytes:data.byteLength,sourceSHA:await H(data),rawVertices:v.length,rawFaces:n,commonVertices:common.length,commonFaces:faces.length/3,commonRestSHA:await H(new Uint8Array(b.rest.buffer,b.rest.byteOffset,b.rest.byteLength)),commonFacesSHA:await H(new Uint8Array(b.faces.buffer,b.faces.byteOffset,b.faces.byteLength))})
   }
   return qaGapRawReceipt
 },
 async capture(mode){
  qaGapMode=mode;
  try {const capture=await __qa83.capture();return {capture,...__qaP53.meta()}} finally {qaGapMode='normal'}
 },
 targetRows(){
  const rows=[];
  for(const spec of V60_ALL.filter(m=>qaGapGroup(m.id))){
    const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right'),b=f.binding,p=MuscleDeformation.deform(f);
    rows.push({id:spec.id,positions:qaP53B64(p),rest:qaP53B64(b.rest),faces:qaP53B64(b.faces),weights:qaP53B64(b.weights),lane:qaP53B64(b.lane),material:qaP53B64(b.material),vertices:p.length/3,facesCount:b.faces.length/3,definition:{originBones:b.definition.originBones,insertionBones:b.definition.insertionBones,attachments:b.definition.attachments.map(a=>({bone:a.bone,kind:a.kind,indices:Array.from(a.indices),confidence:a.confidence,blendedBones:a.blend?.bones}))}})
  }return rows
 }
};
