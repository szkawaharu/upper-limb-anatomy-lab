// Research runtime adapter for ordinary WebGL1 mesh interface.
// Reuses VBO/NBO and static index buffer; no implicit pose extrapolation.
// Caller must match p90/right/neutral and actual calibrated rig; this module
// never publishes or installs itself. No previous pose may be drawn after
// rejection/failure.
import {evaluateNativeLat,nativeLatNormals} from './native_lat_field_unrolled0200.mjs';
export class NativeLatGpuField {
 constructor(gl,data) {
  if(!gl||!data?.faces||!data?.sourceFloat32)throw Error('missing native lat payload');
  this.gl=gl;this.data=data;this.mesh=null;this.signature=null;this.last=null;this.ns=null;this.ready=false;
 }
 signatureFor(bones,angle,pose) {
  if(!pose||pose.side!=='right'||pose.plane!==90||pose.sync!==true||pose.mirror||['axial','elbow','pronation','wristFlex','wristDeviation','fingerCurl','thumbCurl','thumbOpposition'].some(k=>Number(pose[k]||0)!==0)||angle<87||angle>90)return null;
  for(const n of ['scapula','humerus'])if(!bones?.[n]?.q||!bones[n].p||!bones[n].rest||![...bones[n].q,...bones[n].p,...bones[n].rest].every(Number.isFinite))return null;
  const expected=this.data.expectedBones?.[String(angle)];if(!expected)return null;
  for(const key of ['scapula','humerus'])for(const field of ['q','p','rest']){
   const v=bones[key][field],w=expected[key][field];if(!w||v.length!==w.length||Array.from(v).some((x,i)=>Math.abs(x-w[i])>1e-12))return null;
  }
  return JSON.stringify([angle,bones.scapula.q,bones.scapula.p,bones.scapula.rest,bones.humerus.q,bones.humerus.p,bones.humerus.rest]);
 }
 update(bones,angle,pose) {
  const key=this.signatureFor(bones,angle,pose);this.ready=false;
  if(key===null){this.signature=null;return null}
  if(key===this.signature&&this.mesh){this.ready=true;return this.mesh}
  const gl=this.gl;try{
   if(typeof gl.isContextLost==='function'&&gl.isContextLost())throw Error('lost context');
   this.last=evaluateNativeLat(this.data,bones,angle,this.last);this.ns=nativeLatNormals(this.last.f32,this.data.faces,this.ns);
   const p=this.last.f32,n=this.ns.normals;
   let lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
   for(let i=0;i<p.length;i+=3)for(let j=0;j<3;j++){const x=p[i+j];if(!Number.isFinite(x))throw Error('nonfinite native vertex');lo[j]=Math.min(lo[j],x);hi[j]=Math.max(hi[j],x)}
   if(!this.mesh){
    if(p.length/3>65535&&!(typeof WebGL2RenderingContext!=='undefined'&&gl instanceof WebGL2RenderingContext)&&!gl.getExtension('OES_element_index_uint'))throw Error('native chart needs uint32 indices');
    const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer();if(!vbo||!nbo||!ibo)throw Error('buffer allocation');
    gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,p.byteLength,gl.DYNAMIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER,nbo);gl.bufferData(gl.ARRAY_BUFFER,n.byteLength,gl.DYNAMIC_DRAW);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,this.data.faces,gl.STATIC_DRAW);
    this.mesh={vbo,nbo,ibo,count:this.data.faces.length,indexType:gl.UNSIGNED_INT,box:[lo,hi]};
   }
   gl.bindBuffer(gl.ARRAY_BUFFER,this.mesh.vbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,p);
   gl.bindBuffer(gl.ARRAY_BUFFER,this.mesh.nbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,n);
   if(gl.getError()!==gl.NO_ERROR)throw Error('native GPU upload failed');
   this.mesh.box=[lo,hi];this.signature=key;this.ready=true;return this.mesh
  }catch(e){this.signature=null;this.ready=false;return null}
 }
 destroy(){
  if(this.mesh){for(const k of ['vbo','nbo','ibo'])this.gl.deleteBuffer(this.mesh[k])}
  this.mesh=null;this.signature=null;this.last=null;this.ns=null;this.ready=false
 }
}
