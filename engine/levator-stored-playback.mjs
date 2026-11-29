// Experimental playback only: the source is a verified one-dimensional path.
// No extrapolation and no substitution for a live arbitrary-pose muscle solver.
const schema = 'levator-stored-surface-v1';
function requireValid(ok, reason) {
  if (!ok) throw new Error('Invalid levator asset: ' + reason);
}
const finite3 = v => Array.isArray(v) && v.length===3 && v.every(Number.isFinite);
async function verify(buf, meta) {
  requireValid(buf.byteLength===meta.bytes, 'length');
  const digest = await globalThis.crypto.subtle.digest('SHA-256',buf);
  const hex = Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,'0')).join('');
  requireValid(hex===meta.sha256,'hash');
}
export async function decodeLevatorSurface(m, positionBuffer, triangleBuffer) {
  requireValid(m.schema===schema && m.experimental===true && m.pathOnly===true && m.productAccepted===false,'scope');
  requireValid(m.coordinateSystem==='centered-atlas-mm' && m.degreesPerIndex===.375,'coordinates');
  requireValid(m.vertexCount===15613 && m.triangleCount===31230,'topology counts');
  const ids=m.frameIndices;
  requireValid(Array.isArray(ids)&&ids.length>=2&&ids.length<=161&&ids.every(x=>Number.isInteger(x)&&x>=0&&x<=160),'frame indices');
  const step=ids[1]-ids[0];
  requireValid(Math.abs(step)===1&&ids.every((x,i)=>x===ids[0]+i*step),'frame continuity');
  requireValid(Array.isArray(m.frameControls)&&m.frameControls.length===ids.length&&m.frameControls.every((x,i)=>x.elev===ids[i]*.375&&Number.isFinite(x.neck)),'controls');
  requireValid(Number.isFinite(m.scale)&&m.scale>0&&finite3(m.center)&&finite3(m.sourceOrigin)&&finite3(m.worldShift),'transform');
  requireValid(positionBuffer.byteLength===ids.length*m.vertexCount*12&&triangleBuffer.byteLength===m.triangleCount*12,'shape');
  await Promise.all([verify(positionBuffer,m.positions),verify(triangleBuffer,m.triangles)]);
  const pos=new Float32Array(positionBuffer.byteLength/4),tri=new Uint32Array(triangleBuffer.byteLength/4);
  const pv=new DataView(positionBuffer),tv=new DataView(triangleBuffer);
  for(let i=0;i<pos.length;i++){pos[i]=pv.getFloat32(i*4,true);requireValid(Number.isFinite(pos[i]),'nonfinite vertex');}
  for(let i=0;i<tri.length;i++){tri[i]=tv.getUint32(i*4,true);requireValid(tri[i]<m.vertexCount,'face index');}
  const stride=m.vertexCount*3;
  const controls=m.frameControls.map(f=>({...f}));
  const first=ids[0]*.375,last=ids.at(-1)*.375;
  function sample(elev,neck,out=new Float64Array(stride)){
    if(!Number.isFinite(elev)||!Number.isFinite(neck)||elev<Math.min(first,last)||elev>Math.max(first,last))return null;
    const t=(elev-first)/(.375*step);
    const lo=Math.min(Math.floor(t),ids.length-2),u=t-lo;
    const expectedNeck=(1-u)*controls[lo].neck+u*controls[lo+1].neck;
    // Exact path only. Independent neck controls are intentionally rejected.
    if(Math.abs(neck-expectedNeck)>1e-9)return null;
    if(!(out instanceof Float64Array)||out.length!==stride)throw new Error('Expected Float64Array output');
    const a=lo*stride,b=a+stride;
    for(let i=0;i<stride;i++)out[i]=(1-u)*pos[a+i]+u*pos[b+i];
    return out;
  }
  // Display-space conversion; does not certify GPU Float32 rounding.
  function world(centered,out=new Float32Array(stride)){
    if(centered.length!==stride||out.length!==stride)throw new Error('Coordinate length');
    const [cx,cy,cz]=m.center,[ox,oy,oz]=m.sourceOrigin,[sx,sy,sz]=m.worldShift,s=m.scale;
    for(let i=0;i<stride;i+=3){
      out[i]=-(centered[i]+cx-ox)*s+sx;
      out[i+1]=(centered[i+2]+cz-oz)*s+sy;
      out[i+2]=(centered[i+1]+cy-oy)*s+sz;
    }
    return out;
  }
  return {sample,world,triangles:tri,vertexCount:m.vertexCount,first,last,experimental:true,productAccepted:false};
}
export async function loadLevatorSurface(manifestURL){
  const base=new URL(manifestURL,globalThis.location?.href);
  const response=await fetch(base);
  if(!response.ok)throw new Error('Levator manifest unavailable');
  const m=await response.json();
  requireValid(m.positions?.file==='positions.f32'&&m.triangles?.file==='triangles.u32','asset paths');
  const read=async name=>{const r=await fetch(new URL(name,base));if(!r.ok)throw new Error('Levator asset unavailable');return r.arrayBuffer();};
  return decodeLevatorSurface(m,...await Promise.all([read(m.positions.file),read(m.triangles.file)]));
}
