// Hash-verified source bone triangles, rigidly moved by the stored reference frame.
const sourceHashes=Object.freeze({
 C1:'cc959122b7875a65d78597d89134fdb2f59a7c0f60d2e781c399db4010208f81',
 C2:'9e2a940db7b4bf921f97b63ed5aa549f675effe55af2cc81ad8589331309f896',
 C3:'1147f621766b9dce37b21a827f552c5669afaaf49531aab8d7b0df6f374233d1',
 C4:'34ea19b8f1c42e91c96f1ce19c520c2f72cda372c5373b15f85dc102e8da8208',
 scapula:'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b'
});
const requireValid=(x,msg)=>{if(!x)throw Error('Reference bones: '+msg);};
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
export function rigidPoint(p,b){
 const v=p.map((x,i)=>x-b.rest[i]),q=b.q.slice(0,3),t=cross(q,v).map(x=>2*x),u=cross(q,t);
 return v.map((x,i)=>x+b.q[3]*t[i]+u[i]+b.p[i]);
}
export async function loadReferenceBones(url,m){
 const base=new URL(url,globalThis.location?.href),response=await fetch(base);
 requireValid(response.ok,'manifest unavailable');const data=await response.json();
 requireValid(data.schema==='levator-reference-bones-v1'&&data.coordinateSystem==='atlas-mm'&&data.experimental===true&&data.productAccepted===false,'scope');
 requireValid(Array.isArray(data.bones)&&data.bones.length===5&&new Set(data.bones.map(b=>b.key)).size===5,'keys');
 const [ox,oy,oz]=m.sourceOrigin,[sx,sy,sz]=m.worldShift,s=m.scale;
 return Promise.all(data.bones.map(async b=>{
  requireValid(Object.hasOwn(sourceHashes,b.key)&&b.sourceSha256===sourceHashes[b.key]&&b.file===b.key+'.f32','source identity');
  requireValid(Number.isInteger(b.triangles)&&b.triangles>0&&b.triangles<=150000&&b.bytes===b.triangles*36,'shape');
  const resp=await fetch(new URL(b.file,base));requireValid(resp.ok,'missing bone '+b.key);
  const buf=await resp.arrayBuffer();requireValid(buf.byteLength===b.bytes,'length');
  const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',buf)),x=>x.toString(16).padStart(2,'0')).join('');
  requireValid(hash===b.sha256,'hash');
  const dv=new DataView(buf),v=new Float32Array(buf.byteLength/4),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(let i=0;i<v.length;i+=3){
   const x=dv.getFloat32(i*4,true),y=dv.getFloat32((i+1)*4,true),z=dv.getFloat32((i+2)*4,true);
   requireValid([x,y,z].every(Number.isFinite),'coordinate');
   v[i]=-(x-ox)*s+sx;v[i+1]=(z-oz)*s+sy;v[i+2]=(y-oy)*s+sz;
   for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],v[i+k]);hi[k]=Math.max(hi[k],v[i+k]);}
  }
  return {key:b.key,triangles:b.triangles,vertices:v,bounds:[lo,hi]};
 }));
}
