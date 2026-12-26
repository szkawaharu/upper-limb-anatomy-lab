/** Research only. Computes the same face normals and vertex normal sums in the original order. No topology or positions changed. */
export function exactScalarNormalsMesh(vertices,faces) {
    const ax=new Float64Array(vertices.length),ay=new Float64Array(vertices.length),az=new Float64Array(vertices.length);
    for(let i=0;i<faces.length;i+=3){
      const ia=faces[i],ib=faces[i+1],ic=faces[i+2],a=vertices[ia],b=vertices[ib],c=vertices[ic];
      const ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],vx=c[0]-a[0],vy=c[1]-a[1],vz=c[2]-a[2];
      const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
      ax[ia]+=nx;ay[ia]+=ny;az[ia]+=nz;
      ax[ib]+=nx;ay[ib]+=ny;az[ib]+=nz;
      ax[ic]+=nx;ay[ic]+=ny;az[ic]+=nz;
    }
    const normals=new Array(vertices.length);
    for(let i=0;i<normals.length;i++){const v=Math.hypot(ax[i],ay[i],az[i])||1,inv=1/v;normals[i]=[ax[i]*inv,ay[i]*inv,az[i]*inv];}
    return {vertices,faces,normals};
  }

/**
 * Research-only exact torso STL parser experiment. No production integration.
 * Keeps source transform, quantization, first-seen vertex order, triangle order,
 * degeneracy criterion and normal accumulation order. Uses collision-checked
 * numeric hash table instead of string keys, or scalar normal accumulation.
 */
export function makeTorsoParser({atlasToWorld, mesh, sub, cross, len, hashIndex=true, scalarNormals=true}) {
  function fastMesh(vertices,faces) {
    const ax=new Float64Array(vertices.length),ay=new Float64Array(vertices.length),az=new Float64Array(vertices.length);
    for(let i=0;i<faces.length;i+=3){
      const ia=faces[i],ib=faces[i+1],ic=faces[i+2],a=vertices[ia],b=vertices[ib],c=vertices[ic];
      const ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],vx=c[0]-a[0],vy=c[1]-a[1],vz=c[2]-a[2];
      const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
      ax[ia]+=nx;ay[ia]+=ny;az[ia]+=nz;
      ax[ib]+=nx;ay[ib]+=ny;az[ib]+=nz;
      ax[ic]+=nx;ay[ic]+=ny;az[ic]+=nz;
    }
    const normals=new Array(vertices.length);
    for(let i=0;i<normals.length;i++){const v=Math.hypot(ax[i],ay[i],az[i])||1,inv=1/v;normals[i]=[ax[i]*inv,ay[i]*inv,az[i]*inv];}
    return {vertices,faces,normals};
  }
  return function parse(buffer,entry) {
    const d=new DataView(buffer);
    if(d.byteLength<84)throw Error('STL header');
    const count=d.getUint32(80,true);
    if(count===0||d.byteLength!==84+50*count||d.byteLength!==entry.bytes)throw Error('STL length '+entry.id);
    const vertices=[],faces=[],map=hashIndex?null:new Map();
    let table=hashIndex?new Uint32Array(1024):null, mask=1023;
    const q=v=>Math.round(v*50000);
    function hash(x,y,z){
      let h=(Math.imul(x,0x8da6b343)^Math.imul(y,0xd8163841)^Math.imul(z,0xcb1ab31f))>>>0;
      h^=h>>>16;h=Math.imul(h,0x7feb352d);h^=h>>>15;return h>>>0;
    }
    function grow(){
      table=new Uint32Array(table.length*2);mask=table.length-1;
      for(let j=0;j<vertices.length;j++){
        const v=vertices[j];let k=hash(q(v[0]),q(v[1]),q(v[2]))&mask;
        while(table[k])k=(k+1)&mask;
        table[k]=j+1;
      }
    }
    function insert(p){
      if(!hashIndex){
        const key=p.map(q).join(',');
        if(!map.has(key)){map.set(key,vertices.length);vertices.push(p);}
        return map.get(key);
      }
      const x=q(p[0]),y=q(p[1]),z=q(p[2]);
      if(vertices.length*2>=table.length)grow();
      let k=hash(x,y,z)&mask;
      while(table[k]){
        const i=table[k]-1,v=vertices[i];
        if(q(v[0])===x&&q(v[1])===y&&q(v[2])===z)return i;
        k=(k+1)&mask;
      }
      const i=vertices.length;vertices.push(p);table[k]=i+1;return i;
    }
    for(let i=0;i<count;i++){
      const tri=[],off=84+i*50;
      for(let j=0;j<3;j++){
        const k=off+12+j*12,p=atlasToWorld([d.getFloat32(k,true),d.getFloat32(k+4,true),d.getFloat32(k+8,true)]);
        if(!p.every(Number.isFinite)||p.some(x=>Math.abs(x)>20))throw Error('Invalid atlas coordinate '+entry.id);
        tri.push(insert(p));
      }
      if(tri[0]!==tri[1]&&tri[0]!==tri[2]&&tri[1]!==tri[2]&&len(cross(sub(vertices[tri[1]],vertices[tri[0]]),sub(vertices[tri[2]],vertices[tri[0]])))>1e-12)faces.push(...tri);
    }
    if(!faces.length)throw Error('Empty mesh '+entry.id);
    return (scalarNormals?fastMesh:mesh)(vertices,faces);
  };
}
