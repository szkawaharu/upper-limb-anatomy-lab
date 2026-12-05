// Isolated preview data reader. Not used by the normal anatomy renderer.
const STEP = .09375;
const GRID = [...Array.from({length:22},(_,i)=>i*4),86,87,88,92,96];
const EXPECTED = {frames:53,vertices:23187,triangles:46402};
const POS_SHA = '0ed2316db1a6d7d211af6676d214650417187ece09ed0df086b65d8ce1d2675c';
const GRID_SHA = '578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852';
const bytes = v => v instanceof Uint8Array ? v : new Uint8Array(v);
const req = (condition,message) => { if(!condition) throw new Error(message); };
const sha = async v => [...new Uint8Array(await crypto.subtle.digest('SHA-256',v))]
  .map(n=>n.toString(16).padStart(2,'0')).join('');

function decode(b,F,get){
  const view = new DataView(b.buffer,b.byteOffset,b.byteLength);
  const a = new F(b.byteLength/4);
  for(let i=0;i<a.length;i++) a[i]=view[get](i*4,true);
  return a;
}

export async function decodeTrapPreview(m,packed,indices){
  req(m.schema==='upper-limb-lab/trap-preview/1' && m.experimental===true &&
    m.productAccepted===false && m.verifiedGridSha256===GRID_SHA,'Unrecognized preview manifest');
  const {positions:p,triangles:q}=m.files;
  const f=EXPECTED.vertices*3, xy=bytes(packed), tr=bytes(indices);
  req(p.frames===EXPECTED.frames&&p.verticesPerFrame===EXPECTED.vertices&&p.frameBytes===f*4&&
    q.triangles===EXPECTED.triangles&&xy.length===EXPECTED.frames*f*4&&
    tr.length===EXPECTED.triangles*12,'Invalid preview byte lengths');
  req(p.sha256===POS_SHA && (await sha(xy))===POS_SHA && q.sha256===(await sha(tr)),
    'Preview data checksum mismatch');
  const c=m.conditions, coordinates=m.coordinates;
  req(c.side==='right' && c.isolatedMuscle==='upper-trapezius' &&
    c.planeDegrees===0 && c.axialDegrees===0 && c.neckDegrees===0 &&
    c.elevationDegrees.length===2 && c.elevationDegrees[0]===0 && c.elevationDegrees[1]===9 &&
    coordinates.positions==='source-relative millimeters' &&
    coordinates.worldUnitsPerMm>0 && Number.isFinite(coordinates.worldUnitsPerMm) &&
    coordinates.worldCenter.length===3 && coordinates.worldCenter.every(Number.isFinite),
    'Unexpected preview scope');
  const paths={};
  for(const [name,order] of [['outbound',GRID],['return',[...GRID].reverse()]]){
    const path=m.paths[name];
    req(path.length===27&&path.every((r,i)=>r.index===order[i]&&r.degrees===order[i]*STEP&&
      Number.isInteger(r.frameOrdinal)&&r.frameOrdinal>=0&&r.frameOrdinal<EXPECTED.frames),
      'Invalid preview path');
    paths[name]=path.map(r=>({angle:r.degrees,frame:r.frameOrdinal}));
  }
  req(paths.outbound.at(-1).frame===paths.return[0].frame&&
    new Set([...paths.outbound,...paths.return].map(r=>r.frame)).size===53,
    'Outbound and return poses must share exactly the turnaround frame');
  const xyz=decode(xy,Float32Array,'getFloat32'), triangles=decode(tr,Uint32Array,'getUint32');
  req(xyz.every(Number.isFinite)&&triangles.every(i=>i<EXPECTED.vertices),'Invalid mesh values');
  function sample(direction,angle,out=new Float32Array(f)){
    const path=paths[direction];
    req((direction==='outbound'||direction==='return')&&Number.isFinite(angle)&&angle>=0&&angle<=9,
      'Pose outside the verified preview path');
    req(out instanceof Float32Array&&out.length===f,'Invalid reusable position buffer');
    const k=path.findIndex(r=>direction==='outbound'?r.angle>=angle:r.angle<=angle);
    const hi=path[k],lo=path[Math.max(0,k-1)];
    const u=hi.angle===lo.angle?0:(angle-lo.angle)/(hi.angle-lo.angle);
    const a=lo.frame*f,b=hi.frame*f;
    for(let i=0;i<f;i++) out[i]=xyz[a+i]*(1-u)+xyz[b+i]*u;
    return out;
  }
  return Object.freeze({sample,triangles:()=>triangles.slice(),vertexCount:EXPECTED.vertices,
    worldUnitsPerMm:coordinates.worldUnitsPerMm,worldCenter:Object.freeze([...coordinates.worldCenter])});
}
