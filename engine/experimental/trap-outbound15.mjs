// Internal outbound geometry for the same-model experiment, not a public asset.
export const TRAP15_PACKAGE=Object.freeze({
  manifest:'49098e83e00b3d6a0dc344546f07efc97866168a4e5a5dfe62be34b872abcfab',
  positions:'b705c40ac5c79040306fabe6cc93a47eb2b0039c4473ad0e4d56b62cc4d12817',
  triangles:'0cae72ca0aee75e4d6a596f043f64eb9d7280e788361014e9de33ef906413f61',
});
const GRID=Object.freeze([0,0.375,0.75,1.125,1.5,1.875,2.25,2.625,3,3.375,3.75,4.125,4.5,4.875,5.25,5.625,6,6.375,6.75,7.125,7.5,7.875,8.0625,8.15625,8.25,8.625,8.8125,9,9.09375,9.1875,9.375,9.5625,9.75,9.875,10,10.25,10.5,10.75,11,11.25,11.5,11.75,12,12.125,12.25,12.5,13,13.5,14,14.5,14.75,15]);
const VERTICES=23187, TRIANGLES=46402, WIDTH=VERTICES*3;
const req=(value,message)=>{if(!value)throw new Error(message);};
const bytes=value=>value instanceof Uint8Array?value:new Uint8Array(value);
const sha=async data=>[...new Uint8Array(await crypto.subtle.digest('SHA-256',data))]
  .map(n=>n.toString(16).padStart(2,'0')).join('');
function read(data,Type,get){
  const view=new DataView(data.buffer,data.byteOffset,data.byteLength),out=new Type(data.byteLength/4);
  for(let i=0;i<out.length;i++)out[i]=view[get](i*4,true);
  return out;
}
export async function decodeTrapOutbound15(manifest,positions,indices){
  const data=[manifest,positions,indices].map(bytes);
  const lengths=[null,GRID.length*WIDTH*4,TRIANGLES*12];
  req(data.every((v,i)=>i===0?v.length>0&&v.length<40000:v.length===lengths[i]),'Invalid trap15 byte lengths');
  const sums=await Promise.all(data.map(sha));
  req(sums.every((v,i)=>v===[TRAP15_PACKAGE.manifest,TRAP15_PACKAGE.positions,TRAP15_PACKAGE.triangles][i]),
     'Unverified trap15 package');
  const m=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(data[0]));
  req(m.schema==='v077/outbound-validation-geometry/1'&&m.productAccepted===false&&m.previewOnly===true&&
    m.vertexCount===VERTICES&&m.triangleCount===TRIANGLES&&m.side==='right'&&m.plane===0&&m.neck===0&&m.axial===0&&
    m.worldUnitsPerMm===.00555&&m.worldCenter.length===3&&m.worldCenter.every(Number.isFinite)&&
    m.angles.length===GRID.length&&m.angles.every((x,i)=>x===GRID[i])&&
    m.positionsSha256===sums[1]&&m.trianglesSha256===sums[2], 'Unexpected trap15 scope');
  const xyz=read(data[1],Float32Array,'getFloat32'),tri=read(data[2],Uint32Array,'getUint32');
  req(xyz.every(Number.isFinite)&&tri.every(i=>i<VERTICES),'Invalid trap15 mesh');
  function sample(angle,out=new Float32Array(WIDTH)){
    req(Number.isFinite(angle)&&angle>=0&&angle<=15,'Angle outside trap15 validation range');
    req(out instanceof Float32Array&&out.length===WIDTH,'Invalid trap15 position buffer');
    const j=GRID.findIndex(t=>t>=angle),hi=j*WIDTH;
    if(GRID[j]===angle){out.set(xyz.subarray(hi,hi+WIDTH));return out;}
    const lo=(j-1)*WIDTH,t=(angle-GRID[j-1])/(GRID[j]-GRID[j-1]);
    for(let i=0;i<WIDTH;i++)out[i]=xyz[lo+i]*(1-t)+xyz[hi+i]*t;
    return out;
  }
  return Object.freeze({sample,triangles:()=>tri.slice(),vertexCount:VERTICES,maxAngle:15,
    worldUnitsPerMm:m.worldUnitsPerMm,worldCenter:Object.freeze([...m.worldCenter])});
}
