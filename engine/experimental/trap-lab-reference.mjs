import {decodeTrapPreview} from './trap-preview.mjs';
import {TRAP_LAB_PACKAGE} from './trap-lab-package.mjs';

const near=(a,b)=>Array.isArray(a)&&Array.isArray(b)&&a.length===b.length&&
  a.every((x,i)=>Number.isFinite(x)&&Math.abs(x-b[i])<=1e-8);
const sc=[0.005051832,1.7020786415000002,-0.24003891850000003];
export function eligibleTrapPose(p,max=9){
  if(p.side!=='right'||p.backend!=='validated-field'||p.signature!=='fnv1a32-6fa804f7'||
     p.scale!==.00555||!Number.isFinite(p.elev)||p.elev<0||p.elev>max||
     p.plane!==0||p.axial!==0||p.neck!==0||!p.actual||!p.calibrated) return false;
  const a=p.actual,b=p.calibrated;
  const same=(a,b)=>a&&b&&near(a.rest,b.rest)&&near(a.p,b.p)&&
    (near(a.q,b.q)||near(a.q,b.q.map(x=>-x)));
  return near(a.rest,sc)&&near(b.rest,sc)&&same(a,b)&&
    (max===9||same(p.actualScapula,p.calibratedScapula));
}
export async function loadTrapLabReference(folder,mode=false){
  const mode15=mode===15, mode12=mode===true||mode===12||mode15;
  const get=async name=>{
    const r=await fetch(new URL(name,folder));if(!r.ok)throw Error('Missing reference '+name);
    return r;
  };
  const [raw,p,t]=await Promise.all([get('manifest.json').then(r=>r.arrayBuffer()),
    get('positions.f32le').then(r=>r.arrayBuffer()),get('triangles.u32le').then(r=>r.arrayBuffer())]);
  let asset;
  if(mode15){
    const mod=await import('./trap-outbound15.mjs');
    asset=await mod.decodeTrapOutbound15(raw,p,t);
  } else if(mode12){
    const mod=await import('./trap-outbound12.mjs');
    asset=await mod.decodeTrapOutbound12(raw,p,t);
  } else {
  const digest=[...new Uint8Array(await crypto.subtle.digest('SHA-256',raw))]
    .map(n=>n.toString(16).padStart(2,'0')).join('');
  if(digest!==TRAP_LAB_PACKAGE.manifest)throw Error('Unverified trapezius manifest');
  const m=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(raw));
  // The exact manifest pins the triangle hash, which the reader verifies.
  asset=await decodeTrapPreview(m,p,t);
  }
  const xyz=new Float32Array(asset.vertexCount*3);
  const indices=asset.triangles(),scale=asset.worldUnitsPerMm,center=asset.worldCenter;
  let previous=-1,data=null;
  function geometry(angle){
    if(data&&angle===previous)return data;
    // Use one continuous branch for free slider reversals; the independent
    // numerical return is not used as an arbitrary pose-dependent branch.
    if(mode12)asset.sample(angle,xyz);else asset.sample('outbound',angle,xyz);
    const vertices=Array.from({length:asset.vertexCount},(_,i)=>[0,1,2].map(k=>xyz[3*i+k]*scale+center[k]));
    const min=[Infinity,Infinity,Infinity],max=[-Infinity,-Infinity,-Infinity];
    for(const v of vertices)for(let k=0;k<3;k++){min[k]=Math.min(min[k],v[k]);max[k]=Math.max(max[k],v[k]);}
    previous=angle;data={vertices,indices,box:[min,max]};
    return data;
  }
  return Object.freeze({geometry});
}
