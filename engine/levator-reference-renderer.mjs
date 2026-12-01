// Limited opt-in reference rendering. No live FEM, interpolation or implicit pose edits.
import {decodeLevatorSurface} from './levator-stored-playback.mjs';
import {createLevatorPoseGate} from './levator-pose-gate.mjs';
// SHA-256 verified by normal-rig stitch job 142350596567 and artifact 15447195684.
export const EXPECTED_MANIFEST='d0702d34a2fcfde19484e6427ea0872bc2350073fbf6f6b6f5908548c103d415';
async function sha(buf){return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',buf)),x=>x.toString(16).padStart(2,'0')).join('');}
export async function loadNormalLevatorReference(url){
 const base=new URL(url,location.href);
 const get=async file=>{const res=await fetch(new URL(file,base));if(!res.ok)throw Error('Missing reference '+file);return res.arrayBuffer();};
 const [manifestBytes,receiptBytes]=await Promise.all([get('manifest.json'),get('validation-status.json')]);
 const manifestSHA256=await sha(manifestBytes);
 if(manifestSHA256!==EXPECTED_MANIFEST)throw Error('Unexpected normal reference manifest');
 const m=JSON.parse(new TextDecoder().decode(manifestBytes)),v=JSON.parse(new TextDecoder().decode(receiptBytes));
 if(v.kind!=='normal-rig-reference-only'||v.sourceRunId!==46561730614||v.manifestSHA256!==manifestSHA256||v.depthJobsPassed!==35||v.exactPoseMatches!==161||v.productAccepted!==false||v.guardMm!==.1)throw Error('Reference validation incomplete');
 if(m.frameIndices.length!==161||!m.boneFrames.every(f=>f.backend==='validated-field')||m.productAccepted!==false)throw Error('Normal path scope mismatch');
 const [positions,triangles]=await Promise.all([get('positions.f32'),get('triangles.u32')]);
 return {asset:await decodeLevatorSurface(m,positions,triangles),gate:createLevatorPoseGate(m)};
}
export function createReferenceRenderer(reference,{build,dispose}){
 let cache=null,enabled=false;
 function clear(){if(cache){dispose(cache.geometry);cache=null;}}
 function geometry(pose){
  const result=reference.gate({...pose,optIn:enabled});
  if(!result.ok){if(pose.side==='right')clear();return result;}
  if(!cache||cache.index!==result.index){
   clear();
   const a=reference.asset,xyz=a.sample(pose.elev,pose.neck);
   if(!xyz)return {ok:false,reason:'sample-unavailable'};
   const world=a.world(xyz);
   cache={index:result.index,geometry:build(world,a.triangles)};
  }
  return {...result,geometry:cache.geometry};
 }
 function bounds(pose){
  const result=reference.gate({...pose,optIn:enabled});
  if(!result.ok)return null;
  if(cache?.index===result.index&&cache.geometry.box)return cache.geometry.box;
  const a=reference.asset,xyz=a.sample(pose.elev,pose.neck);if(!xyz)return null;
  const p=a.world(xyz),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(let i=0;i<p.length;i++){const k=i%3;lo[k]=Math.min(lo[k],p[i]);hi[k]=Math.max(hi[k],p[i]);}
  return [lo,hi];
 }
 return {geometry,bounds,setEnabled(value){enabled=value===true;if(!enabled)clear();},clear,get cachedIndex(){return cache?.index??null;}};
}
