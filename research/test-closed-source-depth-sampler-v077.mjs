import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {makeDepthSampler,triangleDistance2} from "./closed-source-depth-sampler-v077.mjs";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
function synthetic(){
 const V=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],F=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]],d=makeDepthSampler(F.map(f=>f.map(i=>V[i])));
 assert.equal(d.depth([.5,.5,.5]).depth,.5);assert.equal(d.depth([.1,.2,.3]).depth,.1);assert.equal(d.depth([-1,.5,.5]).depth,0);assert.equal(d.depth([0,.5,.5]).depth,0);assert.equal(d.depth([1,1,1]).depth,0);assert.equal(d.depth([0,0,0]).depth,0);assert(Math.abs(d.depth([.999,.999,.999]).depth-.001)<1e-12);assert.equal(triangleDistance2([0,0,1],V[0],V[1],V[3]),1);
 for(let i=1;i<=100;i++){const p=[i%97/97,i%89/89,i%83/83],expected=Math.min(...p,...p.map(x=>1-x)),r=d.depth(p);assert(r.resolved);assert(Math.abs(r.depth-expected)<1e-9)}
 return 108;
}
const cases=synthetic();
const pin="2c83c698788cff57f6317bddcf712e7acfbea7d8",repo="Kevin-Mattheus-Moerman/BodyParts3D",file="FMA13395.stl",expected="c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b";
let b,error;for(let attempt=0;attempt<3&&!b;attempt++)for(const root of ["https://raw.githubusercontent.com/"+repo+"/"+pin+"/assets/BodyParts3D_data/stl/","https://cdn.jsdelivr.net/gh/"+repo+"@"+pin+"/assets/BodyParts3D_data/stl/"]){try{const r=await fetch(root+file,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status);const x=Buffer.from(await r.arrayBuffer());assert.equal(createHash("sha256").update(x).digest("hex"),expected);b=x;break}catch(e){error=e;console.warn(String(e))}}
if(!b)throw error;
let report={scope:"Synthetic depth sampling and actual immutable scapula source topology only. No full signed-distance or clinical claim.",syntheticCases:cases,sourceSHA:expected,releaseReady:false};
try{
 const a=exactRawMaterialSource(b);assert(a.gate.sourceExact&&a.gate.topologyOK&&a.materialGate.topologyOK&&a.materialGate.materialReady);const V=Array.from({length:a.positions.length/3},(_,i)=>Array.from(a.positions.slice(i*3,i*3+3))),F=Array.from({length:a.faces.length/3},(_,i)=>Array.from(a.faces.slice(i*3,i*3+3)));
 const d=makeDepthSampler(F.map(f=>f.map(i=>V[i]))),rows=[];
 // Exact vertices must classify on the surface; sample in neutral source mm.
 for(let i=0;i<20;i++){const j=Math.floor(i*V.length/20),r=d.depth(V[j]);rows.push({vertex:j,resolved:r.resolved,depth:r.depth});assert(r.resolved&&r.depth<=1e-7)}
 report={...report,topologyOK:true,materialReady:true,sourceFaces:a.sourceFaces.length/3,sourceVertices:a.sourcePositions.length/3,materialFaces:F.length,materialVertices:V.length,omittedPairs:a.omittedPairs.length,components:a.materialGate.components,sourceVertexSamples:rows};
}catch(e){report={...report,topologyOK:false,materialReady:false,unresolved:String(e)}}
console.log("V077_CLOSED_SCAPULA_TEST "+JSON.stringify(report));
