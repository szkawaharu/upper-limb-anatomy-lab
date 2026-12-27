/** Research-only exact source shell containment certificate via conservative
 * distance-to-surface bounds on recursively subdivided source triangles.
 * No source face, winding, attachment or coordinate is edited. A source
 * point sampler is not an exact self-intersection or clinical certificate. */
import {readFileSync} from "node:fs";
import {join} from "node:path";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
const cache=process.env.ATLAS_CACHE||"/tmp/upper-limb-atlas",at=(P,i)=>[P[3*i],P[3*i+1],P[3*i+2]],add=(a,b)=>a.map((x,k)=>x+b[k]),sub=(a,b)=>a.map((x,k)=>x-b[k]),mul=(a,t)=>a.map(x=>x*t),len=a=>Math.hypot(...a),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a.reduce((s,x,k)=>s+x*b[k],0),eps=1e-5,MAX_DEPTH=10;
const buf=readFileSync(join(cache,"FMA79979.stl")),z=exactRawMaterialSource(buf),P=z.positions,F=z.faces,n=F.length/3;
assert(z.gate.sourceExact&&z.materialGate.topologyOK&&!z.materialGate.materialReady);
const parent=Int32Array.from({length:n},(_,i)=>i),root=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i},edges=new Map();
for(let i=0;i<n;i++)for(let k=0;k<3;k++){const a=F[3*i+k],b=F[3*i+(k+1)%3],key=Math.min(a,b)+":"+Math.max(a,b),j=edges.get(key);if(j===undefined)edges.set(key,i);else{const x=root(i),y=root(j);if(x!==y)parent[y]=x}}
const by=new Map();for(let i=0;i<n;i++){const k=root(i);if(!by.has(k))by.set(k,[]);by.get(k).push(i)}
function box(tris){const b=[0,1,2].map(()=>[Infinity,-Infinity]);for(const t of tris)for(const p of t)for(let k=0;k<3;k++){b[k][0]=Math.min(b[k][0],p[k]);b[k][1]=Math.max(b[k][1],p[k])}return b}
function boxDistance(a,b){return Math.hypot(...a.map(([lo,hi],k)=>Math.max(0,b[k][0]-hi,lo-b[k][1])))}
const comp=[];for(const ids of by.values()){
 const tris=ids.map(i=>[0,1,2].map(k=>at(P,F[3*i+k]))),center=tris[0][0];let volume=0;for(const t of tris){const [a,b,c]=t.map(p=>sub(p,center));volume+=dot(a,cross(b,c))/6}
 comp.push({id:comp.length,ids,tris,box:box(tris),volume,sampler:makeDepthSampler(tris)});
}
const outer=comp.reduce((a,b)=>a.volume>b.volume?a:b),neg=comp.filter(x=>x.volume< -1e-8),tiny=comp.filter(x=>x!==outer&&x.volume>=0);assert.equal(neg.length,1);assert(tiny.every(x=>x.volume>1e-8));
const cavity=neg[0];
function proof(A,B,wantInside){
 let checked=0,certified=0,subdivided=0,failed=0,unresolved=0,maxDepth=0,minClearance=Infinity;const failures=[];
 function rec(t,depth,face){
  checked++;maxDepth=Math.max(maxDepth,depth);
  const bboxGap=boxDistance(box([t]),B.box);if(!wantInside&&bboxGap>eps){certified++;minClearance=Math.min(minClearance,bboxGap);return true}
  const c=mul(t.reduce(add,[0,0,0]),1/3),radius=Math.max(...t.map(p=>len(sub(p,c)))),d=B.sampler.depth(c),nearest=Math.sqrt(B.sampler.nearest2(c));
  if(d.resolved&&d.inside===wantInside&&nearest-radius>eps){certified++;minClearance=Math.min(minClearance,nearest-radius);return true}
  if(d.resolved&&d.inside!==wantInside&&nearest>eps){failed++;if(failures.length<8)failures.push({face,depth,reason:"opposite parity",nearest,radius,center:c});return false}
  if(depth>=MAX_DEPTH){unresolved++;if(failures.length<8)failures.push({face,depth,reason:"insufficient separation bound",nearest,radius,resolved:d.resolved});return false}
  subdivided++;const [a,b,c0]=t,ab=mul(add(a,b),.5),bc=mul(add(b,c0),.5),ca=mul(add(c0,a),.5);
  // Short-circuit this face on first failing child, retain exact status.
  return rec([a,ab,ca],depth+1,face)&&rec([ab,b,bc],depth+1,face)&&rec([ca,bc,c0],depth+1,face)&&rec([ab,bc,ca],depth+1,face);
 }
 let facesOK=0;for(let i=0;i<A.tris.length;i++)if(rec(A.tris[i],0,z.sourceFaceIds[A.ids[i]]))facesOK++;
 return {sourceComponent:A.id,against:B.id,relation:wantInside?"inside":"outside",faces:A.tris.length,facesOK,checkedCells:checked,certifiedCells:certified,subdividedCells:subdivided,failed,unresolved,maxDepth,minClearanceBoundMm:Number.isFinite(minClearance)?minClearance:null,failures,certifiedAll:facesOK===A.tris.length&&!failed&&!unresolved};
}
const checks=[proof(cavity,outer,true),proof(outer,cavity,false)];
for(const x of tiny){checks.push(proof(x,outer,false),proof(outer,x,false),proof(x,cavity,false),proof(cavity,x,false))}
if(tiny.length>1)for(let i=0;i<tiny.length;i++)for(let j=i+1;j<tiny.length;j++)checks.push(proof(tiny[i],tiny[j],false),proof(tiny[j],tiny[i],false));
const containerSeparation=checks.every(x=>x.certifiedAll),signedCandidate=comp.reduce((n,x)=>n+x.volume,0);
console.log("V077_STERN_NESTED_SHELL "+JSON.stringify({scope:"Original sternocostal closed source shells only. Recursive centroid distance greater than triangle radius certifies selected face cannot cross opposing surface, given closed-surface parity. BBox separation handles outside cells. Finite conservative floating-point sampling, not within-shell self or source anatomical/volume validation. No face/winding/coordinates changed.",sourceSHA:createHash("sha256").update(buf).digest("hex"),sourceExact:true,sourceMaterialReady:z.materialGate.materialReady,components:comp.map(({ids,tris,sampler,...x})=>({...x,faces:ids.length})),outer:outer.id,cavity:cavity.id,checks,containerSeparation,signedNetVolumeHypothesisMm3:containerSeparation?signedCandidate:null,sourceModified:false,selfVerified:false,releaseReady:false}));
