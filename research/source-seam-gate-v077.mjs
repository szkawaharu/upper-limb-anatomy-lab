/**
 * Research-only audit for source seam-split candidates. Does not repair a
 * surface, choose attachment sites, claim anatomy, or admit production use.
 * Source corner positions and face order must be identical; topological
 * duplication alone may change vertex indices. No dropped or added faces.
 */
function auditSourceSeamCandidate({sourcePositions,sourceFaces,candidatePositions,candidateFaces,sourceOwner,candidateOwner,minComponentVolume=1e-8}){
 const fail=(reason)=>({topologyOK:false,sourceExact:false,ownersExact:false,materialReady:false,releaseReady:false,reason});
 const seq=x=>Array.isArray(x)||ArrayBuffer.isView(x);
 if(![sourcePositions,sourceFaces,candidatePositions,candidateFaces,sourceOwner,candidateOwner].every(seq))return fail("missing arrays");
 const ns=sourcePositions.length/3,nc=candidatePositions.length/3;
 if(!Number.isInteger(ns)||!Number.isInteger(nc)||!ns||!nc||sourceFaces.length!==candidateFaces.length||!sourceFaces.length||sourceFaces.length%3||sourceOwner.length!==ns||candidateOwner.length!==nc||!Number.isFinite(minComponentVolume)||minComponentVolume<0)return fail("invalid dimensions");
 if(!Array.from(sourcePositions).every(Number.isFinite)||!Array.from(candidatePositions).every(Number.isFinite))return fail("nonfinite coordinates");
 const validOwner=x=>Number.isInteger(x)&&x>=0&&x<=2;
 if(!Array.from(sourceOwner).every(validOwner)||!Array.from(candidateOwner).every(validOwner))return fail("invalid source owner");
 const edges=new Map(),links=Array.from({length:nc},()=>null),used=new Set(),sourceUsed=new Set(),nf=sourceFaces.length/3;
 const faceParent=Int32Array.from({length:nf},(_,i)=>i);const root=i=>{while(faceParent[i]!==i){faceParent[i]=faceParent[faceParent[i]];i=faceParent[i]}return i};const join=(a,b)=>{a=root(a);b=root(b);if(a!==b)faceParent[b]=a};
 function link(v,a,b){let m=links[v];if(!m)links[v]=m=new Map();let ls=m.get(a);if(!ls)m.set(a,ls=[]);ls.push(b);ls=m.get(b);if(!ls)m.set(b,ls=[]);ls.push(a)}
 for(let i=0;i<nf;i++){
  const tri=[],src=[];
  for(let k=0;k<3;k++){
   const u=sourceFaces[3*i+k],v=candidateFaces[3*i+k];
   if(!Number.isInteger(u)||u<0||u>=ns||!Number.isInteger(v)||v<0||v>=nc)return fail("index out of bounds");
   for(let q=0;q<3;q++){if(sourcePositions[3*u+q]!==candidatePositions[3*v+q])return fail("source corner moved or reordered");}
   if(sourceOwner[u]!==candidateOwner[v])return fail("source corner owner changed");
   tri.push(v);src.push(u);used.add(v);sourceUsed.add(u);
  }
  if(new Set(tri).size!==3||new Set(src).size!==3)return fail("degenerate face indices");
  const [a,b,c]=tri;
  const x=[0,1,2].map(k=>candidatePositions[b*3+k]-candidatePositions[a*3+k]),y=[0,1,2].map(k=>candidatePositions[c*3+k]-candidatePositions[a*3+k]);
  const cross=[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]];
  if(!cross.every(Number.isFinite)||!cross.some(v=>v!==0))return fail("zero or invalid face area");
  for(const [u,v] of [[a,b],[b,c],[c,a]]){const key=u<v?u+":"+v:v+":"+u;let r=edges.get(key);if(!r)edges.set(key,r=[]);r.push({u,v,face:i});if(r.length>2)return fail("nonmanifold edge");}
  link(a,b,c);link(b,c,a);link(c,a,b)
 }
 if(used.size!==nc||sourceUsed.size!==ns)return fail("unused source or candidate vertex");
 for(const r of edges.values()){if(r.length!==2)return fail("open edge");if(r[0].u!==r[1].v||r[0].v!==r[1].u)return fail("orientation mismatch");join(r[0].face,r[1].face)}
 for(const m of links){
  if(!m||!m.size||[...m.values()].some(a=>a.length!==2))return fail("invalid vertex link degree");
  const seen=new Set(),todo=[m.keys().next().value];while(todo.length){const v=todo.pop();if(seen.has(v))continue;seen.add(v);todo.push(...m.get(v))}
  if(seen.size!==m.size)return fail("disconnected vertex link");
 }
 const comp=new Map();
 for(let i=0;i<nf;i++){const key=root(i);let row=comp.get(key);if(!row){const j=candidateFaces[3*i];row={center:[0,1,2].map(k=>candidatePositions[3*j+k]),volume:0,faces:0};comp.set(key,row)}
  const [a,b,c]=[0,1,2].map(j=>[0,1,2].map(k=>candidatePositions[3*candidateFaces[3*i+j]+k]-row.center[k]));
  const v=(a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]))/6;
  row.volume+=v;row.faces++;
 }
 const components=[...comp.values()].map(({faces,volume})=>({faces,signedVolume:volume}));
 const materialReady=components.every(c=>Number.isFinite(c.signedVolume)&&c.signedVolume>minComponentVolume);
 const owners={origin:0,insertion:0,free:0};
 for(const o of candidateOwner)owners[o===1?"origin":o===2?"insertion":"free"]++;
 return {topologyOK:true,sourceExact:true,ownersExact:true,materialReady,releaseReady:false,faces:nf,sourceVertices:ns,candidateVertices:nc,components,owners,reason:materialReady?"exact source topology only; anatomy, shape, contact and device gates separate":"nonpositive or tiny material component"};
}
export {auditSourceSeamCandidate};
