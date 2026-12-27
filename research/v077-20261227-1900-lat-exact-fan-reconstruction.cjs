/* Research-only exact-coordinate latissimus source fan reconstruction.
   node research/v077-20261227-1900-lat-exact-fan-reconstruction.cjs FMA13358.stl [output-prefix]
   Source coordinates never move. Only the isolated opposed duplicate face pair
   is omitted. Pairings by surface normal continuity are hypotheses, not clinical
   or full geometric validation. No application source or deployed site changed. */
function deriveLatSource(bytes){
 const d=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),n=d.getUint32(80,true);
 if(bytes.byteLength!==11398984||n!==227978||n*50+84!==bytes.byteLength)throw Error("source size/count mismatch");
 const V=[],lookup=new Map(),F=[],groups=new Map(),inc=[];
 for(let i=0;i<n;i++){const f=[];for(let j=0;j<3;j++){const k=96+i*50+j*12,p=[d.getFloat32(k,true),d.getFloat32(k+4,true),d.getFloat32(k+8,true)],h=p.join(",");let x=lookup.get(h);if(x===undefined){x=V.length;lookup.set(h,x);V.push(p);inc.push(0)}f.push(x);inc[x]++}const h=f.slice().sort((a,b)=>a-b).join(","),z=groups.get(h)||[];z.push(i);groups.set(h,z);F.push(f)}
 const removed=new Set();for(const g of groups.values())if(g.length===2&&F[g[0]].every(i=>inc[i]===2)){const parity=f=>(Number(f[0]>f[1])+Number(f[0]>f[2])+Number(f[1]>f[2]))%2;if(parity(F[g[0]])!==parity(F[g[1]]))for(const i of g)removed.add(i)}
 const original=F.map((f,i)=>({f,raw:i})).filter(x=>!removed.has(x.raw)),faces=original.map(x=>x.f);
 class UF{constructor(n){this.p=Int32Array.from({length:n},(_,i)=>i);this.sz=new Int32Array(n).fill(1)}find(x){while(this.p[x]!==x){this.p[x]=this.p[this.p[x]];x=this.p[x]}return x}join(a,b){a=this.find(a);b=this.find(b);if(a===b)return;if(this.sz[a]<this.sz[b]){let t=a;a=b;b=t}this.p[b]=a;this.sz[a]+=this.sz[b]}}
 const sub=(a,b)=>a.map((v,k)=>v-b[k]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],norm=a=>Math.hypot(...a);
 const normals=faces.map(f=>{let [a,b,c]=f.map(i=>V[i]);let q=cross(sub(b,a),sub(c,a)),l=norm(q);if(!l)throw Error("zero-area source face");return q.map(x=>x/l)});
 function edgesOf(F,num){let E=new Map();for(let i=0;i<F.length;i++)for(let j=0;j<3;j++){const a=F[i][j],b=F[i][(j+1)%3],k=Math.min(a,b)*num+Math.max(a,b),e=E.get(k)||[];e.push({i,j,a,b});E.set(k,e)}return E}
 const edges=edgesOf(faces,V.length),faceUF=new UF(faces.length),corner=new UF(faces.length*3),non=[],audit=[];
 function link(C,x,y){if(x.a!==y.b||x.b!==y.a)throw Error("same-direction edge pairing");C.join(x.i*3+x.j,y.i*3+(y.j+1)%3);C.join(x.i*3+(x.j+1)%3,y.i*3+y.j)}
 for(const [k,e]of edges){const bal=e.reduce((s,x)=>s+(x.a<x.b?1:-1),0);if(e.length===2&&bal===0){faceUF.join(e[0].i,e[1].i);link(corner,e[0],e[1])}else if(e.length>2)non.push(e);else throw Error("unpaired source edge")}
 function perms(a){if(a.length<=1)return [a];const r=[];for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>i!==j)))r.push([a[i],...p]);return r}
 for(const e of non){const groups=new Map();for(const x of e){const k=faceUF.find(x.i),z=groups.get(k)||[];z.push(x);groups.set(k,z)}let pairs,reason,margin=null;
  if([...groups.values()].every(z=>z.length===2&&z[0].a===z[1].b&&z[0].b===z[1].a)){pairs=[...groups.values()];reason="sheet-component"}
  else {const pos=e.filter(x=>x.a<x.b),neg=e.filter(x=>x.a>x.b);if(pos.length!==neg.length||pos.length>5)throw Error("ambiguous edge");const scores=perms(neg).map(p=>({p,score:pos.reduce((s,x,i)=>s+dot(normals[x.i],normals[p[i].i]),0)})).sort((a,b)=>b.score-a.score);if(scores.length<2||(margin=scores[0].score-scores[1].score)<.25)throw Error("normal pairing lacks margin");pairs=pos.map((x,i)=>[x,scores[0].p[i]]);reason="normal-continuity-hypothesis"}
  for(const [x,y]of pairs)link(corner,x,y);
  audit.push({sourceEdge:[e[0].a,e[0].b],incidentRawFaces:e.map(x=>original[x.i].raw),pairs:pairs.map(([x,y])=>[original[x.i].raw,original[y.i].raw]),reason,margin});
 }
 const map=new Map(),clones=[],out=[];for(let i=0;i<faces.length;i++){const f=[];for(let j=0;j<3;j++){const k=corner.find(i*3+j);let x=map.get(k);if(x===undefined){x=clones.length;map.set(k,x);clones.push(faces[i][j])}else if(clones[x]!==faces[i][j])throw Error("source vertex mixing");f.push(x)}out.push(f)}
 // Independent re-read of derived edge pairing and vertex links. Every
 // face corner keeps original exact coordinate identity.
 const E=edgesOf(out,clones.length),linkUF=new UF(out.length*3),U=new UF(clones.length),cornerDegree=new Uint8Array(out.length*3);
 for(const e of E.values()){if(e.length!==2||e[0].a!==e[1].b||e[0].b!==e[1].a)throw Error("derived edge not closed/oriented");link(linkUF,e[0],e[1]);for(const x of e){cornerDegree[x.i*3+x.j]++;cornerDegree[x.i*3+(x.j+1)%3]++}U.join(e[0].a,e[0].b)}
 const linksPerVertex=new Map();for(let i=0;i<out.length;i++)for(let j=0;j<3;j++){if(clones[out[i][j]]!==faces[i][j]||cornerDegree[i*3+j]!==2)throw Error("source or vertex-link mismatch");const k=out[i][j],r=linkUF.find(i*3+j),z=linksPerVertex.get(k);if(z!==undefined&&z!==r)throw Error("multiple disconnected link cycles for derived vertex");linksPerVertex.set(k,r)}
 let comp=new Map();for(let i=0;i<clones.length;i++){const k=U.find(i),z=comp.get(k)||{v:0,e:0,f:0};z.v++;comp.set(k,z)}for(const e of E.values())comp.get(U.find(e[0].a)).e++;for(const f of out)comp.get(U.find(f[0])).f++;
 const components=[...comp.values()].map(z=>({...z,euler:z.v-z.e+z.f,genus:(2-z.v+z.e-z.f)/2})).sort((a,b)=>b.v-a.v);
 return {vertices:clones.map(i=>V[i]),faces:out,sourceVertexIds:clones,sourceFaceIds:original.map(x=>x.raw),audit:{sourceVertices:V.length,sourceFaces:F.length,isolatedOppositeFacesRemoved:[...removed],vertices:clones.length,faces:out.length,sourceCoordinatesIdentical:true,closedOrientedEdgeIncidence:true,vertexLinksSingleCycle:true,components,nonmanifoldEdgePairings:audit,releaseReady:false}};
}
module.exports={deriveLatSource};
if(typeof require!=="undefined"&&require.main===module){
 const fs=require("fs"),crypto=require("crypto"),os=require("os"),assert=require("assert");
 const bytes=fs.readFileSync(process.argv[2]);assert.equal(crypto.createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex"),"4cce6b7544a518669e80bd6f03ac29cfdb7f5d1d");const r=deriveLatSource(bytes);
 if(process.argv[3]){assert.equal(os.endianness(),"LE");const p=process.argv[3];for(const [suffix,a] of [[".positions.f64",Float64Array.from(r.vertices.flat())],[".faces.u32",Uint32Array.from(r.faces.flat())],[".source-vertex.u32",Uint32Array.from(r.sourceVertexIds)],[".source-face.u32",Uint32Array.from(r.sourceFaceIds)]])fs.writeFileSync(p+suffix,Buffer.from(a.buffer,a.byteOffset,a.byteLength));fs.writeFileSync(p+".audit.json",JSON.stringify(r.audit,null,2))}
 console.log(JSON.stringify(r.audit,null,2));
}
