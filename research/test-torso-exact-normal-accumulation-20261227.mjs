import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {performance} from 'node:perf_hooks';
import {exactScalarNormalsMesh,makeTorsoParser} from './torso-exact-normal-accumulation-20261227.mjs';

// Read actual branch source function bodies. This test intentionally fails if
// the source is reorganized; do not silently compare against a stale reference.
const index=readFileSync(new URL('../index.html',import.meta.url),'utf8');
const lines=index.split('\n'), line=prefix=>{
 const a=lines.filter(s=>s.startsWith(prefix));assert.equal(a.length,1,prefix);return a[0];
};
const meshLine=line('function mesh(vertices,faces)');
const parserStart=index.indexOf('function v57ParseSTL(buffer,entry){');
const parserEnd=index.indexOf('async function v57FetchEntry(entry){',parserStart);
assert.ok(parserStart>=0&&parserEnd>parserStart);
const source=[line('const V=(x=0'),meshLine,line('const atlasScale='),line('const SOURCE_ORIGIN='),line('function atlasToWorld(p)'),index.slice(parserStart,parserEnd)].join('\n');
const f=new Function(source+';return {v57ParseSTL,atlasToWorld,mesh,sub,cross,len}')();
const scalarOnly=new Function(source.replace(meshLine,exactScalarNormalsMesh.toString().replace('exactScalarNormalsMesh','mesh'))+';return v57ParseSTL')();
const parsers={base:f.v57ParseSTL,hash:makeTorsoParser({...f,scalarNormals:false}),scalarOnly,scalarAndDegenerate:makeTorsoParser({...f,hashIndex:false}),combined:makeTorsoParser(f)};
const mf=line('const V57_MANIFEST=Object.freeze('),manifest=JSON.parse(mf.slice('const V57_MANIFEST=Object.freeze('.length,mf.lastIndexOf(')')));
const sourceRef='2c83c698788cff57f6317bddcf712e7acfbea7d8';
assert.ok(line('const V57_SOURCE=').includes(sourceRef),'different atlas source');
const ids=['C1','discC3','cartL4','R11','R6','L6','manubrium'];
const assetDir=process.argv.includes('--asset-dir')?process.argv[process.argv.indexOf('--asset-dir')+1]:null;
const baseURL='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/'+sourceRef+'/assets/BodyParts3D_data/stl/';
const median=a=>[...a].sort((a,b)=>a-b)[Math.floor(a.length/2)];
function compareMesh(a,b){
 for(const k of ['vertices','normals','faces']){
  assert.equal(a[k].length,b[k].length,k+' length');
  for(let i=0;i<a[k].length;i++){if(k==='faces'){assert.ok(Object.is(a[k][i],b[k][i]),k+' '+i)}else for(let j=0;j<3;j++)assert.ok(Object.is(a[k][i][j],b[k][i][j]),k+' '+i+','+j);}
 }
}
async function bytes(e){
 const b=assetDir?readFileSync(join(assetDir,e.file)):await(async()=>{const r=await fetch(baseURL+e.file,{signal:AbortSignal.timeout(120000)});assert.ok(r.ok,e.file+' '+r.status);return Buffer.from(await r.arrayBuffer())})();
 assert.equal(b.length,e.bytes);assert.equal(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),e.sha);
 return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);
}
const real=[],dynamic=[];
for(const id of ids){
 const e=manifest.find(x=>x.id===id);assert.ok(e,id);const b=await bytes(e),base=parsers.base(b,e),times={};
 for(const [k,p]of Object.entries(parsers)){compareMesh(base,p(b,e));times[k]=[];}
 for(let j=0;j<7;j++){const keys=Object.keys(parsers);for(const k of keys.slice(j%keys.length).concat(keys.slice(0,j%keys.length))){const t=performance.now(),got=parsers[k](b,e);times[k].push(performance.now()-t);compareMesh(base,got);}}
 real.push({id,sourceGitBlobSHA:e.sha,bytes:e.bytes,vertices:base.vertices.length,triangles:base.faces.length/3,exact:true,times,medianMs:Object.fromEntries(Object.entries(times).map(([k,v])=>[k,median(v)]))});
 if(['C1','R6','L6'].includes(id)){const tt={base:[],scalar:[]};for(let i=0;i<7;i++){const verts=base.vertices.map(([x,y,z])=>[x+Math.cos(y+i*.04)*.0001,y+Math.sin(z+i*.06)*.00013,z+Math.sin(x+i*.03)*.0001]),res={};for(const k of (i%2?['scalar','base']:['base','scalar'])){const t=performance.now();res[k]=(k==='base'?f.mesh:exactScalarNormalsMesh)(verts,base.faces);tt[k].push(performance.now()-t);}compareMesh(res.base,res.scalar);}dynamic.push({id,frames:7,exact:true,times:tt,medianMs:{base:median(tt.base),scalar:median(tt.scalar)}});}
}
let seed=0x83045721;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;}
for(let i=0;i<1500;i++){
 const count=3+(rnd()*90|0),verts=Array.from({length:count},()=>Array.from({length:3},()=>{const x=rnd();return x<.04?-0:x<.08?0:x<.22?(rnd()-.5)*1e-8:x<.24?(rnd()-.5)*1e8:(rnd()-.5)*20;})),faces=[];
 for(let j=0;j<(rnd()*200|0)+1;j++)faces.push(rnd()*count|0,rnd()*count|0,rnd()*count|0);
 compareMesh(f.mesh(verts,faces),exactScalarNormalsMesh(verts,faces));
}
const specialVerts=[[0,-0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1]];
for(const faces of [[0,1,2,0,2,1],[0,0,0,1,1,1],[0,1,3,0,3,2,4,0,1],[0,1,2,3,2,1],[]])compareMesh(f.mesh(specialVerts,faces),exactScalarNormalsMesh(specialVerts,faces));
for(let i=0;i<64;i++){
 const b=new ArrayBuffer(i%3===0?80:134),d=new DataView(b);if(b.byteLength>=84)d.setUint32(80,i%3===1?0:2,true);const e={id:'test'+i,bytes:b.byteLength};
 let message;try{parsers.base(b,e);assert.fail('malformed not rejected')}catch(err){message=err.message;}
 for(const [k,p] of Object.entries(parsers))assert.throws(()=>p(b,e),err=>err.message===message,k);
}
console.log(JSON.stringify({scope:'Exact CPU mesh parsing/normal accumulation; no browser, GPU, operation or release claim.',real,dynamic,synthetic:{random:1500,special:5,malformed:64},allPassed:true},null,2));
