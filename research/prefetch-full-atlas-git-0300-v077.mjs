/** Research-only atlas transport. Fetch the same immutable upstream Git objects once,
 * verify their Git blob hashes, and seed only a temporary runner cache. Never edit the
 * application, accept partial atlas data, or substitute a different edition. */
import {execFileSync} from "node:child_process";
import {createHash} from "node:crypto";
import {mkdtempSync,mkdirSync,readFileSync,writeFileSync,renameSync,existsSync,statSync,rmSync} from "node:fs";
import {tmpdir} from "node:os";
import {join,resolve,basename} from "node:path";
import assert from "node:assert/strict";
const SHA="2c83c698788cff57f6317bddcf712e7acfbea7d8";
const PREFIX="assets/BodyParts3D_data/stl";
const URL="https://github.com/Kevin-Mattheus-Moerman/BodyParts3D.git";
const cache=resolve(process.env.ATLAS_CACHE||"/tmp/upper-limb-atlas");
const work=mkdtempSync(join(tmpdir(),"v077-pinned-atlas-"));
const git=(args,opts={})=>execFileSync("git",args,{cwd:work,encoding:"utf8",timeout:210000,maxBuffer:64*1024*1024,...opts});
const appFiles=execFileSync("git",["ls-files","-z"],{encoding:"utf8"}).split("\0")
 .filter(f=>f==="index.html"||/^(?:anatomy|engine)\/.*\.(?:js|mjs|json)$/.test(f)||/^[^/]+\.(?:js|mjs|json)$/.test(f));
const ids=new Set(appFiles.flatMap(f=>[...readFileSync(f,"utf8").matchAll(/\b(?:FMA|BP)\d+\b/g)].map(x=>x[0])));
assert(ids.size>=100,"unexpectedly few exact source identifiers");
const html=readFileSync("index.html","utf8"),required=new Set();
for(const name of ["REAL_MODELS","HAND_FMA"]){const match=html.match(new RegExp("const "+name+"=\\{([^}]+)\\}"));assert(match,"missing numeric map "+name);for(const m of match[1].matchAll(/:\s*(\d+)\b/g))required.add("FMA"+m[1]);}
assert.equal(required.size,32,"numeric bone map count");
for(const name of html.matchAll(/"file":"((?:FMA|BP)\d+)\.stl"/g))required.add(name[1]);
for(const id of required)ids.add(id);
for(const id of ["FMA13358","FMA34680","FMA13395","FMA13322","FMA23464","FMA23130"])ids.add(id);
mkdirSync(cache,{recursive:true});
const receipt={scope:"immutable upstream git transport, not application/geometry acceptance",sha:SHA,sourceFiles:appFiles.length,requestedIds:ids.size,verified:[],notInTree:[]};
try{
 git(["init","-q"]);
 git(["remote","add","origin",URL]);
 git(["config","remote.origin.promisor","true"]);git(["config","remote.origin.partialclonefilter","blob:none"]);
 git(["-c","protocol.version=2","fetch","--no-tags","--depth=1","--filter=blob:none","origin",SHA],{stdio:["ignore","pipe","inherit"]});
 assert.equal(git(["rev-parse","FETCH_HEAD"]).trim(),SHA,"pinned commit mismatch");
 const tree=git(["ls-tree","-r",SHA,"--",PREFIX]).trim().split("\n").map(l=>{const m=l.match(/^\d+ blob ([a-f0-9]{40})\t(.+)$/);assert(m,"unexpected tree entry");return {oid:m[1],path:m[2],id:basename(m[2],".stl")}});
 const selected=tree.filter(x=>x.path.endsWith(".stl")&&ids.has(x.id));
 const found=new Set(selected.map(x=>x.id));receipt.notInTree=[...ids].filter(x=>!found.has(x)).sort();
 assert(selected.length>=150,"pinned source subset incomplete");assert([...required].every(id=>found.has(id)),"required atlas names not in pinned tree");
 assert.equal(selected.length,found.size,"duplicate stl basename");
 const verifiedBlob=(p,oid)=>{
   const b=readFileSync(p);assert(b.length>=84,"short atlas asset "+p);
   const blob=createHash("sha1").update(Buffer.from("blob "+b.length+"\0")).update(b).digest("hex");
   assert.equal(blob,oid,"upstream Git blob identity mismatch "+p);
   return b;
 };
 const missing=selected.filter(x=>{
   const p=join(cache,x.id+".stl");if(!existsSync(p))return true;
   try{verifiedBlob(p,x.oid);return false}catch{return true}
 });
 if(missing.length){
   git(["sparse-checkout","init","--no-cone"]);
   git(["sparse-checkout","set","--no-cone","--stdin"],{input:missing.map(x=>"/"+x.path).join("\n")+"\n"});
   git(["checkout","--detach",SHA],{stdio:["ignore","pipe","inherit"]});
   for(const x of missing){
     const b=verifiedBlob(join(work,x.path),x.oid);
     // Cache only; never overwrite a source or production file.
     const dest=join(cache,x.id+".stl"),tmp=dest+".verify-"+process.pid;
     writeFileSync(tmp,b,{flag:"wx"});renameSync(tmp,dest);
   }
 }
 for(const x of selected){
   const p=join(cache,x.id+".stl");const b=verifiedBlob(p,x.oid);
   receipt.verified.push({id:x.id,gitBlobSha1:x.oid,bytes:b.length,sha256:createHash("sha256").update(b).digest("hex")});
 }
 receipt.verified.sort((a,b)=>a.id.localeCompare(b.id));receipt.allPassed=true;
 console.log("V077_PINNED_ATLAS_PREFETCH "+JSON.stringify(receipt));
}finally{
 rmSync(work,{recursive:true,force:true});
}
