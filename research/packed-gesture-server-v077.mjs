/** Research-only local CI server for the original viewer and exact generated
 * stock field chart. No source changes, no external deployment. */
import {createServer} from "node:http";
import {readFile} from "node:fs/promises";
import {resolve,extname,sep} from "node:path";
import assert from "node:assert/strict";
export async function packedGestureServer(root=process.cwd()){
 root=resolve(root);let byName=null,bundle=null,entries=null,delay=300;const requests=[];
 const server=createServer(async(req,res)=>{
  const u=new URL(req.url,"http://local"),path=u.pathname;
  try{
   if(path.startsWith("/qa-packed/asset/")){
    const s=byName?.get(path.split("/").at(-1));if(!s){res.writeHead(404).end();return}
    requests.push({kind:"individual",file:s.name,bytes:s.packed.length});
    res.writeHead(200,{"Content-Type":"application/octet-stream","Cache-Control":"no-store","Content-Length":s.packed.length});
    setTimeout(()=>res.end(s.packed),delay);return;
   }
   if(path==="/qa-packed/bundle"){
    const m=/^bytes=(\d+)-(\d+)$/.exec(req.headers.range||"");if(!bundle||!m){res.writeHead(416).end();return}
    const a=Number(m[1]),b=Number(m[2]);if(a<0||b<a||b>=bundle.length){res.writeHead(416).end();return}
    const bytes=bundle.subarray(a,b+1);requests.push({kind:"range",start:a,end:b,bytes:bytes.length});
    res.writeHead(206,{"Content-Type":"application/octet-stream","Cache-Control":"no-store","Content-Range":`bytes ${a}-${b}/${bundle.length}`,"Content-Length":bytes.length});
    setTimeout(()=>res.end(bytes),delay);return;
   }
   const f=resolve(root,"."+decodeURIComponent(path));
   if(f!==root&&!f.startsWith(root+sep)){res.writeHead(403).end();return}
   const file=f===root?resolve(root,"index.html"):f,data=await readFile(file);
   res.writeHead(200,{"Content-Type":({".html":"text/html",".js":"text/javascript",".mjs":"text/javascript",".json":"application/json",".png":"image/png"})[extname(file)]||"application/octet-stream","Cache-Control":"no-store"}).end(data);
  }catch{if(!res.headersSent)res.writeHead(404);res.end()}
 });
 await new Promise((resolve,reject)=>{server.once("error",reject);server.listen(0,"127.0.0.1",resolve)});
 const origin="http://127.0.0.1:"+server.address().port;
 return {url:origin+"/index.html",origin,requests,close:()=>new Promise(r=>server.close(r)),install(shards){
  assert(!bundle&&shards.length===69);
  byName=new Map(shards.map(s=>[s.name,s]));assert.equal(byName.size,shards.length);
  bundle=Buffer.concat(shards.map(s=>s.packed));let at=0;
  entries=shards.map(s=>{const e={url:origin+"/qa-packed/asset/"+s.name,offset:at,bytes:s.packed.length,sha:s.meta.sha,angle:s.angle,id:s.name.split("-")[0],c:s.meta,stride:s.stride};at+=s.packed.length;return e});
  assert.equal(at,bundle.length);return {bundleURL:origin+"/qa-packed/bundle",total:bundle.length,entries,delay};
 }};
}
