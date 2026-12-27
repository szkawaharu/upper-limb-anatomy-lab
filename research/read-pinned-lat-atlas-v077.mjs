/** Research-only common read-only pinned atlas fetch. Never substitutes
 * file contents or versions; all routes must match exact expected SHA256.
 * Optional temporary runner-local cache avoids duplicate public downloads.
 */
import {createHash} from "node:crypto";
import {readFile,writeFile,mkdir} from "node:fs/promises";
import {join} from "node:path";
const commit="2c83c698788cff57f6317bddcf712e7acfbea7d8",repo="Kevin-Mattheus-Moerman/BodyParts3D",folder="assets/BodyParts3D_data/stl/";
const fileHashes={"FMA13358.stl":"46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5","FMA23130.stl":"6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce"};
const hash=b=>createHash("sha256").update(b).digest("hex");
async function readPinnedSource(name){
 const sha=fileHashes[name];if(!sha)throw Error("unregistered source "+name);
 const cache=process.env.V077_ATLAS_CACHE;
 if(cache){try{const b=await readFile(join(cache,name));if(hash(b)!==sha)throw Error("cached source SHA mismatch");return b}catch(e){if(e.code!=="ENOENT")throw e}}
 const paths=[
  ["https://raw.githubusercontent.com/"+repo+"/"+commit+"/"+folder+name,{}],
  ["https://api.github.com/repos/"+repo+"/contents/"+folder+name+"?ref="+commit,{"Accept":"application/vnd.github.raw+json","User-Agent":"upper-limb-anatomy-lab-research"}]
 ];
 let error;for(let attempt=0;attempt<3;attempt++)for(const [url,headers] of paths){try{
  const r=await fetch(url,{headers,signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status+" from "+new URL(url).hostname);
  const b=Buffer.from(await r.arrayBuffer());if(hash(b)!==sha)throw Error("source SHA mismatch from "+new URL(url).hostname);
  if(cache){await mkdir(cache,{recursive:true});await writeFile(join(cache,name),b)}
  return b;
 }catch(e){error=e;console.warn(name,String(e));await new Promise(r=>setTimeout(r,1000*(attempt+1)))}}
 throw error;
}
export {readPinnedSource};
