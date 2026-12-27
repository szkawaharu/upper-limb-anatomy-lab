/** Read-only research probe of the existing public static host. No deploy,
 * no protected data, and no inference about a future bundle URL. */
import {webkit} from "playwright";
import assert from "node:assert/strict";
const origin="https://szkawaharu.github.io",root=origin+"/upper-limb-anatomy-lab/",browser=await webkit.launch({headless:true}),page=await browser.newPage();
try{
 // Use the existing origin without launching the actual body or fetching its
 // atlases. Only two existing public resources are requested read-only.
 await page.route(root,r=>r.fulfill({status:200,contentType:"text/html",body:"<!doctype html><title>Read-only range compatibility probe</title>"}));
 await page.goto(root);
 const result=await page.evaluate(async({root})=>{
  const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",b)),x=>x.toString(16).padStart(2,"0")).join("");
  const rows=[];
  for(const file of ["index.html","engine/muscle-deformation.js"]){
   try{
    const url=root+file,full=await fetch(url,{cache:"no-store",signal:AbortSignal.timeout(15000)});
    const data=await full.arrayBuffer(),n=1024;
    if(!full.ok||data.byteLength<n||data.byteLength>4*1024*1024)throw Error("unexpected public source response");
    const r=await fetch(url,{headers:{Range:"bytes=0-1023"},cache:"no-store",signal:AbortSignal.timeout(15000)}),header=r.headers.get("Content-Range");
    let bytes=0,exact=false;
    if(r.status===206){const b=await r.arrayBuffer();bytes=b.byteLength;exact=bytes===n&&header===`bytes 0-1023/${data.byteLength}`&&await H(b)===await H(data.slice(0,n))}
    else await r.body?.cancel().catch(()=>{});
    rows.push({file,fullStatus:full.status,fullBytes:data.byteLength,fullSHA:await H(data),partialStatus:r.status,contentRange:header,bytes,exact,encoding:r.headers.get("Content-Encoding"),acceptRanges:r.headers.get("Accept-Ranges"),sameETag:full.headers.get("ETag")===r.headers.get("ETag")});
   }catch(e){rows.push({file,error:String(e),exact:false})}
  }
  return {rows,origin:location.origin};
 },{root});
 assert.equal(result.origin,origin);
 console.log("V077_EXISTING_HOST_RANGE "+JSON.stringify({scope:"Read-only actual normal WebKit requests against two existing public text resources. No future bundle deployed, so binary range compatibility remains to verify. HTTP 200 or error is not success.",...result,allSampleRangesExact:result.rows.every(x=>x.exact),releaseReady:false}));
}finally{await browser.close()}
