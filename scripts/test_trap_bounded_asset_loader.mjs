import assert from 'node:assert/strict';
import {createBoundedAssetLoader} from './trap_bounded_asset_loader.mjs';
const opts={baseUrl:'https://example.test/assets/',origin:'https://example.test',timeoutMs:30};
const good=createBoundedAssetLoader({...opts,fetchImpl:async(url,init)=>{
 assert.equal(url.href,'https://example.test/assets/pose.gz');assert.equal(init.redirect,'error');return new Response(new Uint8Array([1,2,3]),{headers:{'content-length':'3'}})
}});
assert.deepEqual(await good('pose.gz',3),new Uint8Array([1,2,3]));
for(const name of ['../x','https://evil.test','x?y','evil/name'])await assert.rejects(good(name,3));
await assert.rejects(good('pose.gz',2),/exceeds bound/);
const bad=createBoundedAssetLoader({...opts,fetchImpl:async()=>new Response(new Uint8Array([1,2,3,4]))});
await assert.rejects(bad('pose.gz',3),/exceeds bound/);
let abortObserved=false;
const slow=createBoundedAssetLoader({...opts,fetchImpl:async (url,{signal})=>{signal.addEventListener('abort',()=>abortObserved=true);return new Promise(()=>{})}});
await assert.rejects(slow('pose.gz',3),/timed out/);assert(abortObserved);
assert.throws(()=>createBoundedAssetLoader({...opts,baseUrl:'https://else.test/assets/'}));
console.log('bounded asset loader same-origin, streaming bound, redirect and timeout tests passed');
