#!/usr/bin/env node
/* NDJSON bridge for the native geometry solver's sparse LP row generation.
 * Each request is independent; any error is explicit and sets nonzero exit.
 * A caller must check ok, complete, source identity, and independent proofs.
 */
'use strict';
const {build,buildBatch,uniformSafeScale}=require('./swept-blend-constraints.js');
function processRequest(r){
 if(!r||typeof r!=='object'||!(typeof r.id==='string'&&r.id.length>0||Number.isSafeInteger(r.id)&&r.id>=0))throw new TypeError('request requires stable id');
 if(r.pairs!==undefined&&(r.a!==undefined||r.b!==undefined))throw new TypeError('ambiguous request');
 const opts=r.options??{};if(!opts||typeof opts!=='object'||Array.isArray(opts))throw new TypeError('invalid options');
 const system=r.pairs!==undefined?buildBatch(r.pairs,opts):build({...opts,a:r.a,b:r.b});
 return {id:r.id,ok:true,system,uniform:uniformSafeScale(system)};
}
async function run(){
 const {createInterface}=require('node:readline'),{once}=require('node:events');
 const rl=createInterface({input:process.stdin,crlfDelay:Infinity});
 for await(const line of rl){
  if(!line.trim())continue;
  let request,result;
  try{request=JSON.parse(line);result=processRequest(request)}
  catch(e){const id=request?.id;result={id:typeof id==='string'||typeof id==='number'?id:null,ok:false,error:String(e?.message??e)};process.exitCode=1}
  if(!process.stdout.write(JSON.stringify(result)+'\n'))await once(process.stdout,'drain');
 }
}
if(require.main===module)run().catch(e=>{console.error(String(e?.message??e));process.exitCode=1});
module.exports={processRequest};
