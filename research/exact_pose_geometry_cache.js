/* Exact CPU geometry cache for repeated rendered poses. Stores only
 * Float32 positions/normals already computed by the validated renderer.
 * It never quantizes angles, approximates normals, changes geometry, or
 * stores WebGL handles. Callers must include all source and pose inputs
 * in a key and separately validate actual display/context. */
(function(root){
  'use strict';
  function key(namespace,values){
    if(typeof namespace!=='string'||!Array.isArray(values)||values.some(x=>typeof x!=='number'||!Number.isFinite(x)))throw Error('invalid pose key');
    return JSON.stringify([namespace,...values.map(x=>Object.is(x,-0)?'-0':String(x))]);
  }
  class ExactGeometryCache{
    constructor(limitBytes){
      if(!Number.isSafeInteger(limitBytes)||limitBytes<0)throw Error('invalid cache budget');
      this.limit=limitBytes;this.bytes=0;this.peak=0;this.hits=0;this.misses=0;this.evictions=0;this.entries=new Map();
    }
    put(k,positions,normals,metadata){
      if(typeof k!=='string'||!(positions instanceof Float32Array)||!(normals instanceof Float32Array)||positions.length!==normals.length||positions.length%3)throw Error('invalid cache geometry');
      const json=JSON.stringify(metadata);if(json===undefined)throw Error('nonserializable metadata');
      const size=positions.byteLength+normals.byteLength+2*(json.length+k.length);
      if(size>this.limit)return false;
      if(this.entries.has(k)){this.bytes-=this.entries.get(k).size;this.entries.delete(k)}
      while(this.bytes+size>this.limit&&this.entries.size){const first=this.entries.keys().next().value;this.bytes-=this.entries.get(first).size;this.entries.delete(first);this.evictions++}
      this.entries.set(k,{p:new Float32Array(positions),n:new Float32Array(normals),json,size});this.bytes+=size;this.peak=Math.max(this.peak,this.bytes);return true;
    }
    copyInto(k,positions,normals){
      const e=this.entries.get(k);
      if(!e||!(positions instanceof Float32Array)||!(normals instanceof Float32Array)||positions.length!==e.p.length||normals.length!==e.n.length){this.misses++;return null}
      positions.set(e.p);normals.set(e.n);this.entries.delete(k);this.entries.set(k,e);this.hits++;return JSON.parse(e.json);
    }
    clear(){this.entries.clear();this.bytes=0}
    status(){return {bytes:this.bytes,peak:this.peak,limit:this.limit,entries:this.entries.size,hits:this.hits,misses:this.misses,evictions:this.evictions}}
  }
  const api={key,ExactGeometryCache};
  if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.ExactPoseGeometryCache=api;
})(typeof globalThis!=='undefined'?globalThis:this);
