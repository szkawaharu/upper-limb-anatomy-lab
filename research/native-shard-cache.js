/* Bounded exact decoded frame cache. No angle quantization, no geometry
 * approximation. The caller must validate source manifest and compressed
 * and decoded byte integrity before returning a shard from loader. */
(function(root,factory){
  const api=factory();if(typeof module==='object'&&module.exports)module.exports=api;else root.NativeShardCache1030=api;
})(typeof globalThis!=='undefined'?globalThis:this,function(){
  class Cache{
    constructor(limit){
      if(!Number.isSafeInteger(limit)||limit<=0)throw Error('invalid cache limit');
      this.limit=limit;this.entries=new Map();this.pending=new Map();this.pins=new Set();
      this.bytes=0;this.peak=0;this.hits=0;this.misses=0;this.evicted=0;
    }
    pin(keys){this.pins=new Set(keys)}
    has(key){return this.entries.has(key)}
    get(key){const v=this.entries.get(key);if(!v)return null;this.entries.delete(key);this.entries.set(key,v);this.hits++;return v}
    insert(key,v,expectedBytes){
      if(!(v instanceof Float32Array)||!Number.isSafeInteger(expectedBytes)||expectedBytes<=0||v.byteLength!==expectedBytes||v.byteLength>this.limit||v.byteOffset!==0||v.buffer.byteLength!==v.byteLength)throw Error('invalid exact shard');
      const old=this.entries.get(key);
      if(old){if(old.byteLength!==expectedBytes)throw Error('conflicting shard size');return this.get(key)}
      const needed=this.bytes+expectedBytes-this.limit;
      if(needed>0){
        let available=0;const victims=[];
        for(const [k,a] of this.entries){if(this.pins.has(k))continue;victims.push([k,a]);available+=a.byteLength;if(available>=needed)break}
        if(available<needed)throw Error('pinned shard budget exceeded');
        for(const [k,a] of victims){this.entries.delete(k);this.bytes-=a.byteLength;this.evicted++}
      }
      this.entries.set(key,v);this.bytes+=v.byteLength;this.peak=Math.max(this.peak,this.bytes);return v;
    }
    async load(key,expectedBytes,loader){
      const existing=this.get(key);if(existing){if(existing.byteLength!==expectedBytes)throw Error('conflicting shard size');return existing}
      if(this.pending.has(key)){const p=this.pending.get(key);if(p.expected!==expectedBytes)throw Error('conflicting pending size');return p.promise}
      this.misses++;
      const promise=Promise.resolve().then(loader).then(v=>this.insert(key,v,expectedBytes)).finally(()=>this.pending.delete(key));
      this.pending.set(key,{expected:expectedBytes,promise});return promise;
    }
    status(){return {bytes:this.bytes,peak:this.peak,limit:this.limit,hits:this.hits,misses:this.misses,evicted:this.evicted,pending:this.pending.size,keys:[...this.entries.keys()],pins:[...this.pins]}}
  }
  function validateLayout(shards,count,stride){
    if(!Array.isArray(shards)||!Number.isSafeInteger(count)||count<2||!Number.isSafeInteger(stride)||stride<=0)throw Error('invalid exact chart layout');
    let cursor=0;const keys=new Set();
    for(const s of shards){
      if(!s||s.start!==cursor||!Number.isSafeInteger(s.count)||s.count<1||!(s.rawBytes===s.count*stride*4)||typeof s.file!=='string'||!s.file.length||keys.has(s.file)||!/^([a-f0-9]{64})$/.test(s.sha)||!/^([a-f0-9]{64})$/.test(s.rawSHA)||!Number.isSafeInteger(s.bytes)||s.bytes<1)throw Error('invalid exact shard layout');
      keys.add(s.file);cursor+=s.count;
    }
    if(cursor!==count)throw Error('incomplete exact chart layout');
    return true;
  }
  function bracketShards(shards,i,t,count){
    if(!Number.isSafeInteger(i)||i<0||i>=count-1||!Number.isFinite(t)||t<0||t>1)throw Error('invalid native bracket');
    const ii=t===0?[i]:t===1?[i+1]:[i,i+1];
    const out=[];
    for(const k of ii){const s=shards.find(q=>q.start<=k&&k<q.start+q.count);if(!s)throw Error('missing native frame');if(!out.includes(s))out.push(s)}
    return out;
  }
  return {Cache,validateLayout,bracketShards}
});
