const assert=require('node:assert/strict'),{test}=require('node:test'),zlib=require('node:zlib'),{decodeShuffledFreeBits}=require('./native-delta-frame.js');
function shuffled(raw,count,stride,mode){
 const d=Uint32Array.from(raw),zz=a=>((a<<1)^(a>>31))>>>0;
 for(let i=stride;i<raw.length;i++) d[i]=mode==='xor-shuffle-gzip'?(raw[i]^raw[i-stride])>>>0:zz((raw[i]-raw[i-stride])>>>0);
 if(mode==='delta-spatial-shuffle-gzip')for(let i=3;i<stride;i++)d[i]=zz((raw[i]-raw[i-3])>>>0);
 const q=new Uint8Array(d.length*4);for(let i=0;i<d.length;i++)for(let b=0;b<4;b++)q[i+b*d.length]=(d[i]>>>(8*b))&255;
 return q;
}
test('all UInt32 bit patterns including signed zero and wrap',()=>{
 const q=Uint32Array.from([0,0x80000000,0xFFFFFFFF,0x7fffffff,0x7fc00001,8,0x80000000,0,0x7fffffff,0xffffffff,0,0x80000000]);
 for(const mode of ['xor-shuffle-gzip','delta-spatial-shuffle-gzip']) assert.deepEqual(decodeShuffledFreeBits(shuffled(q,2,6,mode),2,6,mode),q);
});
test('one vertex/one frame exact',()=>{const q=Uint32Array.from([0xffffffff,0,0x80000000]);assert.deepEqual(decodeShuffledFreeBits(shuffled(q,1,3,'delta-spatial-shuffle-gzip'),1,3,'delta-spatial-shuffle-gzip'),q)});
test('malformed layouts rejected',()=>{for(const a of [[new Uint8Array(11),1,3,'xor-shuffle-gzip'],[new Uint8Array(16),1,4,'xor-shuffle-gzip'],[new Uint8Array(12),1,3,'unknown'],[new Uint8Array(12),0,3,'delta-spatial-shuffle-gzip']])assert.throws(()=>decodeShuffledFreeBits(...a))});
