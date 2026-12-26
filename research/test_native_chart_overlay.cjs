const test=require('node:test'),assert=require('node:assert/strict'),crypto=require('node:crypto'),zlib=require('node:zlib');
const {decode}=require('./native-chart-overlay.js');
const sha=b=>crypto.createHash('sha256').update(b).digest('hex'),bytes=a=>new Uint8Array(a.buffer,a.byteOffset,a.byteLength);
function fixture(width=2){
 const poses=4,vertices=3,parent=new Float32Array(poses*vertices*3).fill(1),fixed=new Uint8Array([1,0,0]),candidate=new Float32Array(parent),a=new Uint32Array(parent.buffer),q=new Uint32Array(candidate.buffer);
 const d=width===2?31:0x80000000;
 // Change only free vertex, preserving exact endpoints. Negative bit
 // sign variation exercises modulo arithmetic in the int32 path.
 q[9+3]=(a[9+3]+d)>>>0;q[18+4]=(a[18+4]+(width===2?44:0x20000000))>>>0;
 const stride=3,raw=new Uint8Array(stride*(4+3*width)),view=new DataView(raw.buffer);
 let prev=new Uint32Array(stride);
 for(let k=0;k<poses;k++)for(let j=0;j<stride;j++){
  const i=k*vertices*3+3+j,z=(q[i]-a[i])>>>0;if(k){let n=stride*4+((k-1)*stride+j)*width;if(width===2)view.setInt16(n,(z-prev[j])|0,true);else view.setInt32(n,(z-prev[j])|0,true)}else view.setUint32(j*4,z,true);prev[j]=z;
 }
 const packed=Uint8Array.from(zlib.gzipSync(raw));
 const manifest={version:1,shape:[poses,vertices,3],active:[1],parentSHA:sha(bytes(parent)),candidateSHA:sha(bytes(candidate)),fixedSHA:sha(fixed),blocks:[{file:'block',start:0,count:poses,width,bytes:packed.length,sha:sha(packed),rawBytes:raw.length,rawSHA:sha(raw)}]};
 return {parent,fixed,candidate,manifest,packed};
}
for(const width of [2,4])test('exact modular decode '+width,async()=>{let {parent,fixed,candidate,manifest,packed}=fixture(width);const q=await decode(parent,fixed,manifest,async()=>packed);assert.deepEqual(bytes(q),bytes(candidate))});
test('validation rejects stale parent, changed active pins, corrupt block and target checksum',async()=>{let {parent,fixed,manifest,packed}=fixture();let bad=new Float32Array(parent);bad[0]=2;await assert.rejects(decode(bad,fixed,manifest,async()=>packed));await assert.rejects(decode(parent,fixed,{...manifest,active:[0]},async()=>packed));let corrupt=Uint8Array.from(packed);corrupt[0]^=1;await assert.rejects(decode(parent,fixed,manifest,async()=>corrupt));await assert.rejects(decode(parent,fixed,{...manifest,candidateSHA:'0'.repeat(64)},async()=>packed));await assert.rejects(decode(parent,fixed,{...manifest,blocks:[{...manifest.blocks[0],rawBytes:manifest.blocks[0].rawBytes-1}]},async()=>packed))});
