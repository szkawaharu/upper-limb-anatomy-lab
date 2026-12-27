/* Research-only recovery. Usage:
   node recover.cjs delta.json exact-stock.f32 candidate-output.f32 [variant=0] [exact-weights.f32]
   Refuses to reconstruct unless baseline and output SHA-256 match.
   Neither candidate is accepted for public release. */
const fs=require('fs'),crypto=require('crypto'),zlib=require('zlib'),assert=require('assert');
const [manifest,baseline,out,ix='0',weightsPath]=process.argv.slice(2);
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
const j=JSON.parse(fs.readFileSync(manifest,'utf8')),q=j.rows[Number(ix)],base=fs.readFileSync(baseline);
assert.equal(H(base),j.baselinePositionSHA);assert.equal(base.length%12,0);
const zipped=Buffer.from(q.data,'base64');assert.equal(zipped.length,q.compressedBytes);assert.equal(H(zipped),q.compressedSHA);
const raw=zlib.inflateSync(zipped);assert.equal(raw.length,q.rawBytes);assert.equal(H(raw),q.rawSHA);assert.equal(raw.length,q.changedVertices*16);
const result=Buffer.from(base),seen=new Set(),w=weightsPath?fs.readFileSync(weightsPath):null;
if(w){assert.equal(H(w),j.sourceArrays.weights);assert.equal(w.length,base.length/3)}
for(let k=0;k<raw.length;k+=16){const i=raw.readUInt32LE(k);assert(i*12+12<=result.length&&!seen.has(i));seen.add(i);if(w){const x=w.readFloatLE(i*4);assert(x!==0&&x!==1)}for(let p=4;p<16;p+=4)assert(Number.isFinite(raw.readFloatLE(k+p)));raw.copy(result,i*12,k+4,k+16)}
assert.equal(H(result),q.candidateSHA);fs.writeFileSync(out,result,{flag:'wx'});console.log(JSON.stringify({output:out,sha:H(result),changedVertices:seen.size,releaseReady:false}));
