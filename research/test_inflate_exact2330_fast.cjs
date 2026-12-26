const fs=require('fs'),path=require('path'),zlib=require('zlib'),crypto=require('crypto'),assert=require('assert'),inflate=require('./inflate_exact2330_fast.js');
const H=b=>crypto.createHash('sha256').update(b).digest('hex');let state=1266381;const next=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state};
let total=0,bytes=0;
for(let i=1;i<=256;i++){let b;if(i%4===0)b=Buffer.alloc(10000+i,i);else if(i%4===1){b=Buffer.alloc(i*73);for(let j=0;j<b.length;j++)b[j]=next()>>>24}else b=Buffer.from(Array.from({length:i*89},(_,j)=>(j*j+17*j)%251));for(const level of [0,1,4,9]){const z=zlib.gzipSync(b,{level});assert.deepEqual(Buffer.from(inflate(z,b.length)),b);total++;bytes+=b.length}}
const b=Buffer.from('bounded fixed and dynamic deflate verification '.repeat(100));const orig=zlib.gzipSync(b);const cases=[];
function invalid(name,z,len,rx){assert.throws(()=>inflate(z,len),rx);cases.push(name)}
invalid('truncated header',orig.subarray(0,12),b.length,/header/);invalid('overflow trailer',orig,b.length-1,/overflow/);invalid('short declared length',orig,b.length+1,/layout/);
let q=Buffer.from(orig);q[q.length-8]^=1;invalid('CRC mismatch',q,b.length,/CRC/);
q=Buffer.from(orig);q[10]=(q[10]&~6)|6;invalid('reserved block',q,b.length,/reserved deflate/);
q=Buffer.concat([orig.subarray(0,orig.length-8),Buffer.from([0]),orig.subarray(orig.length-8)]);invalid('extra trailing byte',q,b.length,/trailing/);
q=Buffer.from(orig);q[3]=8;invalid('unsupported optional header',q,b.length,/header/);
const rec={scope:'Deterministic synthetic generated gzip across zlib levels 0,1,4,9, and malformed layouts. Separate from real chart & WebKit proof.',sourceSHA:H(fs.readFileSync(path.join(__dirname,'inflate_exact2330_fast.js'))),cases:total,bytes,negative:cases,allPassed:true};fs.writeFileSync(path.join(__dirname,'2330-inflate-fast-unit-proof.json'),JSON.stringify(rec,null,2));console.log(rec)
