/* Shared worker-compatible exact decoder. Coordinate bits and order unchanged. */
const sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
export async function decodeAtomicShard(bytes,row,N){
 const at=performance.now(),b=bytes instanceof Uint8Array?bytes:new Uint8Array(bytes);
 if(b.byteLength!==row.compressedBytes||await sha(b)!==row.compressedSHA)throw Error('compressed bytes failed SHA');
 const raw=await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer(),m=row.count*N;
 if(raw.byteLength!==4*m||raw.byteLength!==row.rawBytes)throw Error('decoded byte length mismatch');
 const u=new Uint8Array(raw),words=new Uint32Array(m);
 for(let j=0;j<m;j++)words[j]=(u[j]|(u[j+m]<<8)|(u[j+2*m]<<16)|(u[j+3*m]<<24))>>>0;
 for(let i=N;i<m;i++)words[i]^=words[i-N];
 if(await sha(words)!==row.rawSHA)throw Error('decoded SHA mismatch');
 return {buffer:words.buffer,ms:performance.now()-at,rawSHA:row.rawSHA};
}
