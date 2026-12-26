/* Research-only exact uint32 predictor inverse; not integrated into app.\n   Input is bounded, decompressed byte-plane payload with checked dimensions. */
function decode(raw,count,stride){
 const n=count*stride;if(raw.length!==n*4||count<2||stride%3)throw Error('layout');
 const u=new Uint32Array(n);for(let i=0;i<n;i++){const x=(raw[i]|(raw[n+i]<<8)|(raw[2*n+i]<<16)|(raw[3*n+i]<<24))>>>0;u[i]=((x>>>1)^-(x&1))>>>0}
 for(let k=1;k<count;k++)for(let j=0;j<stride;j++){let i=k*stride+j;u[i]=(k===1?u[i]+u[i-stride]:u[i]+2*u[i-stride]-u[i-2*stride])>>>0}
 for(let k=0;k<count;k++)for(let j=3;j<stride;j++){let i=k*stride+j;u[i]=(u[i]+u[i-3])>>>0}
 const result=new Uint8Array(n*4),v=new DataView(result.buffer);for(let i=0;i<n;i++)v.setUint32(i*4,u[i],true);return result
}

module.exports={decode};
