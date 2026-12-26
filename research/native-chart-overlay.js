/* Lossless sparse native chart overlay, companion to native_chart_overlay.py.
 * Independent bytes/shape/pin verification. Geometry validity is separate.
 * Decoder accepts an injected block fetcher for local tests or web use. */
(function(root){
  'use strict';
  const endian = new Uint8Array(new Uint32Array([1]).buffer)[0]===1;
  const digest=async b=>Array.from(new Uint8Array(await root.crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
  const fail=(what)=>{throw new Error('native chart overlay: '+what)};
  async function unpack(packed,expected){
    if(!Number.isSafeInteger(expected)||expected<0)fail('unpacked length');
    const reader=new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
    const out=new Uint8Array(expected);let offset=0;
    try{while(true){const {value,done}=await reader.read();if(done)break;if(offset+value.length>expected){await reader.cancel();fail('unpacked overflow')}out.set(value,offset);offset+=value.length}}
    finally{reader.releaseLock()}
    if(offset!==expected)fail('unpacked length');
    return out;
  }
  async function decode(parent,fixed,manifest,fetchBlock){
    const m=manifest;
    if(!endian||!(parent instanceof Float32Array)||!(fixed instanceof Uint8Array)||!Array.isArray(m.shape)||m.shape.length!==3||m.shape[2]!==3||m.version!==1)fail('shape or endianness');
    const [poses,vertices]=m.shape;
    if(!Number.isSafeInteger(poses)||!Number.isSafeInteger(vertices)||poses<1||vertices<1||!Number.isSafeInteger(poses*vertices*3)||parent.length!==poses*vertices*3||fixed.length!==vertices||fixed.some(x=>x>1))fail('shape');
    if(parent.some(x=>!Number.isFinite(x))||await digest(parent)!==m.parentSHA||await digest(fixed)!==m.fixedSHA)fail('parent/fixed integrity');
    if(!Array.isArray(m.active)||!Array.isArray(m.blocks)||typeof fetchBlock!=='function')fail('layout');
    let previous=-1;
    for(const x of m.active){if(!Number.isSafeInteger(x)||x<=previous||x>=vertices||fixed[x])fail('active vertex');previous=x}
    const source=new Uint32Array(parent.buffer,parent.byteOffset,parent.length);
    const result=new Float32Array(parent);const target=new Uint32Array(result.buffer);
    const stride=m.active.length*3;let cursor=0;
    for(const b of m.blocks){
      if(b.start!==cursor||!Number.isSafeInteger(b.count)||b.count<1||b.count>256||cursor+b.count>poses||![2,4].includes(b.width))fail('block layout');
      const rawBytes=stride*(4+(b.count-1)*b.width);
      if(b.rawBytes!==rawBytes||!Number.isSafeInteger(b.bytes)||b.bytes<0)fail('block size');
      const packed=await fetchBlock(b.file,b);
      if(!(packed instanceof Uint8Array)||packed.length!==b.bytes||await digest(packed)!==b.sha)fail('packed integrity');
      const raw=await unpack(packed,rawBytes);
      if(await digest(raw)!==b.rawSHA)fail('raw integrity');
      const v=new DataView(raw.buffer,raw.byteOffset,raw.byteLength);const d=new Uint32Array(stride);
      for(let j=0;j<stride;j++)d[j]=v.getUint32(j*4,true);
      for(let k=0;k<b.count;k++){
        if(k)for(let j=0;j<stride;j++){let at=stride*4+((k-1)*stride+j)*b.width;d[j]=(d[j]+(b.width===2?v.getInt16(at,true):v.getInt32(at,true)))>>>0}
        for(let i=0;i<m.active.length;i++)for(let j=0;j<3;j++){
          const z=((cursor+k)*vertices+m.active[i])*3+j;target[z]=(source[z]+d[i*3+j])>>>0;
        }
      }
      cursor+=b.count;
    }
    if(cursor!==poses||result.some(x=>!Number.isFinite(x)))fail('candidate layout');
    for(let i=0;i<vertices*3;i++)if(target[i]!==source[i]||target[(poses-1)*vertices*3+i]!==source[(poses-1)*vertices*3+i])fail('endpoint moved');
    if(await digest(result)!==m.candidateSHA)fail('candidate integrity');
    return result;
  }
  const api={decode};
  if(typeof module!=='undefined'&&module.exports)module.exports=api;
  else root.NativeChartOverlay=api;
})(typeof globalThis!=='undefined'?globalThis:this);
