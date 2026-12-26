/* Research helper: exact free Float32 bit reconstruction from uncompressed
   byte-shuffled unsigned modular ZigZag data. Integrity checks on packed/raw
   hashes belong to the transport caller; this only validates shape. */
function decodeShuffledFreeBits(shuffled, count, stride, encoding) {
  if (!(shuffled instanceof Uint8Array) || !Number.isSafeInteger(count) || count<1 ||
      !Number.isSafeInteger(stride) || stride<3 || stride%3 ||
      !Number.isSafeInteger(count*stride*4) || shuffled.byteLength!==count*stride*4 ||
      !['xor-shuffle-gzip','delta-spatial-shuffle-gzip'].includes(encoding)) throw Error('invalid free-frame layout');
  const n=count*stride, bits=new Uint32Array(n);
  for(let i=0;i<n;i++) bits[i]=(shuffled[i]|(shuffled[i+n]<<8)|(shuffled[i+2*n]<<16)|(shuffled[i+3*n]<<24))>>>0;
  if(encoding==='xor-shuffle-gzip') {
    for(let i=stride;i<n;i++) bits[i]^=bits[i-stride];
  } else {
    const unzz=x=>(x>>>1)^(-(x&1));
    for(let i=3;i<stride;i++) bits[i]=(bits[i-3]+unzz(bits[i]))>>>0;
    for(let i=stride;i<n;i++) bits[i]=(bits[i-stride]+unzz(bits[i]))>>>0;
  }
  return bits;
}
if(typeof module!=='undefined') module.exports={decodeShuffledFreeBits};
