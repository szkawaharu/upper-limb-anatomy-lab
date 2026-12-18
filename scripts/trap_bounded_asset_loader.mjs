// Research helper for bounded, same-origin material asset loading.
// The package provider independently verifies compressed/decoded SHA pins.
export function createBoundedAssetLoader({baseUrl,origin,timeoutMs=12000,fetchImpl=globalThis.fetch}){
  const b=new URL(baseUrl);
  if(!['http:','https:'].includes(b.protocol)||b.origin!==origin||b.username||b.password||b.search||b.hash||!b.pathname.endsWith('/')||!Number.isInteger(timeoutMs)||timeoutMs<10||timeoutMs>60000||typeof fetchImpl!=='function')throw Error('invalid loader configuration');
  return async function load(name,maxBytes){
    if(typeof name!=='string'||!(/^[a-z0-9.-]+$/).test(name)||name.includes('..')||!Number.isSafeInteger(maxBytes)||maxBytes<=0||maxBytes>32*1024*1024)throw Error('invalid asset request');
    const url=new URL(name,b);
    if(url.origin!==origin||!url.pathname.startsWith(b.pathname))throw Error('outside allowed asset root');
    const abort=new AbortController();let timer,reader=null;
    const timeout=new Promise((_,reject)=>{timer=setTimeout(()=>{abort.abort();reject(Error('material asset request timed out'))},timeoutMs)});
    const task=(async()=>{
      const r=await fetchImpl(url,{signal:abort.signal,redirect:'error',credentials:'same-origin',cache:'no-store'});
      if(abort.signal.aborted)throw Error('material asset request timed out');
      if(!r.ok||!r.body||r.redirected||new URL(r.url||url).origin!==origin)throw Error('material asset response invalid');
      const len=r.headers.get('content-length');
      if(len!==null&&(!/^\d+$/.test(len)||Number(len)>maxBytes)){abort.abort();throw Error('material asset exceeds bound')}
      const out=new Uint8Array(maxBytes);let at=0;reader=r.body.getReader();
      try{
       for(;;){const a=await reader.read();if(abort.signal.aborted)throw Error('material asset request timed out');if(a.done)break;if(at+a.value.byteLength>maxBytes){abort.abort();void reader.cancel().catch(()=>{});throw Error('material asset exceeds bound')}out.set(a.value,at);at+=a.value.byteLength}
      }finally{try{reader.releaseLock()}catch{}}
      return out.slice(0,at);
    })();
    try{return await Promise.race([task,timeout])}
    finally{clearTimeout(timer);if(abort.signal.aborted&&reader)void reader.cancel().catch(()=>{})}
  };
}
