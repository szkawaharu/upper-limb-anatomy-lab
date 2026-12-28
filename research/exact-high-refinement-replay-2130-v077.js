/* Research only: exact stopped-high refinement replay. The source-derived
   native fine stage remains first-use; immutable complete render state key,
   raw RGBA verified before caching, cancelled refinements never cached. */
const qa2130FineOriginal=__qaFine.run.bind(__qaFine);
let qa2130HighPendingCapture=null,qa2130HighOn=false,qa2130HighMap=new Map(),qa2130HighBytes=0,qa2130HighTrace=[];
const qa2130HighLimit=16*1024*1024;
function qa2130HighKey(){return JSON.stringify([qa1930Key(),qa83Mode,qa2030Info(),canvas.width,canvas.height])}
function qa2130HighClear(){for(const a of qa2130HighMap.values())gl.deleteTexture(a.tex);qa2130HighMap.clear();qa2130HighBytes=0;qa2130HighTrace=[]}
function qa2130HighValid(z,k){return z&&z===qa2100Pending&&qa2100Valid(z)&&qaStageReady()&&qa2130HighKey()===k}
async function qa2130HighRead(){
 const w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),png=canvas.toDataURL('image/png'),sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),x=>x.toString(16).padStart(2,'0')).join('');
 return {w,h,raw,err,png,sha};
}
function qa2130HighSave(key,p){
 const bytes=p.raw.byteLength;if(bytes>qa2130HighLimit)return false;const active=gl.getParameter(gl.ACTIVE_TEXTURE);gl.activeTexture(gl.TEXTURE0);const prior=gl.getParameter(gl.TEXTURE_BINDING_2D),tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,tex);
 for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);
 gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,p.w,p.h,0,gl.RGBA,gl.UNSIGNED_BYTE,p.raw);const err=gl.getError();gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);if(err){gl.deleteTexture(tex);return false}
 while(qa2130HighMap.size>=3||qa2130HighBytes+bytes>qa2130HighLimit){const [k,v]=qa2130HighMap.entries().next().value;gl.deleteTexture(v.tex);qa2130HighMap.delete(k);qa2130HighBytes-=v.bytes}
 if(qa2130HighMap.has(key)){const old=qa2130HighMap.get(key);gl.deleteTexture(old.tex);qa2130HighBytes-=old.bytes;qa2130HighMap.delete(key)}
 qa2130HighMap.set(key,{tex,w:p.w,h:p.h,bytes,highlight:highlightDrawn,sha:p.sha});qa2130HighBytes+=bytes;return true
}
__qaFine.run=async function(opts={}){
 if(!qa2130HighOn||!qa2100Pending||!qaStageReady())return qa2130FineOriginal(opts);
 const z=qa2100Pending;v56RefreshOther();const key=qa2130HighKey(),q=qa2130HighMap.get(key),begin=performance.now();
 if(q&&qa2130HighValid(z,key)){
  qa2130HighMap.delete(key);qa2130HighMap.set(key,q);qa1930Replay(q);gl.finish();const p=await qa2130HighRead();if(p.err||p.sha!==q.sha)throw Error('high cache pixel mismatch');
  const valid=qa2130HighValid(z,key),ms=performance.now()-begin;qa2130HighTrace.push({kind:'hit',id:z.id,angle:z.angle,plane:z.plane,ms,valid,sha:p.sha,w:p.w,h:p.h});return {eligible:true,id:z.id,aborted:!valid,presented:valid,w:p.w,h:p.h,sha:p.sha,png:p.png,err:p.err,times:[{labels:['exact-high-replay'],ms}],draws:0,beats:0,heart:[],maxStage:ms,total:ms,angle:z.angle,requested:z.requested,bytes:q.bytes}
 }
 qa2130HighPendingCapture=null;const r=await qa2130FineOriginal(opts);if(r.presented&&!r.aborted&&qa2130HighValid(z,key)){
  const p=qa2130HighPendingCapture;qa2130HighPendingCapture=null;if(!p||p.err){qa2130HighTrace.push({kind:'seed-unavailable',id:z.id,angle:z.angle,err:p?.err});return r}p.sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',p.raw)),x=>x.toString(16).padStart(2,'0')).join('');if(p.sha!==r.sha){qa2130HighTrace.push({kind:'seed-mismatch',id:z.id,angle:z.angle,sha:p.sha,expected:r.sha});return r}if(qa2130HighValid(z,key)){const stored=qa2130HighSave(key,p);qa2130HighTrace.push({kind:'miss',id:z.id,angle:z.angle,plane:z.plane,stored,ms:performance.now()-begin,sha:p.sha,w:p.w,h:p.h})}
 }
 return r
};
window.__qaHighCapture=function(p){if(qa2130HighOn&&qa2100Pending&&qa2100Pending.phase==='fine')qa2130HighPendingCapture=p};
window.__qaHighReplay={mode(on,clear=false){qa2130HighOn=!!on;if(clear)qa2130HighClear()},status(){return {bytes:qa2130HighBytes,count:qa2130HighMap.size,events:qa2130HighTrace.slice()} }};
