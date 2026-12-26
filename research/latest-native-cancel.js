/* Research scheduler excerpt; obsolete network task cancellation is request-only until acknowledgement. */
const latest1130Active=new Map(),latest1130Limit=20*1024*1024,latest1130Parallel=8;
function latest1130Bytes(){let n=0;for(const x of latest1130Active.values())n+=x.raw;return n}
function latest1130Wanted(t){return lazy1030Pin(t)}
function cancel1200Obsolete(t){
 const g=gate1530;lazy1030Pin(t);
 for(const [key,job] of latest1130Active){
  if(!lazy1030Cache.pins.has(key)&&!job.cancelling){job.cancelling=true;g.cancelRequests=(g.cancelRequests||0)+1;job.promise.cancel()}
 }
}
function latest1130Status(){const g=gate1530;g.running=latest1130Active.size>0;g.inFlightBytes=latest1130Bytes();g.inFlightPeak=Math.max(g.inFlightPeak||0,g.inFlightBytes);g.activePeak=Math.max(g.activePeak||0,latest1130Active.size)}
gate1530Pump=function(){
 const g=gate1530;if(g.wanted===null||g.error)return;
 const t=gate1530Target(),needs=latest1130Wanted(t);
 if(lazy1030Ready(t)){gate1530Commit();latest1130Status();return}
 const missing=needs.filter(([d,s])=>!lazy1030Cache.has(lazy1030Key(s))&&!latest1130Active.has(lazy1030Key(s)));
 for(const [d,s] of missing){
  const key=lazy1030Key(s);if(latest1130Active.size>=latest1130Parallel||latest1130Bytes()+s.rawBytes>latest1130Limit)continue;
  const promise=fast2030Decode(s,d.m.freeStride||d.X.length);latest1130Active.set(key,{raw:s.rawBytes,angle:t.e,promise,cancelling:false});lazy1030Cache.misses++;g.fetches++;latest1130Status();
  promise.then(v=>{
    const now=gate1530Target(),pending=latest1130Wanted(now);
    if(lazy1030Cache.pins.has(key))lazy1030Cache.insert(key,v,s.rawBytes);
    else {g.obsolete=(g.obsolete||0)+1;g.obsoleteDiscard=(g.obsoleteDiscard||0)+1}
    if(g.wanted!==null&&!g.error&&lazy1030Ready(now)){gate1530Commit()}
  }).catch(err=>{
    if(err.name==='AbortError'){g.cancelled=(g.cancelled||0)+1;return}
    const latest=latest1130Wanted(gate1530Target());
    if(g.wanted!==null&&latest.some(([d,s])=>lazy1030Key(s)===key)){
     g.error=String(err);$('elevV').textContent=String(settings.elev)+'°（読み込み失敗）';
    }else g.obsoleteErrors=(g.obsoleteErrors||0)+1;
  }).finally(()=>{
    latest1130Active.delete(key);latest1130Status();
    if(g.wanted!==null&&!g.error)gate1530Pump();
    // The previous complete pose is still on screen. Only a real commit requires a redraw.
  })
 }
 latest1130Status()
};
