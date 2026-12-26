/* Latest-request priority for verified native chart shards. Do not change
 * the displayed rig until every exact bracket required by the current request
 * is present. Bound transient decoded data separately from the decoded cache.
 * No angle approximation, no extrapolation, no mutation of chart geometry. */
const latest1130Active=new Map(),latest1130Limit=20*1024*1024,latest1130Parallel=8;
function latest1130Bytes(){let n=0;for(const x of latest1130Active.values())n+=x.raw;return n}
function latest1130Wanted(t){return lazy1030Pin(t)}
function latest1130Status(){const g=gate1530;g.running=latest1130Active.size>0;g.inFlightBytes=latest1130Bytes();g.inFlightPeak=Math.max(g.inFlightPeak||0,g.inFlightBytes);g.activePeak=Math.max(g.activePeak||0,latest1130Active.size)}
gate1530Pump=function(){
 const g=gate1530;if(g.wanted===null||g.error)return;
 const t=gate1530Target(),needs=latest1130Wanted(t);
 if(lazy1030Ready(t)){gate1530Commit();latest1130Status();return}
 const missing=needs.filter(([d,s])=>!lazy1030Cache.has(lazy1030Key(s))&&!latest1130Active.has(lazy1030Key(s)));
 for(const [d,s] of missing){
  const key=lazy1030Key(s);if(latest1130Active.size>=latest1130Parallel||latest1130Bytes()+s.rawBytes>latest1130Limit)continue;
  latest1130Active.set(key,{raw:s.rawBytes,angle:t.e});lazy1030Cache.misses++;g.fetches++;latest1130Status();
  fast2030Decode(s,d.m.freeStride||d.X.length).then(v=>{
    const now=gate1530Target(),pending=latest1130Wanted(now);
    if(lazy1030Cache.pins.has(key))lazy1030Cache.insert(key,v,s.rawBytes);
    else {g.obsolete=(g.obsolete||0)+1;g.obsoleteDiscard=(g.obsoleteDiscard||0)+1}
    if(g.wanted!==null&&!g.error&&lazy1030Ready(now)){gate1530Commit()}
  }).catch(err=>{
    const latest=latest1130Wanted(gate1530Target());
    if(g.wanted!==null&&latest.some(([d,s])=>lazy1030Key(s)===key)){
     g.error=String(err);$('elevV').textContent=String(settings.elev)+'°（読み込み失敗）';
    }else g.obsoleteErrors=(g.obsoleteErrors||0)+1;
  }).finally(()=>{
    latest1130Active.delete(key);latest1130Status();
    if(g.wanted!==null&&!g.error)gate1530Pump();
    request();
  })
 }
 latest1130Status()
};
