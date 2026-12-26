/**
 * Metadata-only integrity audit for v0.77 P90 extension checkpoints.
 * Does not re-run geometric guards, compare raw meshes, validate anatomy,
 * or certify a rendered view/device/release. Accepts only explicit input
 * checkpoint summaries; exact source hash links and coverage counts checked.
 */
export function auditP90Extension(previous, current) {
  const fail=(s)=>{throw new Error(s)};
  const need=(b,s)=>{if(!b)fail(s)};
  const hash=s=>typeof s==='string'&&/^[a-f0-9]{64}$/.test(s);
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const trap='a3121a4d636e7e1ae2ba484a77064b8ca378c48bde95fa369ad8e22b56fc8f12';
  need(previous.publicMain===current.publicMain,'public baseline changed');
  need(current.accepted.trap===90,'unexpected trap range');
  const records=current.coverage||[], pairRows=(current.pairProofs||[]).flatMap(x=>x.result.rows||[]);
  need(records.length===4,'unexpected number of coverage receipts');
  const edges=[
    {muscle:'mid', from:previous.midQualified, to:current.accepted.mid, file:'0300-p90-mid-65.625-prefix.npz', prev:'0200-p90-mid-14290-margin.npz'},
    {muscle:'post', from:previous.postQualified, to:current.accepted.post, file:'0300-p90-post-59.65625-margin.npz', prev:'0200-p90-post-fold21944b.npz'},
    {muscle:'ant', from:0, to:2.8125, file:'0300-p90-ant-2.8125-prefix.npz'},
    {muscle:'ant', from:2.8125, to:current.accepted.ant, file:'0300-p90-ant-contact3C.npz', priorAnt:true}
  ];
  const manifest={}, links=[], seen=new Set(), unindexedProofs=new Set(); const proofIndex=new Map((current.proofs||[]).map(p=>[p.name,p]));
  for(const e of edges){
    need(Number.isInteger(e.from*32)&&Number.isInteger(e.to*32)&&e.to>e.from,'invalid angle grid');
    const n=(e.to-e.from)*32, hits=records.filter(c=>c.name.startsWith('0300-'+e.muscle+'-')&&eq(c.result.angles,[e.from,e.to]));
    need(hits.length===1,'missing or duplicate coverage receipt '+e.muscle);
    const c=hits[0], d=c.result;
    need(!seen.has(c.name)&&hash(c.sha256)&&hash(d.chartSHA),'invalid or reused receipt');
    seen.add(c.name);
    need(d.allPassed===true&&d.intervals===n,'coverage status or size mismatch');
    for(const k of ['shape','self','bone']){
      need(d.counts?.[k]===n,'coverage count mismatch '+k);
      const pp=d.proofs.filter(p=>p.kind===k);
      need(pp.length>0&&pp.every(p=>hash(p.chartSHA)&&hash(p.proofSHA)&&Number.isInteger(p.covered)&&p.covered>=0&&p.covered<=n),'malformed '+k+' proof');
      need(pp.reduce((s,p)=>s+p.covered,0)>=n,'insufficient referenced '+k+' coverage');
      for(const ref of pp){const detail=proofIndex.get(ref.proofName);if(detail){need(detail.sha256===ref.proofSHA&&detail.sourceSHA===ref.chartSHA,'indexed proof hash mismatch');}else unindexedProofs.add(ref.proofName);}
    }
    const p=pairRows.filter(p=>eq(p.pair,[e.muscle,'trap'])&&eq(p.angles,[e.from,e.to])&&p.midSHA===d.chartSHA&&p.otherSHA===trap&&p.intervals===n&&p.allSeparated===true&&p.sourceCandidates===0&&p.sourceUnresolved===0&&Array.isArray(p.unresolved)&&p.unresolved.length===0);
    need(p.length===1,'missing exact-chart trap separation '+e.muscle);
    if(e.prev){
      const old=previous.charts?.[e.prev];
      need(old&&hash(old.sha256)&&old.angles?.[0]===0&&old.angles?.[1]===e.from,'prior chart missing or wrong range');
      need(d.priorPrefixExact===true,'prefix equality not recorded');
      const prevPairs=(previous.pairProofs||[]).flatMap(x=>x.result.rows||[]);
      need(prevPairs.some(x=>eq(x.pair,[e.muscle,'trap'])&&x.midSHA===old.sha256&&x.otherSHA===trap&&x.angles?.[1]===e.from&&x.allSeparated===true),'prior endpoint trap link absent');
    }else if(e.priorAnt){
      const old=links.find(l=>l.muscle==='ant'&&l.to===e.from);
      need(old&&d.priorCoverageSHA===old.receiptSHA&&d.priorPrefixExact===true&&d.totalIntervals===e.to*32,'anterior prefix link invalid');
    }
    manifest[e.file]={sha256:d.chartSHA,angles:[0,e.to],coverageReceipt:c.name,receiptSHA:c.sha256,alreadyInChartIndex:Object.values(current.charts||{}).some(v=>v.sha256===d.chartSHA)};
    links.push({muscle:e.muscle,from:e.from,to:e.to,intervals:n,chartSHA:d.chartSHA,receiptSHA:c.sha256});
  }
  need(links.length===4&&seen.size===4,'coverage not fully indexed');
  return {scope:'Metadata and exact hash-link audit only; no new geometry calculations, device tests or release certification.',publicMain:current.publicMain,trapSHA:trap,links,checkpointManifest:manifest,unindexedProofs:[...unindexedProofs].sort(),missingChartIndex:Object.entries(manifest).filter(([,v])=>!v.alreadyInChartIndex).map(([k])=>k),allPassed:true};
}
