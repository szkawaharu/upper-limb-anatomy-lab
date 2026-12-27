import json,pathlib,statistics as st,numpy as np,sys
W=pathlib.Path('recovery1227-2230/work')
for sub in sys.argv[1:]:
 p=W/sub/'receipt.json';j=json.loads(p.read_text());rows=[]
 for mode in sorted(set(q['mode'] for q in j['static'])):
  a=[q for q in j['static'] if q['mode']==mode];b=[q for q in j['motion']if q['m']==mode and not q.get('blocked',False)]
  rows.append(dict(mode=mode,staticCount=len(a),staticExact=sum(q['exact']for q in a),updateMedian=st.median(q['updateMs']for q in a),dynamicMedian=st.median(q['stats']['dynamicMs']for q in a),renderFinishMedian=st.median(q['renderFinishMs']for q in a),staticTotalMedian=st.median(q['totalMs']for q in a),allocations=sum(q['stats']['allocations']for q in a),deletions=sum(q['stats']['deletions']for q in a),indexSkips=sum(q['stats']['indexSkips']for q in a),motion=[dict(i=q['i'],elapsedMs=q['elapsedMs'],settleMs=q['settleMs'],frames=q['stats']['frames'],final=q['final'])for q in b]))
 detail=[{k:q[k]for k in ['pass','i','mode','pixel','lat','exact','glError','updateMs','renderFinishMs','totalMs','canvas','pose']} for q in j['static']]
 out=dict(scope=j['scope'],rows=rows,static=detail,allPassed=j.get('allPassed',False),staticExact=j.get('staticExact',False),motionExact=j.get('motionExact',False),errors=j['errors'],bad=j['bad'],releaseReady=False)
 if sub in ('rib-lod-benchmark','combined-lod-benchmark'):
  diffs=[]
  for q in j['static']:
   i=q['i'];passid=q['pass'];m=q['mode'];a=np.fromfile(W/sub/f'static-0-{i}.rgba',np.uint8).reshape(-1,4).astype(np.int16);b=np.fromfile(W/sub/f'static-{passid}-{i}.rgba',np.uint8).reshape(-1,4).astype(np.int16);d=np.max(np.abs(a[:,:3]-b[:,:3]),1);bg=np.array([14,23,37]);fa=np.max(abs(a[:,:3]-bg),1)>12;fb=np.max(abs(b[:,:3]-bg),1)>12
   diffs.append(dict(passid=passid,pose=i,mode=m,totalPixels=len(d),pixelsChanged=int((d>0).sum()),pixelsOver8=int((d>8).sum()),pixelsOver16=int((d>16).sum()),pixelsOver32=int((d>32).sum()),maxDiff=int(d.max()),foregroundFlip=int((fa!=fb).sum()),meanDiff=float(d.mean())))
  out['visualDiffs']=diffs
 (W/(sub+'-summary.json')).write_text(json.dumps(out,indent=2))
 print(sub,[(x['mode'],x['updateMedian'],x['dynamicMedian'],x['renderFinishMedian'],x['staticTotalMedian'],[(q['elapsedMs'],q['final']['glError'])for q in x['motion']])for x in rows],out['allPassed'])
