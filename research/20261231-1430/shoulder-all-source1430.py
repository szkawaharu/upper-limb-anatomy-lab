"""Identify the first unchanged source muscle intersecting each
source-bone-local ray from true newly exposed shoulder pixels. Exact
upper and raw neighbor material views, untouched original stock views
for others. Ray support is not an attachment or anatomical coverage
requirement. No hidden fill or new fixed points."""
from pathlib import Path
import numpy as np,json,hashlib,collections,time,sys
s=Path('research/20261231-0330/shoulder-source0330.py').read_text().split('roi=(320,155,450,235)')[0]
s=s.replace("D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';OUT=D/'results';IMG=Path('work0300/actual-coupled')","D=Path('../grid1400');R=Path('/tmp/stock-component1000');A=D/'trap';OUT=D/'actual-trap-result';IMG=OUT")
s=s.replace("json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1])","json.load(open('research/20261231-0330/atlas-receipt0330.json'))")
exec(compile(s,'all-source-rays','exec'))
P=D/'neighbor-raw1430'
for q in json.load(open(P/'receipt.json'))['rows']:
 k=q['id'];x=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;f=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);assert len(x)==q['exactVertices']and len(f)==q['exactFaces'] and q['sourceExact'];src[k]=(x,f)
scope=sys.argv[1] if len(sys.argv)>1 else 'lower'
p=D/('actual-trap-lower-result/lower-ray1430.json' if scope=='lower'else 'actual-trap-result/high-ray1430.json');r=json.load(open(p));rows=[];targetRows=[]
for a in sorted(set(x['angle']for x in r['witnesses'])):
 for k in ['scapula','clavicle','humerus']:
  w=[x for x in r['witnesses']if x['angle']==a and x['bone']==k and x['kind']=='newlyExposed' and x['actualPixelSupports']]
  if not w:continue
  direction=np.array(w[0]['sourceDirection']);points=np.array([x['sourceBonePointMm']for x in w]);best=np.full(len(w),np.inf);which=np.full(len(w),'',dtype='<U32');face=np.full(len(w),-1);bary=np.zeros((len(w),3));allhits={}
  for name,(v,f)in src.items():
   q=Rays(v,f,direction);cnt=[0,0]
   for i,x in enumerate(points):
    h=q.trace(x)
    if h:
     cnt[0]+=1;cnt[1]+=h[0][0]<=20
     if h[0][0]<best[i]:best[i]=h[0][0];which[i]=name;face[i]=h[0][1];bary[i]=h[0][2]
   if cnt[0]:allhits[name]={'within60':cnt[0],'within20':cnt[1]}
  row={'angle':a,'bone':k,'rawSupportedExposed':len(w),'anySourceWithin60':int(np.isfinite(best).sum()),'anySourceWithin20':int((best<=20).sum()),'nearestMuscle60':dict(collections.Counter(which[np.isfinite(best)].tolist())),'nearestMuscle20':dict(collections.Counter(which[best<=20].tolist())),'allSourceHits':allhits};rows.append(row);print(row,flush=True)
  for i,x in enumerate(w):
   if not np.isfinite(best[i]):continue
   name=which[i];v,f=src[name];pt=np.sum(v[f[face[i]]]*bary[i,:,None],axis=0);targetRows.append({'angle':a,'bone':k,'pixel':x['pixel'],'sourceMuscle':name,'sourceFirstMm':best[i],'sourceTriangle':int(face[i]),'sourceBary':bary[i].tolist(),'sourcePointMm':pt.tolist(),'sourceBonePointMm':x['sourceBonePointMm'],'sourceDirection':x['sourceDirection']})
(D/f'{scope}-all-source1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'witnesses':targetRows,'releaseReady':False},indent=2))
