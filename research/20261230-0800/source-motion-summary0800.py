"""Quantify original motion weight and displacement at exact actual-image
confirmed source-correspondent rib rays. Stock zero weights are a model
reference, not newly assigned anatomical pins."""
import json,numpy as np
from pathlib import Path
from collections import Counter
D=Path('../../work0800/results');R=Path('research');O=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));S=.00555
def rd(k):
 f=m['files'][k];return np.fromfile(P/f['file'],dtype=f['dtype']).reshape(f['shape'])
j=json.load(open(D/'source-witness0800.json'));w=np.load(D/'visual-layer-witness0800.npz');lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];X=rd('sourceFloat32').astype(float)/S;F=rd('faces').reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');GX=q['restF32'].astype(float)/S;G=q['faces'];Z=q['positionsF32'];p=np.load('../../work0730/results/combined-serr-self0730.npz');raw=np.r_[L,Z];raw[p['index']]=p['position'];L=raw[:len(L)].astype(float)/S;Z=raw[len(L):].astype(float)/S
rr=json.load(open('/tmp/stock-native0700/receipt.json'));rows=[];N=lambda a:np.linalg.norm(a,axis=1);quant=lambda a:np.quantile(a,[0,.1,.5,.9,1]).tolist()
for m in ['v59Lat','v58Serratus']:
 r=next(x for x in rr['source']if x['id']==m);wt=np.fromfile('/tmp/stock-native0700/reference/'+r['files']['weights']['name'],'<f4');sf=np.fromfile('/tmp/stock-native0700/reference/'+r['files']['faces']['name'],'<u4').reshape(-1,3);sx=np.fromfile('/tmp/stock-native0700/reference/'+r['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S
 for view in ['lateral','oblique']:
  z=[x for x in j['rows'] if x['muscle']==m and x['view']==view and x['bone'] in ['R7','R8','R6']]
  if not z:continue
  ff=F if m=='v59Lat'else G;xx=X if m=='v59Lat'else GX;yy=L if m=='v59Lat'else Z
  f=np.array([r['nearestNativeFace']for r in z]);b=np.array([r['nearestNativeBary']for r in z]);src=np.einsum('ni,nij->nj',b,xx[ff[f]]);pos=np.einsum('ni,nij->nj',b,yy[ff[f]]);i=np.array([r['index']for r in z]);st=w[view+'-stockPose'][i]/S;sr=w[view+'-stockRest'][i]/S;ws=[]
  for n0,p0 in zip(w[view+'-priorFace'][i],sr):
   t=sx[sf[n0]];v=np.linalg.lstsq((t[1:]-t[0]).T,p0-t[0],rcond=None)[0];ws.append(np.r_[1-v.sum(),v]@wt[sf[n0]])
  row={'view':view,'muscle':m,'count':len(z),'nativeSheetCounts':{str(k):v for k,v in Counter(lab[ff[f,0]]).items()}if m=='v59Lat'else {},'nativeMotionMm':quant(N(pos-src)),'stockMotionMm':quant(N(st-sr)),'stockWeight':quant(ws),'sourceCenter':np.median(src,axis=0).tolist(),'candidateCenter':np.median(pos,axis=0).tolist(),'stockCenter':np.median(st,axis=0).tolist()};rows.append(row);print(json.dumps(row,default=lambda x:int(x)),flush=True)
(D/'source-motion-summary0800.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2,default=lambda x:int(x)))
