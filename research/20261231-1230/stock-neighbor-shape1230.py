"""Actual stock-pose source-index shape comparison for all 17 muscles and
the stock faces involved in exact LAT contact witnesses. Weight 0/1 is only
a stock binding proxy; diagnose rigid endpoint drift without calling those
clinical attachments or changing them. Edge/area ratios are surface-only,
not local material volume or physical-device acceptance."""
from pathlib import Path
import re,json,numpy as np,gzip,hashlib
from scipy.spatial.transform import Rotation
R=Path('/tmp/stock-component1000');O=Path('../grid1230');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];source=Path('index.html').read_text();spec={k:(a,b)for k,a,b in re.findall(r"\{id:'(v(?:58|59|60)\w+)',file:'[^']+',bytes:\d+,a:'([^']+)',b:'([^']+)'",source)}
def rd(path,rec,dtype,shape):
 b=(path/rec['name']).read_bytes();assert H(b)==rec['sha'];return np.frombuffer(b,dtype).reshape(shape)
def mask(x):return (x<.5)|(x>2)
def stats(E,A,sel):
 if not np.any(sel):return {'faces':0}
 e=E[sel];a=A[sel];return {'faces':int(sel.sum()),'edgeViolationFaces':int(np.any(mask(e),1).sum()),'areaViolationFaces':int(mask(a).sum()),'edgeMin':float(e.min()),'edgeMax':float(e.max()),'areaMin':float(a.min()),'areaMax':float(a.max())}
def rigid(x,name,b):
 if name=='trunk':return x.copy()
 r=b[name];return Rotation.from_quat(r['q']).apply(x-np.asarray(r['rest']))+np.asarray(r['p'])
rows=[]
for pose in [a for a in sr['poses']if a['angle'] in [30,60,90,135]]:
 angle=pose['angle'];b=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==angle)
 for rec in sr['source']:
  k=rec['id'];assert k in spec
  x=rd(R/'reference',rec['files']['rest'],'<f4',(-1,3)).astype(float);f=rd(R/'reference',rec['files']['faces'],'<u4',(-1,3));w=rd(R/'reference',rec['files']['weights'],'<f4',(-1,));y=rd(R,pose['files'][k],'<f4',(-1,3)).astype(float)
  A=x[f];B=y[f];N=lambda v:np.linalg.norm(v,axis=-1);e0=N(A-A[:,[1,2,0]]);e1=N(B-B[:,[1,2,0]]);a0=N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));a1=N(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));ok=(np.min(e0,1)>0)&(a0>0)
  e=np.divide(e1,e0,out=np.ones_like(e0),where=e0>0);a=np.divide(a1,a0,out=np.ones_like(a0),where=a0>0);end=[]
  for i,o in enumerate(spec[k]):
   sel=w==i;d=N(y[sel]-rigid(x[sel],o,b))/S;end.append({'ownerProxy':o,'weight':i,'points':int(sel.sum()),'maxDriftMm':float(d.max(initial=0)),'over0.1Mm':int((d>.1).sum()),'over1Mm':int((d>1).sum())})
  out={'angle':angle,'muscle':k,'sourceDegenerateFaces':int((~ok).sum()),'shape':stats(e,a,ok),'endpointProxy':end}
  if angle==90 and k in ['v58Serratus','v58RhomboidMajor','v59TrapLower','v60DeltPost']:
   for m in ['fixed','slide']:
    label=f'commoncoarsecover-{m}-h12-p000-w5';q=json.load(gzip.open(O/f'{label}-{k}-ledger.json.gz'))
    ii=np.unique([a['stockFace']for a in q['witnesses']]);sel=np.zeros(len(f),bool);sel[ii]=True
    wf=((w==0)|(w==1))[f[ii]].sum(1);out[m+'ContactStockFaces']={**stats(e,a,ok&sel),'stockProxyFixedVerticesByFace':np.bincount(wf,minlength=4).tolist()}
  rows.append(out)
q={'scope':__doc__,'rows':rows,'releaseReady':False};(O/'stock-neighbor-shape1230.json').write_text(json.dumps(q,indent=2))
for a in rows:
 if a['angle']==90 and ('fixedContactStockFaces'in a or a['muscle']=='v59TrapUpper'):print(a,flush=True)
