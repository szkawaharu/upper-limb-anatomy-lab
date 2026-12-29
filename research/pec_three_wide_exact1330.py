"""Exact endpoint three-pec audit against ordinary 17-muscle body, original
bone atlas samples, and verified actual rendering. Not a release candidate."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-protect-wide-exact1330');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
G=folder('gap1200');A=folder('raw1200');C=folder('three1200');V0=folder('visual1200')
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90')
rr=json.load(open(C/'receipt.json'))['rows'][0];rv=json.load(open(V0/'receipt.json'));assert rv['complete'];assert len(rv['upload'])==12 and all(x['facesExact']and x['pinsExact']for x in rv['upload'])
assert rv['frames'][0]['shots']['normal']['pngSHA']==rv['frames'][-1]['shots']['normal']['pngSHA']
for f in rv['frames']:
 for mode,x in f['shots'].items():assert H((V0/(f['tag']+'-'+mode+'.png')).read_bytes())==x['pngSHA']
names=['v60PecStern','v60PecAbd','v60PecClav'];candidates={}
for z in rr['sets']:
 p=C/z['file'];assert H(p.read_bytes())==z['sha256'];candidates[z['id'],z['raw']]=p
body={}
for m in rv['body']['rows']:
 out={}
 for field in ['positions','rest','faces','weights']:
  q=m[field];p=V0/q['path'];assert H(p.read_bytes())==q['sha'];dt='<u4'if field=='faces'else'<f4';out[field]=np.fromfile(p,dt)
 body[m['id']]={'V':out['rest'].reshape(-1,3).astype(float)/s,'Y':out['positions'].reshape(-1,3).astype(float)/s,'F':out['faces'].reshape(-1,3).astype(int),'pin':(out['weights']==0)|(out['weights']==1)}
assert len(body)==17
for id in names:
 z=body[id];X=np.fromfile(candidates[id,False],'<f4').reshape(-1,3);assert X.shape==z['Y'].shape and np.array_equal(X[z['pin']],(z['Y'][z['pin']]*s).astype('<f4'))
 z['C']=X.astype(float)/s
raw={}
for id in names:
 q=np.load(A/id/'source-raw-and-lift.npz');p=np.load(candidates[id,True]);assert np.array_equal(q['faces'],p['faces'])
 raw[id]={'V':q['positionsMm'],'Y':q['diagnosticLiftMm'],'C':p['positionsMm'],'F':q['faces'].astype(int),'pin':q['rawFixed0']|q['rawFixed1']}
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
def pair(X,z,Y,y,self_=False):
 if not ((X.min(0)<=Y.max(0)+1e-7)&(Y.min(0)<=X.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(X[z['F']],Y[y['F']],z['F']if self_ else None,y['F']if self_ else None,self_)

# Verified raw and ordinary common arrays; do not equate numerical candidate with accepted anatomy.
from fractions import Fraction as Q
from collections import Counter
import math
t=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(t[t.index('def add('):t.index('def fixtures(')],'exact triangle contact','exec'))
W=folder('wide1330');wr=json.load(open(W/'receipt.json'));rows=[]
spec=sorted({tuple(sorted((a,b)))for a in names for b in body})
for radius in [15.,20.]:
 row=next(x for x in wr['rows']if x['radiusMm']==radius);files={z['name']:z['sha256']for z in row['files']}
 for typ,B in [('common',body),('raw',raw)]:
  for id in names:
   name=f'blend{radius:g}-{typ}-{id}.npz';p=W/name;assert H(p.read_bytes())==files[name];z=np.load(p);assert np.array_equal(z['faces'],B[id]['F'])
   X=z['positionsMm']
   if typ=='common':X=(X*s).astype('<f4').astype(float)/s
   assert np.array_equal(X[B[id]['pin']],B[id]['C'][B[id]['pin']]);B[id]['D']=X
 pairs=[]
 for a,b in spec:
  x,y=body[a],body[b];baseline=pair(x.get('C',x['Y']),x,y.get('C',y['Y']),y,a==b);new=pair(x.get('D',x['Y']),x,y.get('D',y['Y']),y,a==b);source=pair(x['V'],x,y['V'],y,a==b)
  r={'pair':[a,b],'newRelative':len(new[0]-baseline[0]),'newUnresolvedRelative':len(new[1]-baseline[1]),'removed':len(baseline[0]-new[0]),'newVsSource':len(new[0]-source[0])};pairs.append(r)
  if r['newRelative'] or r['newUnresolvedRelative']:print('WIDE_BODY_PAIR',json.dumps({'radius':radius,**r}),flush=True)
 rawRows=[]
 for i,a in enumerate(names):
  for b in names[i:]:
   x,y=raw[a],raw[b];hb,ub,_=pair(x['C'],x,y['C'],y,a==b);ha,ua,_=pair(x['D'],x,y['D'],y,a==b);h0,u0,_=pair(x['V'],x,y['V'],y,a==b);changed=(ha-hb)|(ua-ub)|(hb-ha)|(ub-ua)
   out=[]
   for j,k in sorted(changed):
    fa=x['F'][j];fb=y['F'][k];p,L=classify(x['C'][fa],y['C'][fb]);q,M=classify(x['D'][fa],y['D'][fb]);orig,LR=classify(x['V'][fa],y['V'][fb])
    out.append({'faces':[j,k],'source':orig,'baseline':p,'candidate':q,'sourceMeasure':math.sqrt(float(LR)),'baselineMeasure':math.sqrt(float(L)),'candidateMeasure':math.sqrt(float(M)),'newLabelHit':(j,k) in ha-hb,'newLabelUncertain':(j,k) in ua-ub,'fixedCounts':[int(x['pin'][fa].sum()),int(y['pin'][fb].sum())],'rawVertices':[fa.tolist(),fb.tolist()]})
   rr={'pair':[a,b],'changed':out,'newActualFromBaseline':sum(z['baseline']=='separated'and z['candidate']!='separated'for z in out),'newActualFromSource':sum(z['source']=='separated'and z['candidate']!='separated'for z in out)}
   rawRows.append(rr)
   if out:print('WIDE_RAW_EXACT',json.dumps({'radius':radius,**rr}),flush=True)
 shared=[]
 def sssets(a):return ({(x['shared'],*z)for x in a for z in x.get('hits',[])},{(x['shared'],*z)for x in a for z in x.get('uncertain',[])})
 for typ,B in [('common',body),('raw',raw)]:
  for id in names:
   x=B[id];p,q=sssets(audit(x['C'],x['F']));h,u=sssets(audit(x['D'],x['F']));shared.append({'type':typ,'id':id,'newRelative':len(h-p),'newUnresolvedRelative':len(u-q)})
 out={'radius':radius,'bodyPairCount':len(pairs),'bodyNewRelative':sum(x['newRelative']for x in pairs),'bodyNewUnresolvedRelative':sum(x['newUnresolvedRelative']for x in pairs),'bodyNewVsSource':sum(x['newVsSource']for x in pairs),'raw':rawRows,'shared':shared,'fullBodyPairs':pairs,'releaseReady':False};rows.append(out)
 print('WIDE_EXACT_SUMMARY',json.dumps({k:v for k,v in out.items()if k not in ('raw','fullBodyPairs')}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':'All-body actual material names with renderer float32 roundtrip and exact raw label residuals. No release qualification.','rows':rows,'releaseReady':False},indent=2))
