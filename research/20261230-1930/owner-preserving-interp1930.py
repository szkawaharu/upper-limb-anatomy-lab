"""Research continuous owner-preserving interpolation prototype for a
rigid SLERP interpolant, not the actual app rig path. Blend endpoint
ambient maps and add a source-domain PL correction on the true-owner
main-lattice nodes; the owner stencil is entirely on its rigid group
and no fine correction acts on it. Rigid node target is exact affine
in source position. Bound the adjustment uniformly by rotation chord
curvature plus endpoint errors, and its PL Jacobian by 2sqrt(3)*delta/h.
Combine with prior exact material bounds; nonlinear stock/bone contact
for this adjusted interpolant still must be independently tested."""
from pathlib import Path
import numpy as np,json,hashlib,pickle,math
from scipy.spatial.transform import Rotation,Slerp
from fractions import Fraction as Q
D=Path('work1930interp');P=Path('/tmp/native-lat-field0200');B=Path('work1730adaptexact');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();M=json.load(open(P/'manifest.json'));rig=json.load(open('work1830/rig-refine-bones1830.json'));mat=json.load(open(D/'material-composed-local1930.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
src=rd('sourceFloat32');pins=rd('sourceIndex')[rd('pins')];own=rd('owners');rec=json.load(open(B/'chart-receipt.json'));bb=(B/'base-chart.pkl').read_bytes();ff=(B/'fine-chart.pkl').read_bytes();assert H(bb)==rec['baseChartSHA']and H(ff)==rec['fineChartSHA'];chart=pickle.loads(bb);fine=pickle.loads(ff)
def field(a,m):
 if a==.8125:d=Path('work1830fit');tag='disjunctive'
 elif a==.828125:d=Path('work1930advance');tag='midpoint'
 else:d=Path('work1900advance');tag='disjunctive'if m=='fixed'else'minslack'
 return np.load(d/f'{tag}-field-{m}-{a:g}-main.npz')
def ceilq(v):
 q=Q(math.ceil(v*1e12)+1,10**12);assert float(q)>=v;return q
rows=[]
for a,b in [(.8125,.828125),(.828125,.84375)]:
 for m in ['fixed','slide']:
  g0=field(a,m);g1=field(b,m);assert np.array_equal(g0['sourceShape'],g1['sourceShape'])and np.array_equal(g0['origin'],g1['origin'])and g0['step']==g1['step']
  n=tuple(map(int,g0['sourceShape']));h=float(g0['step']);nodes=g0['origin']+np.stack(np.unravel_index(np.arange(np.prod(n)),n),1)*h
  W0=g0['mapped'].reshape(-1,3);W1=g1['mapped'].reshape(-1,3);g=np.load(f'work1300/results/low-grid-owner-{m}1300.npz');base=np.load(B/'expanded-source/compact-common-partition1200.npz');used=base['used'];assert np.array_equal(used[:len(src)],np.arange(len(src)))
  groups=[];maxd=0.;samples=[]
  for o,k in [(1,'scapula'),(2,'humerus')]:
   if m=='slide'and o==1:continue
   ids=pins[own==o];N=g[k];Nset=set(map(int,N));assert len(N) and not set(N)&set(g['boundary']) and not set(N)&set(g['stationary'])
   for i in ids:
    t,ii,w,den=chart[int(i)];assert t==0 and fine[int(i)] is None and all(int(j)in Nset for j,x in zip(ii,w)if x)
   rr=[rig[f'{v:g}'][k]for v in [a,b]];assert rr[0]['rest']==rr[1]['rest'];rot=Rotation.from_quat([q['q']for q in rr]);sl=Slerp([0.,1.],rot);p0,p1=[np.asarray(q['p'])/s for q in rr];rest=np.asarray(rr[0]['rest'])/s;local=nodes[N]-rest
   end0=rot[0].apply(local)+p0;end1=rot[1].apply(local)+p1;endErr=max(float(np.linalg.norm(W0[N]-end0,axis=1).max()),float(np.linalg.norm(W1[N]-end1,axis=1).max()))
   omega=float((rot[0].inv()*rot[1]).magnitude())+1e-12;rad=float(np.linalg.norm(local,axis=1).max());bound=endErr+omega*omega*rad/8+1e-9;maxd=max(maxd,bound)
   groups.append({'role':k,'ownerCount':len(ids),'mainNodeCount':len(N),'endpointNodeErrorMm':endErr,'rigidChordCorrectionBoundMm':bound})
   for t in [0,.25,.5,.75,1]:
    tgt=sl([t]).apply(local)[0] if False else sl(t).apply(local)+(1-t)*p0+t*p1
    vtarget=sl(t).apply(src[ids].astype(float)/s-rest)+(1-t)*p0+t*p1
    W=(1-t)*W0+t*W1;W[N]=tgt
    deltaMax=float(np.linalg.norm(W[N]-((1-t)*W0[N]+t*W1[N]),axis=1).max());assert deltaMax<=bound
    v=[]
    for i in ids:
     _,j,w,d=chart[int(i)];v.append(np.sum(W[list(j)]*np.asarray([x/d for x in w])[:,None],axis=0))
    v=np.asarray(v);err=float(np.linalg.norm(v-vtarget,axis=1).max());assert err<1e-8
    samples.append({'ownerRole':k,'fraction':t,'maxOwnerErrorMm':err,'maxNodeCorrectionMm':deltaMax})
  # The groups are disjoint; stationary is untouched. Source-domain
  # correction PL changes at most 2*delta along each coordinate edge.
  d=ceilq(maxd);gJ=Q(7,2)*d/Q.from_float(h);r=next(x for x in mat['rows']if x['mode']==m and x['interval']==[a,b]);slo=Q(r['composedSingularLower']);shi=Q(r['composedSingularUpper']);dl=Q(r['composedDetLower']);du=Q(r['composedDetUpper']);L=Q(r['ambientDisplacementLipschitzUpper']);q=gJ/slo;lo=dl*(1-q)**3;hi=du*(1+q)**3;assert slo-gJ>=Q(1,2)and shi+gJ<=2 and lo>=Q(1,2) and hi<=2 and L+gJ<1
  rows.append({'mode':m,'interval':[a,b],'groups':groups,'sampledOwnerResults':samples,'maxNodeAdjustmentMm':str(d),'sourceCorrectionJacobianUpper':str(gJ),'correctedDetLower':str(lo),'correctedDetUpper':str(hi),'correctedSingularLower':str(slo-gJ),'correctedSingularUpper':str(shi+gJ),'correctedGlobalDisplacementLipschitzUpper':str(L+gJ),'materialPass':True,'stockAndBoneContactRecheckRequired':True,'actualAppRigNotCertified':True,'releaseReady':False})
r={'scope':__doc__,'rows':rows,'maxNodeAdjustmentMm':max(float(Q(z['maxNodeAdjustmentMm']))for z in rows),'maxSampledOwnerErrorMm':max(x['maxOwnerErrorMm']for z in rows for x in z['sampledOwnerResults']),'releaseReady':False};(D/'owner-preserving-prototype1930.json').write_text(json.dumps(r,indent=2));print(r['maxNodeAdjustmentMm'],r['maxSampledOwnerErrorMm'])
