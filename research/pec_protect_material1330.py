"""Independent material check of exact source-gated endpoint interpolation.
Reuse original raw surface endpoint arrays only at identical source positions.
Integrate missing interior nodes and changed derived-rest points in the two
original fields; check 32/64 convergence and original/alternative material
grids. Not a physical animation path or release candidate.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
R=P('research');O=P('test-results/v077-protect-material1330');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
def setup(path):
 src=(R/path).read_text();ns={'__name__':'material_field_reuse'}
 exec(compile(src[:src.index('# Exact field velocity')],path,'exec'),ns);return ns
B=setup('pec_three_common_flow1130.py');N=setup('pec_three_normal_guided1230.py')
names=B['names'];assert names==N['names']
for k in names:assert np.array_equal(B['raw'][k]['V'],N['raw'][k]['V'])and np.array_equal(B['raw'][k]['F'],N['raw'][k]['F'])
C=folder('base1330');D=folder('normal1330');Wit=folder('witness1330');wr=json.load(open(Wit/'receipt.json'));bad=np.array([r['coord']['V']for z in wr['diagnostics']for r in z['records']if r['added']['normal']-r['added']['C']>.1]);tree=cKDTree(np.unique(bad,axis=0))
A=folder('pecraw1130');mats=[]
for kind,id,path in [('original','v60PecAbd',A/'v60PecAbd'/'component0-exact-tets.npz'),('original','v60PecClav',next(P('/tmp/clav-tets1130').rglob('quality-exact-tets.npz'))),('original','v60PecStern',next(P('/tmp/stern-tets1130').rglob('quality-exact-tets.npz'))),('quality','v60PecAbd',R/'material-reference-20261229/rest.npz')]:
 q=np.load(path);mats.append((kind,id,q))
# Per material source coordinate matches based on the actual raw source mesh for
# that muscle. The boundary of derived material is never silently replaced with raw.
rows=[];missing=[];prepared=[]
for kind,id,q in mats:
 V=B['raw'][id]['V'];X=q['nodesMm'];I=q['boundaryIndices'];E=q['elements'];p0=np.zeros(len(X),bool);p1=p0.copy();major=q['rawMajorIndices']if 'rawMajorIndices'in q else np.arange(len(V));r=B['raw'][id];p0[I]=r['p0'][major];p1[I]=r['p1'][major];assert np.array_equal(X[I][p0[I]|p1[I]],V[major][p0[I]|p1[I]])
 rb=json.load(open(C/'receipt.json'))['rows'][0];rn=json.load(open(D/'receipt.json'))['rows'][0]
 def endpoint(rec,folder):
  z=next(z for z in rec['sets']if z['raw']and z['id']==id);f=folder/z['file'];assert H(f.read_bytes())==z['sha256'];m=np.load(f);assert np.array_equal(m['faces'],r['F']);return m['positionsMm']
 eb=endpoint(rb,C);en=endpoint(rn,D)
 y0=np.empty_like(X);y1=np.empty_like(X);known=np.zeros(len(X),bool)
 # Exact mapped boundary matches only; copied raw source offers the same field endpoint.
 match=(X[I]==V[major]).all(1);j=I[match];y0[j]=eb[major[match]];y1[j]=en[major[match]];known[j]=True
 y0[p0]=X[p0];y1[p0]=X[p0];y0[p1]=B['rigid'](X[p1],1);y1[p1]=N['rigid'](X[p1],1);known[p0|p1]=True
 ind=np.flatnonzero(~known);missing.append(X[ind]);prepared.append((kind,id,q,X,E,I,p0,p1,y0,y1,ind))
U,ui=np.unique(np.concatenate(missing),axis=0,return_inverse=True);print('PROTECT_MATERIAL_MISSING',len(U),sum(len(x)for x in missing),flush=True)
if len(U):
 cb=B['integrate'](U,64,20.,1.);cn=N['integrate'](U,64,20.,1.);cb32=B['integrate'](U,32,20.,1.);cn32=N['integrate'](U,32,20.,1.)
 errb=np.linalg.norm(cb-cb32,axis=1);errn=np.linalg.norm(cn-cn32,axis=1)
else:cb=cn=cb32=cn32=np.empty((0,3));errb=errn=np.zeros(0)
cursor=0
for kind,id,q,X,E,I,p0,p1,y0,y1,ind in prepared:
 j=ui[cursor:cursor+len(ind)];cursor+=len(ind);y0[ind]=cb[j];y1[ind]=cn[j]
 for rad in [0.,15.,20.]:
  w=np.zeros(len(X))if rad==0 else N['smooth'](tree.query(X)[0]/rad)
  Y=y0+(y1-y0)*w[:,None];assert np.array_equal(Y[p0|p1],y0[p0|p1])
  R0=np.stack([X[E[:,i]]-X[E[:,0]]for i in (1,2,3)],axis=2);R1=np.stack([Y[E[:,i]]-Y[E[:,0]]for i in (1,2,3)],axis=2);J=np.linalg.det(R1)/np.linalg.det(R0);neg=J<=0;bad= (J<.5)|(J>2);vv=np.abs(np.linalg.det(R0))/6
  row={'kind':kind,'id':id,'radiusMm':rad,'elements':len(E),'reusedRawOrFixed':int(len(X)-len(ind)),'integratedMissing':len(ind),'nonpositive':int(neg.sum()),'bandOut':int(bad.sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'negativeRestVolumeMm3':float(vv[neg].sum()),'outRestVolumeMm3':float(vv[bad].sum()),'totalVolumeRatio':float(vv@J/vv.sum()),'baseInternalConvergenceMaxMm':float(errb[j].max())if len(j)else 0.,'normalInternalConvergenceMaxMm':float(errn[j].max())if len(j)else 0.}
  rows.append(row);print('PROTECT_MATERIAL',json.dumps(row),flush=True)
  if rad in [15.,20.]:
   f=O/f'{kind}-{id}-{rad:g}.npz';np.savez_compressed(f,nodesMm=Y);row['sha256']=H(f.read_bytes())
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
