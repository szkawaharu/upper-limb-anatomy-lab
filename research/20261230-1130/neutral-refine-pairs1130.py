"""Exact stored-coordinate candidate triangle contact, aggregated to
original source parent face identity despite conforming subdivision.
Compare each intersecting child-pair parent against the exact original
source parent triangles. No clinical or release proof."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk
from fractions import Fraction as Q
from scipy.spatial import cKDTree
R=Path('research');D=Path('../../work1130/results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F0=rd('faces').astype(int);p=D/sys.argv[1];q=np.load(p);V=q['position'];F=q['faces'].astype(int);parent=q['parent'];lab=q['part'];assert np.array_equal(q['source'][:len(X)],X.astype(float));assert len(parent)==len(F)and len(lab)==len(F)
out={'scope':__doc__,'candidateSHA':H(p.read_bytes()),'rows':[],'releaseReady':False}
for i,k in enumerate([0,7,8,9]):
 for l in [0,7,8,9][i+1:]:
  a=F[lab==k];b=F[lab==l];p0=parent[lab==k];p1=parent[lab==l];A=V[a].astype(float)/S;B=V[b].astype(float)/S;parents=set();unc=set();cnt=0
  for ii,jj in broad(A,B):
   cnt+=len(ii)
   for st in range(0,len(ii),3000):
    x=ii[st:st+3000];y=jj[st:st+3000];ok=sat(A[x],B[y])<=EPS
    for u,v in zip(x[ok],y[ok]):
     ty,_=classify(V[a[u]],V[b[v]]);pair=(int(p0[u]),int(p1[v]))
     if ty=='degenerate':unc.add(pair)
     elif ty!='separated':parents.add(pair)
  new=[];pre=[];u0=[]
  for u,v in parents:
   ty,_=classify(X[F0[u]],X[F0[v]])
   if ty=='separated':new.append((u,v))
   elif ty=='degenerate':u0.append((u,v))
   else:pre.append((u,v))
  row={'pair':[k,l],'intersectingParentPairs':len(parents),'preexistingParentPairs':len(pre),'newSourceSeparated':len(new),'uncertainParents':len(unc),'uncertainSourceParents':len(u0),'broadChildPairs':cnt,'newParentPairs':sorted(new)};out['rows'].append(row);print({k:v for k,v in row.items()if k!='newParentPairs'},flush=True);(D/(p.stem+'-parent-contact1130.json')).write_text(json.dumps(out,indent=2))
