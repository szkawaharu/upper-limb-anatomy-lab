"""Static whole native serratus self audit at exact 87 degree candidate.
Complete nonadjacent broadphase, exact Float32 pair classification and
complete shared-feature integer check; original-vs-current identities."""
import numpy as np,json,hashlib,sys,importlib.util
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work0730/results');O=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
q=np.load(O/'serratus-native-repaired-870700.npz');X=q['restF32'];F=q['faces'].astype(int);Y=q['positionsF32'];p=D/sys.argv[1];z=np.load(p);n=int(z['latCount']);I=z['index']>=n;C=Y.copy();C[z['index'][I]-n]=z['position'][I]
sp=importlib.util.spec_from_file_location('shared_exact',D/'exact-shared-feature1830.py');shared=importlib.util.module_from_spec(sp);sp.loader.exec_module(shared)
def audit(v):
 a=v[F].astype(float)/S;hit=set();unc=set();ct=0
 for i,j in broad(a,a):
  ok=(i<j)&~(F[i,:,None]==F[j,None,:]).any((1,2));i=i[ok];j=j[ok];ct+=len(i)
  for st in range(0,len(i),3000):
   ii=i[st:st+3000];jj=j[st:st+3000];ok=sat(a[ii],a[jj])<=EPS
   for u,w in zip(ii[ok],jj[ok]):
    ty,_=classify(v[F[u]],v[F[w]])
    if ty=='degenerate':unc.add((int(u),int(w)))
    elif ty!='separated':hit.add((int(u),int(w)))
 return hit,unc,ct
inv=shared.pair_list(F);res={'scope':__doc__,'candidateSHA':H(p.read_bytes()),'faces':len(F),'sharedPairs':len(inv),'rows':[],'releaseReady':False};prev=None
for name,v in [('source',X),('baseline',Y),('candidate',C)]:
 h,u,ct=audit(v);a=shared.audit(v,F,inv);spairs={tuple(z['pair']) for z in a['witnesses']};row={'name':name,'poseSHA':H(v.tobytes()),'nonadjacent':len(h),'uncertain':len(u),'shared':len(spairs),'broadCandidates':ct,'pairs':sorted(h),'sharedPairs':sorted(spairs)}
 if prev is not None:row.update({'addedNonadjacentVsSource':len(h-prev[0]),'addedSharedVsSource':len(spairs-prev[1])})
 else:prev=(h,spairs)
 res['rows'].append(row);print({k:v for k,v in row.items()if not k.endswith('Pairs')and k!='pairs'},flush=True);(D/'whole-serratus-self0730.json').write_text(json.dumps(res,indent=2))
