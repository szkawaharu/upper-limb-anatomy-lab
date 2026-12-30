"""Integer-arithmetic certificate of the actual stored binary64 grid.
Uniform bounding of the displacement Jacobian Frobenius norm below 1
implies global injection of the continuous piecewise-affine map with
identity extension. Exact determinant interval [0.6,1.65] and singular
values in (0.60,1.70) tested independently for every tetrahedron. This is
geometry/material-map evidence, not a clinical or rendered-mesh test."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,time
D=Path(sys.argv[2]);p=D/sys.argv[1];q=np.load(p);W=q['mapped'];n=tuple(q['sourceShape']);h=float(q['step']);lo=q['origin'];assert h.is_integer()
H=lambda b:hashlib.sha256(b).hexdigest()
flat=W.reshape(-1,3);rat=[float(x).as_integer_ratio()for x in flat.ravel()];den=max(b for a,b in rat);assert all(den%b==0 for a,b in rat);arr=[[rat[3*i+k][0]*(den//rat[3*i+k][1])for k in range(3)]for i in range(len(flat))]
K=den*int(h);K2=K*K;K3=K2*K
coords=np.stack(np.unravel_index(np.arange(len(flat)),n),1);B=((coords==0)|(coords==np.array(n)-1)).any(1);assert np.array_equal(flat[B],lo+coords[B]*h)
idx=np.arange(len(flat)).reshape(*n)[:-1,:-1,:-1].ravel();stride=[n[1]*n[2],n[2],1]
def det(M):
 a,b,c=M
 return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def pd(M):return M[0][0]>0 and M[0][0]*M[1][1]-M[0][1]*M[1][0]>0 and det(M)>0
rows=[]
for o in itertools.permutations(range(3)):
 minimum=K3*100;maximum=0;normMax=0;badMinCells=[];badMin055=0;badSign=badVol=badMin=badMax=badInject=0
 for i in idx:
  i=int(i);vertices=[i];C=[None]*3
  for ax in o:
   j=i+stride[ax];C[ax]=[arr[j][k]-arr[i][k]for k in range(3)];i=j;vertices.append(i)
  # C columns, transpose leaves determinant unchanged.
  d=det(C);minimum=min(minimum,d);maximum=max(maximum,d);badSign+=d<=0;badVol+=(5*d<3*K3 or 20*d>33*K3)
  gram=[[sum(C[a][k]*C[b][k]for k in range(3))for b in range(3)]for a in range(3)]
  minBad=not pd([[100*gram[a][b]-(36*K2 if a==b else 0)for b in range(3)]for a in range(3)])
  badMin+=minBad;badMin055+=not pd([[400*gram[a][b]-(121*K2 if a==b else 0)for b in range(3)]for a in range(3)])
  if minBad:badMinCells.append({'vertices':list(map(int,vertices)),'mappedLoNumerator':[min(arr[v][k]for v in vertices)for k in range(3)],'mappedHiNumerator':[max(arr[v][k]for v in vertices)for k in range(3)]})
  badMax+=not pd([[(289*K2 if a==b else 0)-100*gram[a][b]for b in range(3)]for a in range(3)])
  fr=sum((C[a][b]-(K if a==b else 0))**2 for a in range(3)for b in range(3));normMax=max(normMax,fr);badInject+=fr>=K2
 row={'permutation':o,'tetrahedra':len(idx),'minDet':minimum/K3,'maxDet':maximum/K3,'maxExactFrobeniusSquared':normMax/K2,'nonpositive':int(badSign),'volumeOutside':int(badVol),'minSingularAtOrBelow0_60':int(badMin),'minSingularAtOrBelow0_55':int(badMin055),'tightFailures':badMinCells,'maxSingularAtOrAbove1_70':int(badMax),'injectionBoundFailed':int(badInject)};rows.append(row);print(row,flush=True)
keys=['nonpositive','volumeOutside','minSingularAtOrBelow0_55','minSingularAtOrBelow0_60','maxSingularAtOrAbove1_70','injectionBoundFailed'];tot={k:sum(r[k]for r in rows)for k in keys}
result={'scope':__doc__,'candidate':p.name,'gridSHA':H(W.tobytes()),'coordinateCommonDenominator':str(den),'tetrahedra':sum(r['tetrahedra']for r in rows),'identityBoundaryExact':True,'totals':tot,'injectiveExactPL':tot['injectionBoundFailed']==0,'allVolumeAndDirectionExact':not any(tot[k]for k in keys[:4]),'rows':rows,'releaseReady':False}
(D/(p.stem+'-reserve-local1900.json')).write_text(json.dumps(result,indent=2,default=int));print(result,flush=True)
