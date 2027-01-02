"""Exact necessary local conditions on all 2/3 forced vertices of every
tetra, including partially constrained tetra. An immutable edge or face
violating local singular/area bounds excludes this lattice independent of
free-node optimizer; monotonicity exclusions are reference-specific.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,itertools,math,sys,time
from scipy.spatial.transform import Rotation
O=Path('../grid2000');cert=O/(sys.argv[1]if len(sys.argv)>1 else 'shared-boundary-exact2000.json.gz');q=json.loads(gzip.decompress(cert.read_bytes()));lo=tuple(Q(v)for v in q['lo']);h=Q(q['h']);n=tuple(q['n']);st=(n[1]*n[2],n[2],1);F={int(i):tuple(Q(v)for v in b)for i,a,b in q['forms'] if not a};den=math.lcm(2,*(v.denominator for row in F.values()for v in row));X={i:tuple(int((lo[k]+h*int(a))*den)for k,a in enumerate(np.unravel_index(i,n)))for i in F};Y={i:tuple(int(v*den)for v in row)for i,row in F.items()}
gauge=O/(cert.stem.replace('.json','')+'-gauge.json');rv=json.load(open(gauge))['bestRotation']if gauge.exists()else q['referenceRotation'];R=Rotation.from_rotvec(rv).as_matrix().T;r=[[Q(float(v))for v in row]for row in R];rden=math.lcm(*(v.denominator for row in r for v in row));ri=[[int(v*rden)for v in row]for row in r]
def dif(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def psd2(M):return M[0][0]>=0 and M[1][1]>=0 and M[0][0]*M[1][1]>=M[0][1]*M[1][0]
def det2(M):return M[0][0]*M[1][1]-M[0][1]*M[1][0]
def Ry(y):return tuple(dot(row,y)for row in ri)
edges=set();faces=set();tets=0
for c in np.indices(tuple(v-1 for v in n)).reshape(3,-1).T:
 a=sum(int(v)*s for v,s in zip(c,st))
 for perm in itertools.permutations(range(3)):
  js=[a]
  for ax in perm:js.append(js[-1]+st[ax])
  j=sorted(i for i in js if i in F)
  if len(j)>=2:edges.update(itertools.combinations(j,2))
  if len(j)>=3:faces.update(itertools.combinations(j,3))
  tets+=len(j)==4
ec=[0]*3;fc=[0]*5;bad=[]
for a,b in sorted(edges):
 x=dif(X[b],X[a]);y=dif(Y[b],Y[a]);d0=dot(x,x);d1=dot(y,y);flags=[4*d1<d0,d1>4*d0,200*dot(x,Ry(y))<rden*d0]
 ec=[i+int(j)for i,j in zip(ec,flags)]
 if any(flags)and len(bad)<30:bad.append(dict(kind='edge',ids=[a,b],flags=flags,source=[list(map(str,X[i]))for i in (a,b)],target=[list(map(str,Y[i]))for i in (a,b)],den=den,ratio=float(Q(d1,d0))**.5))
for a,b,c in sorted(faces):
 x=[dif(X[i],X[a])for i in [b,c]];y=[dif(Y[i],Y[a])for i in [b,c]];G0=[[dot(i,j)for j in x]for i in x];G1=[[dot(i,j)for j in y]for i in y];d0=det2(G0);d1=det2(G1);assert d0>0
 Mn=[[dot(i,Ry(j))for j in y]for i in x]
 flags=[not psd2([[4*G1[i][j]-G0[i][j]for j in range(2)]for i in range(2)]),not psd2([[4*G0[i][j]-G1[i][j]for j in range(2)]for i in range(2)]),4*d1<d0,d1>4*d0,not psd2([[100*(Mn[i][j]+Mn[j][i])-rden*G0[i][j]for j in range(2)]for i in range(2)])]
 fc=[i+int(j)for i,j in zip(fc,flags)]
 if any(flags)and len(bad)<30:bad.append(dict(kind='face',ids=[a,b,c],flags=flags,source=[list(map(str,X[i]))for i in (a,b,c)],target=[list(map(str,Y[i]))for i in (a,b,c)],den=den,areaRatio=float(Q(d1,d0))**.5))
r=dict(scope=__doc__,certificate=cert.name,referenceRotation=rv,forcedEdges=len(edges),edgeViolationsLowerUpperMono=ec,forcedFaces=len(faces),faceViolationsSingularLowerUpperAreaLowerUpperMono=fc,fullyForcedTets=tets,firstBad=bad,localMaterialNecessaryPass=not any(ec[:2]+fc[:4]),localMonoNecessaryPass=not(ec[2]or fc[4]),releaseReady=False);print({k:v for k,v in r.items()if k!='firstBad'},flush=True);(O/(cert.stem.replace('.json','')+'-partial-simplex.json')).write_text(json.dumps(r,indent=2)+'\n')
