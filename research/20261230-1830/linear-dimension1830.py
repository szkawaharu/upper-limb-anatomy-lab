"""Exact normal-cross Bernstein certificate: for source segment-contact pairs
not strictly separated by the linear sweep, nonparallel nonzero normals
throughout the LINEAR endpoint trajectories imply no area contact.
Not a nonlinear actual rig or penetration-depth guarantee."""
from pathlib import Path
import numpy as np,json,math,sys,time
from fractions import Fraction as Q
D=Path('work1830');R=Path('/tmp/stock-native1800-dense');B=Path('work1800/expanded-source');m=sys.argv[1];a=float(sys.argv[2]);b=float(sys.argv[3]);O=D/f'linear-{m}-{a:g}-{b:g}';r=json.load(open(O/'receipt.json'));assert r['all16'] and not r['sourceSeparatedUnresolved'];F=np.load(B/'compact-common-partition1200.npz')['faces'];sr=json.load(open(R/'receipt.json'));poses={q['angle']:q for q in sr['poses']}
def pose(a):
 p={.5625:Path('work1800lower/disjunctive-pose-0.5625'),.625:Path('work1800bridge/disjunctive-pose-0.625'),.6875:Path('work1800mid/disjunctive-pose-0.6875'),.75:Path('work1730adaptexact')/('joint-pose-0.75'if m=='fixed'else'finalslide-pose-0.75')}[a];return np.fromfile(p/f'{m}-decoded.bin','<f8').reshape(-1,3)
V0=pose(a);V1=pose(b)
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sc(a,n):return tuple(n*x for x in a)
def intcoords(arr):
 x=[float(v).as_integer_ratio()for v in arr.ravel()];d=max(y for _,y in x);assert all(d%y==0 for _,y in x);return [tuple(x[i+j][0]*(d//x[i+j][1])for j in range(3))for i in range(0,len(x),3)]
def normals(A,B):
 u=sub(A[1],A[0]);v=sub(A[2],A[0]);x=sub(B[1],B[0]);y=sub(B[2],B[0]);return [sc(cross(u,v),2),add(cross(u,y),cross(x,v)),sc(cross(x,y),2)]
def coeff(A,B):
 w=(1,2,1);d=[]
 for k in range(5):
  q=(0,0,0)
  for i in range(3):
   j=k-i
   if 0<=j<3:q=add(q,sc(cross(A[i],B[j]),w[i]*w[j]))
  d.append(q)
 return d
def passsign(q):return any(all(v[k]>0 for v in q)or all(v[k]<0 for v in q)for k in range(3))
def recursive(q,depth):
 if passsign(q):return True
 if not depth:return False
 levels=[q]
 for _ in range(4):levels.append([tuple((x+y)/2 for x,y in zip(a,b))for a,b in zip(levels[-1],levels[-1][1:])])
 L=[levels[i][0]for i in range(5)];R=[levels[4-i][-1]for i in range(5)];return recursive(L,depth-1) and recursive(R,depth-1)
rows=[];t=time.time()
for x in r['rows']:
 k=x['muscle'];p=O/(k+'-swept.u32');s=O/(k+'-source-separated.u32');pairs=np.fromfile(p,'<u4').reshape(-1,2);excluded=set(map(tuple,np.fromfile(s,'<u4').reshape(-1,2).tolist()));pairs=[(int(i),int(j))for i,j in pairs if (int(i),int(j)) not in excluded]
 assert len(pairs)==x['sourceAmbiguousClassifications'].get('segment',0) and not any(z not in ('segment','separated')for z in x['sourceAmbiguousClassifications'])
 if not pairs:continue
 q=next(z for z in sr['source']if z['id']==k);G=np.fromfile(R/'reference'/q['files']['faces']['name'],'<u4').reshape(-1,3);U0=np.fromfile(R/poses[a]['files'][k]['name'],'<f4').reshape(-1,3);U1=np.fromfile(R/poses[b]['files'][k]['name'],'<f4').reshape(-1,3)
 bad=[];direct=recursiveCount=0
 for i,j in pairs:
  v=intcoords(np.r_[V0[F[i]],V1[F[i]],U0[G[j]],U1[G[j]]].astype(float));A=normals(v[:3],v[3:6]);B=normals(v[6:9],v[9:]);cs=coeff(A,B)
  if passsign(cs):direct+=1;continue
  exact=[tuple(Q(x,math.comb(4,k))for x in p)for k,p in enumerate(cs)]
  if recursive(exact,16):recursiveCount+=1
  else:bad.append([i,j])
 rows.append({'muscle':k,'sourceSegmentPairs':len(pairs),'directNonparallel':direct,'subdivisionNonparallel':recursiveCount,'unresolved':bad});print(k,len(pairs),direct,recursiveCount,len(bad),flush=True)
q={'scope':__doc__,'mode':m,'interval':[a,b],'rows':rows,'sourceSegmentPairs':sum(x['sourceSegmentPairs']for x in rows),'unresolved':sum(len(x['unresolved'])for x in rows),'seconds':time.time()-t,'releaseReady':False};(O/'dimension.json').write_text(json.dumps(q,indent=2));print('COMPLETE',q['sourceSegmentPairs'],q['unresolved'],flush=True)
