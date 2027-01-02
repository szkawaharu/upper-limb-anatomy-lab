"""Search aligned conservative full-material cross-section seams enclosing all
430 known source-separated joint parent pairs. Test exact fixed seam triangle
contacts and coincident boundary-node conflicts BEFORE solving a common map.
A zero-contact seam is necessary only; material/injectivity and whole-body
contact are separate. No deformation adopted.
"""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,itertools,time
O=Path('../grid2000');G=Path('../grid1900');z=np.load(O/'seam-search-envelope2000.npz');origin=tuple(Q(float(v))for v in z['lo']);h=Q(float(z['h']));D=z['mid']|z['post'];S=z['serratus'];shape=np.array(D.shape)+1
sr=Path('research/20270102-2000/extend-occupied-boundary2000.py').read_text();a=sr.index('def weights(');b=sr.index("d=Map(");exec(sr[a:b]);mD=Map(G/'deltoid-fresh1351900.npz');mS=Map(G/'serratus-fresh1351900-h12.npz')
s=Path('research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q,'Fraction':Q,'np':np};exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
@lru_cache(None)
def source(i):
 x=np.unravel_index(i,tuple(shape));return tuple(origin[k]+int(x[k])*h for k in range(3))
@lru_cache(None)
def target(chart,i):return (mD if chart==0 else mS).eval(source(i))
@lru_cache(None)
def triangle(chart,face):
 q=[target(chart,i)for i in face];return q,tuple(min(t[k]for t in q)for k in range(3)),tuple(max(t[k]for t in q)for k in range(3))
def boundary(mask,l,r):
 # crop from full source-proven masks; no truncated flood.
 sl=tuple(slice(x,y)for x,y in zip(l,r));m=mask[sl];n=np.array(m.shape)+1;faces=[]
 for ax in range(3):
  qq=[k for k in range(3)if k!=ax]
  for side in [0,n[ax]-1]:
   sl0=[slice(None)]*3;sl0[ax]=0 if side==0 else -1
   for u,v in np.argwhere(m[tuple(sl0)]):
    def vtx(a,b):
     zz=np.zeros(3,int);zz[ax]=side;zz[qq]=[u+a,v+b];return int(np.ravel_multi_index(tuple(zz+l),tuple(shape)))
    a,b,c,d=vtx(0,0),vtx(1,0),vtx(0,1),vtx(1,1);faces.extend([(a,b,d),(a,d,c)])
 return m,faces
def check(a,b):
 l=np.array([int((Q(v)-origin[k])/h)for k,v in enumerate(a)]);r=np.array([int((Q(v)-origin[k])/h)for k,v in enumerate(b)])
 assert (l>=0).all()and(r<shape).all();mD0,fa=boundary(D,l,r);mS0,fb=boundary(S,l,r)
 nd=set(itertools.chain(*fa));ns=set(itertools.chain(*fb));over=nd&ns;conf=sum(target(0,i)!=target(1,i)for i in over)
 A=[triangle(0,ff)for ff in fa];B=[triangle(1,ff)for ff in fb];Al=np.array([[float(x)for x in l]for t,l,h0 in A]);Ah=np.array([[float(x)for x in h0]for t,l,h0 in A]);Bl=np.array([[float(x)for x in l]for t,l,h0 in B]);Bh=np.array([[float(x)for x in h0]for t,l,h0 in B]);counts={};witness=[]
 for i,(aa,al,ah) in enumerate(A):
  js=np.flatnonzero(((Al[i]<=Bh+1e-9)&(Ah[i]>=Bl-1e-9)).all(1))
  for j in js:
   bb,bl,bh=B[j]
   if any(x>y or z>w for x,y,z,w in zip(al,bh,bl,ah)):continue
   cl=classifyQ(aa,bb)[0];counts[cl]=counts.get(cl,0)+1
   if cl!='separated'and len(witness)<5:witness.append(dict(classification=cl,deltoid=[list(map(str,source(i)))for i in fa[i]],serratus=[list(map(str,source(i)))for i in fb[j]]))
 return dict(lo=a,hi=b,materialCells=int((mD0|mS0).sum()),emptyCells=int((~(mD0|mS0)).sum()),overlapMaterialCells=int((mD0&mS0).sum()),deltoidBoundaryNodes=len(nd),serratusBoundaryNodes=len(ns),boundaryOverlap=len(over),boundaryNodeConflicts=conf,deltoidBoundaryFaces=len(fa),serratusBoundaryFaces=len(fb),contactCounts=counts,intersecting=int(sum(v for k,v in counts.items()if k not in ['separated','degenerate'])),witness=witness)
# Every box encloses raw original source min/max of all 430 pairs:
srcLo=[74.75309753417969,274.2662672438064,34.12741566563512];srcHi=[97.4000015258789,288.8363356031814,85.23606444264317]
base=([72,273,33],[99,291,87]);boxes=[
([73.5,273,33],[97.5,289.5,85.5]),([73.5,273,33],[99,291,87]),base,
([72,273,33],[97.5,291,87]),([72,273,33],[99,289.5,87]),([72,273,33],[99,291,85.5]),([72,271.5,33],[99,291,87]),([72,273,31.5],[99,291,87]),([72,273,33],[100.5,291,87]),([70.5,273,33],[99,291,87]),([72,273,33],[99,292.5,87]),([72,273,33],[99,291,88.5]),([69,270,30],[102,294,90]),([66,267,27],[105,297,93])]
for ax in range(3):
 for step in (3,4.5,6):
  a=base[0].copy();b=base[1].copy();a[ax]-=step;boxes.append((a,b))
  a=base[0].copy();b=base[1].copy();b[ax]+=step;boxes.append((a,b))
for step in (1.5,3,4.5,6):
 a=[x-step for x in base[0]];b=[x+step for x in base[1]];boxes.append((a,b))
boxes.extend([([66,264,24],[108,300,96]),([66,270,30],[108,294,90]),([69,264,27],[102,300,93]),([69,270,24],[102,294,96]),([72,264,24],[99,300,96])])
unique=[];seen=set()
for a,b in boxes:
 key=tuple(a+b)
 if key in seen:continue
 if any(a[k]<float(origin[k])or b[k]>float(origin[k]+h*(shape[k]-1))or a[k]>srcLo[k]or b[k]<srcHi[k]for k in range(3)):continue
 seen.add(key);unique.append((a,b))
rec=[];ts=time.time()
for idx,(a,b)in enumerate(unique):
 r=check(a,b);r['box']=idx;rec.append(r);print(idx,a,b,r['intersecting'],r['boundaryNodeConflicts'],r['materialCells'],round(time.time()-ts,1),flush=True)
 (O/'seam-location-search2000.json').write_text(json.dumps(dict(scope=__doc__,sourceBounds=[srcLo,srcHi],boxes=rec,releaseReady=False),indent=2)+'\n')
