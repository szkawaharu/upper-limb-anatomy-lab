"""Check whether exact existing middle-trap owner point equations force
the strong H16/H12 owner cells. Exact rational source vertex barycentric
rows and independent modular rank. No permission to change owners."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,sys,math
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);k='v59TrapMiddle';w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);C=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3)
def canonical(x):
 a,b,c=[Q(float(v))for v in x];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
points=[canonical(x)for x in X[w[p]==1]]+[[Q(float(v))/S for v in x]for x in C[w==1]]
rows=[]
for h0 in [16,12]:
 z=np.load(D/f'middle-separate-a60-h{h0}-1430-ray0.25.npz');lo=[Q(float(v))for v in z['lo']];n=tuple(map(int,z['n']));h=Q(float(z['step']));weights=[];support=set()
 for x in points:
  q=[(x[i]-lo[i])/h for i in range(3)];c=[min(n[i]-2,q[i]//1)for i in range(3)];u=[q[i]-c[i]for i in range(3)];assert all(0<=v<=1 for v in u);order=sorted(range(3),key=lambda k:-u[k]);a,b,d=[u[k]for k in order];ww=[1-a,a-b,b-d,d];j=[(c[0]*n[1]+c[1])*n[2]+c[2]];stride=[n[1]*n[2],n[2],1]
  for k in order:j.append(j[-1]+stride[k])
  assert sum(ww)==1;row={int(i):v for i,v in zip(j,ww)if v};weights.append(row);support.update(row)
 ss=sorted(support);col={k:i for i,k in enumerate(ss)};f=sorted(map(int,z['pinScapula']));A=np.array([[float(q.get(i,0))for i in ss]for q in weights]);sv=np.linalg.svd(A,compute_uv=False)
 # A full column rank modulo a prime not dividing any denominator
 # is an exact sufficient certificate of full rational rank.
 prime=2147483647;B=[]
 for q in weights:
  den=math.lcm(*(v.denominator for v in q.values()));assert den%prime
  row=[0]*len(ss)
  for k,v in q.items():row[col[k]]=int(v.numerator*(den//v.denominator))%prime
  B.append(row)
 rank=0;piv=[];chosen=[];ind=list(range(len(B)))
 for j in range(len(ss)):
  i=next((i for i in range(rank,len(B))if B[i][j]),None)
  if i is None:continue
  B[i],B[rank]=B[rank],B[i];ind[i],ind[rank]=ind[rank],ind[i];v=B[rank][j];inv=pow(v,-1,prime);piv.append(v);chosen.append(ind[rank]);B[rank]=[x*inv%prime for x in B[rank]]
  for i in range(rank+1,len(B)):
   if B[i][j]:
    v=B[i][j];B[i]=[(x-v*y)%prime for x,y in zip(B[i],B[rank])]
  rank+=1
 row={'h':h0,'ownerRows':len(points),'rawOwnerRows':int((w[p]==1).sum()),'virtualRows':int((w==1).sum()),'exactSupportNodes':len(ss),'strongLockedNodes':len(f),'exactSupportEqualsStrong':ss==f,'exactModularRank':rank,'fullColumnRank':rank==len(ss),'modulus':prime,'pivotProductModPrime':int(math.prod(piv)%prime),'independentOriginalRowIndices':chosen,'numericalSingularValues':sv.tolist(),'numericRank':int(np.linalg.matrix_rank(A))}
 rows.append(row);print(h0,row['exactSupportNodes'],rank,row['exactSupportEqualsStrong'],row['numericRank'],flush=True)
(D/'middle-owner-rank1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
