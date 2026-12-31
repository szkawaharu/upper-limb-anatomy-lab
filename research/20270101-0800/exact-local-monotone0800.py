"""Exact dyadic positive monotonic derivative on every CONSERVATIVELY
RETAINED material tetra only. Not a global convex-box injectivity
certificate. Use the separate domain pair proof to rule out extra
intersections across nonconvex retained cells. No anatomical release."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,time
P=Path(sys.argv[1]);z=np.load(P);Y=z['field'];R=z['referenceRotation'].T;n=z['n'];h=float(z['step']);H=lambda b:hashlib.sha256(b).hexdigest()
def ints(x):
 a=[float(v).as_integer_ratio()for v in x.ravel()];d=max(v for _,v in a);assert all(d%v==0 for _,v in a);return [u*(d//v)for u,v in a],d
hr,hd=h.as_integer_ratio();a,d=ints(Y);rr,rden=ints(R);rot=[rr[3*j:3*j+3]for j in range(3)];K=d*hr*rden;I=[tuple(a[3*j+k]*hd for k in range(3))for j in range(len(Y))]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def det(M):return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
def psd(M):
 if any(M[i][i]<0 for i in range(3)):return False
 if any(M[i][i]*M[j][j]<M[i][j]*M[i][j]for i in range(3)for j in range(i)):return False
 return det(M)>=0
stride=np.array([n[1]*n[2],n[2],1]);assert z["retained"].shape==tuple(n-1);start=np.argwhere(z["retained"])@stride;bad=[];rows=[];ts=time.time();good=z['retained'].copy()
for perm in itertools.permutations(range(3)):
 count=0
 for k in start:
  k=int(k);C=[None]*3;i=k
  for ax in perm:j=i+int(stride[ax]);C[ax]=sub(I[j],I[i]);i=j
  # C[a] is differential column of field; R already stored T.
  M=[[sum(rot[i][j]*C[k][j]for j in range(3))for k in range(3)]for i in range(3)]
  # T J + J^T T^T divided by K; subtract .01 I and scale by 100.
  Q=[[100*(M[i][j]+M[j][i])-(K if i==j else 0)for j in range(3)]for i in range(3)]
  if not psd(Q):
   count+=1;good[np.unravel_index(k,tuple(n))]=False
   if len(bad)<100:bad.append({'cell':k,'perm':perm})
 rows.append({'perm':perm,'cells':len(start),'failures':count})
q={'scope':__doc__,'fileSHA':H(P.read_bytes()),'fieldSHA':H(Y.tobytes()),'referenceSHA':H(z['referenceRotation'].tobytes()),'retainedTets':len(start)*6,'ambientGlobalMonotoneCertified':False,'retainedSHA':H(z['retained'].tobytes()),'monotoneLowerBound':.005,'rows':rows,'failureCount':sum(x['failures']for x in rows),'allPassed':not bad,'firstFailures':bad,'seconds':time.time()-ts,'releaseReady':False}
mask=P.with_name(P.stem+'-exact-local-good-cells.u8');good.astype('u1').tofile(mask);q.update(goodCellMaskSHA=H(mask.read_bytes()),goodCells=int(good.sum()),nonpositiveCells=int(z['retained'].sum()-good.sum()));P.with_name(P.stem+'-exact-local-monotone.json').write_text(json.dumps(q,indent=2));print(q['allPassed'],q['retainedTets'],q['failureCount'],q['seconds'])
