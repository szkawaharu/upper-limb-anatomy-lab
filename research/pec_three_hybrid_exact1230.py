"""Distinguish mixed free/support triangle contacts from fixed-coordinate rounding.
No geometry change or acceptance threshold change. Exact rational affine map
is used only to prove source contact invariance for simultaneously fixed
triangles sharing the very same original rigid transform."""
from pathlib import Path as P
import numpy as np,json,math
from fractions import Fraction as Q
from collections import Counter
from scipy.spatial.transform import Rotation
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text()
exec(compile(src[:src.index('audits=[]')],'prior exact inputs','exec'))
t=(R/'pec_three_exact_contact1230.py').read_text()
exec(compile(t[t.index('def add('):t.index('def fixtures(')],'exact contact','exec'))
def exact(T):return [tuple(x if isinstance(x,Q)else Q.from_float(float(x))for x in v)for v in T]
O=P('test-results/v077-three-hybrid-exact1230');O.mkdir(parents=True,exist_ok=True)
G=folder('gap1230');fr=next(x for x in json.load(open(G/'receipt.json'))['frames']if x['pose']['tag']=='plane90');s=.00555
qH=fr['prep']['bones']['humerus'];R1=Rotation.from_quat(qH['q']);rv=R1.as_rotvec();theta=float(norm(rv));omega=np.array([[0,-rv[2],rv[1]],[rv[2],0,-rv[0]],[-rv[1],rv[0],0]]);I3=np.eye(3);om2=omega@omega
def J(t):return t*I3+(1-np.cos(t*theta))/theta**2*omega+(t*theta-np.sin(t*theta))/theta**3*om2
translation=np.array(qH['p'])/s-R1.apply(np.array(qH['rest'])/s);v=np.linalg.solve(J(1.),translation)
def T(a):return Rotation.from_rotvec(rv*a),J(a)@v
out=[]
for a in [.000625,.0025,.02,.12]:
 X,d=readpose(a);rot,tr=T(a);M=exact(rot.as_matrix());tr=exact([tr])[0];detQ=dot(M[0],cross(M[1],M[2]));assert detQ>0
 def transform(A,flag):
  e=exact(A)
  if flag=='p0':return e
  return [tuple(dot(row,z)+tt for row,tt in zip(M,tr))for z in e]
 row={'a':a,'exactAffineDeterminant':float(detQ),'pairs':[]}
 for x,y in spec:
  h0,u0,_=baseOld[x,y];h,u,_=pair(x,y,d[x],d[y],False);C=Counter();records=[]
  for i,j in sorted(h0|u0|h|u):
   f=raw[x]['F'][i];g=raw[y]['F'][j];A=rest[x][f];B=rest[y][g];C1=d[x][f];C2=d[y][g];p,L0=classify(A,B);q,L1=classify(C1,C2)
   if not (p=='separated' and q!='separated' or p=='point' and q in ('segment','area')):continue
   fa=[('p0' if raw[x]['p0'][z] else 'p1' if raw[x]['p1'][z] else 'free')for z in f];fb=[('p0' if raw[y]['p0'][z] else 'p1' if raw[y]['p1'][z] else 'free')for z in g]
   flag=fa[0];same=flag!='free' and all(z==flag for z in fa+fb)
   C[p+'->'+q]+=1;C['allSixSameRigid' if same else 'mixedOrFree']+=1
   record={'faces':[i,j],'source':p,'stored':q,'storedMeasure':math.sqrt(float(L1)),'fixedKinds':[fa,fb],'allSixSameRigid':same}
   # Hybrid rational geometry only: do not modify actual stored vertices.
   def hybrid(src,stored,kinds):
    return [transform([v],flag)[0] if flag!='free' else exact([w])[0] for v,w,flag in zip(src,stored,kinds)]
   H1=hybrid(A,C1,fa);H2=hybrid(B,C2,fb);ph,lh=classify(H1,H2)
   C['hybrid:'+p+'->'+ph]+=1
   record.update({'hybrid':ph,'hybridMeasure':math.sqrt(float(lh)),'hybridFixedRoundoffMaxMm':max(math.sqrt(float(norm2(sub(z,w))))for z,w in zip(H1+H2,exact(np.vstack([C1,C2]))))})
   if same:
    P1=transform(A,flag);P2=transform(B,flag);pp,ll=classify(P1,P2);assert pp==p,(p,pp)
    err=max(math.sqrt(float(norm2(sub(z,w))))for z,w in zip(P1+P2,exact(np.vstack([C1,C2]))))
    record.update({'exactCommonAffine':pp,'maxStoredCoordinateRoundoffMm':err,'exactSourceMeasure':math.sqrt(float(L0)),'exactCommonAffineMeasure':math.sqrt(float(ll))})
    C['provedSourceClassInvariantWithSameRigid']+=1
   records.append(record)
  rr={'pair':[x,y],'counts':dict(C),'records':records};row['pairs'].append(rr)
  print('HYBRID_FIXED',json.dumps({**rr,'a':a,'records':[z for z in records if z['source']=='separated'][:12],'maxRoundoff':max([z.get('maxStoredCoordinateRoundoffMm',0)for z in records]+[0])}),flush=True)
 out.append(row);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
