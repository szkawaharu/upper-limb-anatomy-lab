"""Research only: exact local provenance and convex local material flips for
the residual sliver. Preserve every original boundary face, node, pin and label.
A valid rest mesh is not a dynamic, clinical, or publication result."""
from pathlib import Path as P
from fractions import Fraction as Q
import numpy as np,json,hashlib,itertools,collections
O=P('test-results/v077-union-sliver-local1430');O.mkdir(parents=True,exist_ok=True)
ff=next(P('/tmp/cell').rglob('verifiedHolesQuality-cell-diagnostic.npz'));H=lambda b:hashlib.sha256(b).hexdigest()
assert H(ff.read_bytes())=='0546cfa4c5805d4d6be6ff76ce4803fe2b84734b79e7322f01b564affc0a3e62'
q=np.load(ff);W=q['nodesMm'];E=q['elements'][q['keepCandidate']];src=q['sourceVertexIndices'];F=q['originalFaces'];reg=q['sourceFaceRegion'];par=q['parentFace'];pins=q['originalPinIndices'];V=W[src];srcF=src[F];sliver=192493
assert set(E[sliver])=={27507,27462,27434,27459}
def qv(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
qr={}
def pt(i):
 i=int(i)
 if i not in qr:qr[i]=qv(W[i])
 return qr[i]
def det(t):
 a,b,c,d=[pt(x)for x in t];return dot(sub(b,a),cross(sub(c,a),sub(d,a)))
def faces(t):
 return np.sort(np.asarray(t,int)[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1)
def boundary(t):
 f,c=np.unique(faces(t),axis=0,return_counts=True);return set(map(tuple,f[c==1])),int((c>2).sum())
def volcond(t):
 X=W[np.asarray(t,int)];m=np.stack([X[:,k]-X[:,0]for k in [1,2,3]],axis=2);return abs(np.linalg.det(m))/6,np.linalg.cond(m)
def fset(t):
 return {tuple(sorted(map(int,f)))for f in itertools.combinations(t,3)}
def inside_cross(shared,d,e):
 a,b,c=[pt(i)for i in shared];p,r=pt(d),pt(e);n=cross(sub(b,a),sub(c,a));dd=dot(n,sub(p,a));de=dot(n,sub(r,a))
 if dd*de>=0:return False
 t=dd/(dd-de);x=add(p,mul(sub(r,p),t));den=dot(n,n)
 if den==0:return False
 b1=dot(cross(sub(x,a),sub(c,a)),n)/den;b2=dot(cross(sub(b,a),sub(x,a)),n)/den;b0=1-b1-b2
 return bool(0<t<1 and min(b0,b1,b2)>0)
origBoundary,_=boundary(E);sourceFaceRows={tuple(sorted(f)):i for i,f in enumerate(srcF)}
F0=faces(E);u,ii,c=np.unique(F0,axis=0,return_inverse=True,return_counts=True);order=np.argsort(ii,kind='stable');off=np.r_[0,np.cumsum(c)]
faceAdj={tuple(map(int,f)):np.unique(order[off[i]:off[i+1]]//4).tolist()for i,f in enumerate(u) if set(f)&set(E[sliver])}
sourceRows=[]
for j in E[sliver]:
 i=int(np.flatnonzero(src==j)[0]);ids=np.flatnonzero(np.any(F==i,axis=1))
 sourceRows.append({'node':int(j),'sourceVertex':i,'coordMm':W[j].tolist(),'fixed':bool(j in pins),'incidentSourceFaces':[{'id':int(k),'region':int(reg[k]),'parent':int(par[k]),'nodes':srcF[k].tolist()}for k in ids]})
faceRows=[]
for f in sorted(fset(E[sliver])):
 incident=faceAdj[f];source=sourceFaceRows.get(f)
 faceRows.append({'face':list(f),'neighbors':incident,'sourceFace':int(source)if source is not None else None,'isBoundary':f in origBoundary})
v,c0=volcond([E[sliver]]);d=det(E[sliver]);print('SLIVER_LOCAL_PROVENANCE',json.dumps({'tet':E[sliver].tolist(),'exactDet':str(d),'volume':float(v[0]),'condition':float(c0[0]),'nodes':sourceRows,'faces':faceRows}),flush=True)
# Independent winding samples for the original tetra and its immediate neighbors.
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
neighbor_ids=sorted(set(j for row in faceRows for j in row['neighbors']))
windRows=[]
for i in neighbor_ids:
 A=W[E[i]];p=np.r_[A.mean(0)[None],.15*A.sum(0)[None]+.4*A];vv,cc=volcond([E[i]])
 windRows.append({'tetIndex':i,'nodes':E[i].tolist(),'volumeMm3':float(vv[0]),'condition':float(cc[0]),'winding':[winding(x)for x in p]})
print('LOCAL_NEIGHBORS',json.dumps(windRows),flush=True)
def test(label,ids,new,convex):
 ids=sorted(set(map(int,ids)));old=E[ids];new=np.asarray(new,int);ob,oc=boundary(old);nb,nc=boundary(new)
 oldDet=sum(abs(det(t))for t in old);newDet=sum(abs(det(t))for t in new)
 vv,cc=volcond(new);ov,oo=volcond(old)
 nodeExact=set(old.ravel())==set(new.ravel());boundaryExact=ob==nb and nc==0 and oc==0
 good=bool(convex and boundaryExact and nodeExact and oldDet==newDet and np.min(vv)>1e-12 and np.max(cc)<np.max(oo))
 row={'kind':label,'oldIndices':ids,'newTets':new.tolist(),'convexStrict':convex,'boundaryExact':boundaryExact,'nodeSetExact':nodeExact,'exactVolumeSame':oldDet==newDet,'oldMinVolume':float(ov.min()),'newMinVolume':float(vv.min()),'oldMaxCondition':float(oo.max()),'newMaxCondition':float(cc.max()),'candidate':good}
 if good:
  mask=np.ones(len(E),bool);mask[ids]=False;allT=np.vstack([E[mask],new]);ab,ac=boundary(allT);row.update({'fullBoundaryExact':ab==origBoundary,'fullNonmanifold':ac,'allFixedUsed':bool(np.isin(pins,np.unique(allT)).all()),'allSourceUsed':bool(np.isin(src,np.unique(allT)).all())})
  good=bool(ab==origBoundary and ac==0 and row['allFixedUsed']and row['allSourceUsed'])
  row['candidate']=good
  if good:
   newvol,newcond=volcond(allT);row.update({'minimumRestVolume':float(newvol.min()),'countTooSmall':int((newvol<=1e-12).sum()),'conditionAbove1e4':int((newcond>1e4).sum())})
   f=O/(label+'.npz');np.savez_compressed(f,nodesMm=W,elements=allT,sourceVertexIndices=src,originalFaces=F,region=reg,parentFace=par,originalPinIndices=pins);row['meshSha']=H(f.read_bytes())
 return row
rows=[]
for r in faceRows:
 shared=r['face'];nbs=r['neighbors']
 if len(nbs)!=2:continue
 j=next(i for i in nbs if i!=sliver);d0=next(i for i in E[sliver]if i not in shared);d1=next(i for i in E[j]if i not in shared)
 a,b,c=shared
 rows.append(test('2to3-'+str(j),[sliver,j],[[d0,d1,a,b],[d0,d1,b,c],[d0,d1,c,a]],inside_cross(shared,d0,d1)))
for d,e in itertools.combinations(E[sliver],2):
 ids=np.flatnonzero((E==d).any(1)&(E==e).any(1))
 if len(ids)!=3:continue
 rim=sorted(set(E[ids].ravel())-{d,e})
 if len(rim)!=3:continue
 a,b,c=rim
 rows.append(test('3to2-'+str(d)+'-'+str(e),ids,[[a,b,c,d],[a,b,c,e]],inside_cross(rim,d,e)))
print('LOCAL_FLIPS',json.dumps(rows),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'sliverIndex':sliver,'sourceNodes':sourceRows,'faces':faceRows,'neighbors':windRows,'candidates':rows,'releaseReady':False},indent=2))
