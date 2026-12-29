"""Local paired volume overlap of actual three closed main materials, by convex tetra-pair
intersection, no mutation of the original source or pinned attachments.
Numerical clipping is a diagnostic; unresolved near-degenerate pairs are retained.
Only evaluate known positive tetra states, not a release or clinical certificate.
"""
from pathlib import Path as P
import json, numpy as np
from scipy.spatial import cKDTree,ConvexHull,QhullError
from itertools import combinations
from collections import Counter
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text()
exec(compile(src[:src.index('src=(R/')],'material source','exec'))
O=P('test-results/v077-three-volume-local1230');O.mkdir(parents=True,exist_ok=True)
ED=np.array(list(combinations(range(4),2)))
FACE=np.array(list(combinations(range(4),3)))
def norm(x):return np.linalg.norm(x,axis=-1)
def prep(T):
    E=np.stack([T[:,i]-T[:,0] for i in (1,2,3)],axis=2)
    v=np.linalg.det(E)/6
    assert (abs(v)>0).all()
    return {'T':T,'inv':np.linalg.inv(E),'v':v,'lo':T.min(1),'hi':T.max(1),'c':T.mean(1),'r':norm(T-T.mean(1)[:,None]).max(1)}
def bary(P,T,inv):
    x=np.einsum('ij,vj->vi',inv,P-T[0]);return np.c_[1-x.sum(1),x]
def sat(A,B):
    ea=A[:,ED[:,1]]-A[:,ED[:,0]];eb=B[:,ED[:,1]]-B[:,ED[:,0]]
    n1=np.cross(A[:,FACE[:,1]]-A[:,FACE[:,0]],A[:,FACE[:,2]]-A[:,FACE[:,0]])
    n2=np.cross(B[:,FACE[:,1]]-B[:,FACE[:,0]],B[:,FACE[:,2]]-B[:,FACE[:,0]])
    x=np.cross(ea[:,:,None],eb[:,None,:]).reshape(len(A),36,3)
    ax=np.concatenate([n1,n2,x],axis=1);l=norm(ax);ax/=np.maximum(l[:,:,None],1e-30)
    # Translate before projection to reduce cancellation. Original margin retained.
    return ax,l
def separation(A,B):
    ax,l=sat(A,B);o=A[:,0,None];p=np.einsum('nvi,nki->nkv',A-o,ax);q=np.einsum('nvi,nki->nkv',B-o,ax)
    g=np.maximum(p.min(2)-q.max(2),q.min(2)-p.max(2));g[l<1e-15]=-np.inf
    return g.max(1)>1e-7
def overlap(A,B,ia,ib,eps):
    # A vertices in B; B vertices in A; edges clipped directly by all four
    # barycentric inequalities. No artificial jitter or relaxed release margin.
    x=bary(A,B,ib);y=bary(B,A,ia);v=[*A[(x>=-eps).all(1)],*B[(y>=-eps).all(1)]]
    for T,w in [(A,x),(B,y)]:
      for i,j in ED:
        u=w[i];d=w[j]-u;lo=0.;hi=1.;ok=True
        for a,b in zip(u,d):
          if abs(b)<1e-25:
            if a<-eps:ok=False;break
          elif b>0:lo=max(lo,-a/b)
          else:hi=min(hi,-a/b)
        if ok and lo<=hi+1e-12 and hi>=0 and lo<=1:
          lo=np.clip(lo,0,1);hi=np.clip(hi,0,1)
          v.extend([T[i]+lo*(T[j]-T[i]),T[i]+hi*(T[j]-T[i])])
    if len(v)<4:return 0.,'lowerDimension'
    v=np.unique(np.array(v),axis=0);v-=v.mean(0)
    if len(v)<4 or np.linalg.matrix_rank(v,tol=1e-12)<3:return 0.,'lowerDimension'
    try:
      h=ConvexHull(v)
      cen=v[h.vertices].mean(0);p=v[h.simplices]-cen
      independent=np.abs(np.einsum('ij,ij->i',p[:,0],np.cross(p[:,1],p[:,2]))).sum()/6
      if abs(independent-h.volume)>max(1e-12,1e-7*h.volume):return float(h.volume),'hullDisagreement'
      return float(h.volume),'ok'
    except QhullError:return 0.,'unresolvedHull'
# analytic regression: identical, disjoint, half-scale nested, touching,
# permutation and operand reversal.
T=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,0,1]])
for B,e in [(T,1/6),(T+2,0),(T*.5,1/48),(T+np.array([1,0,0]),0),(T+np.array([.5,0,0]),1/48)]:
 for a,b in [(T,B),(B,T),(T[[1,3,0,2]],B[[3,1,0,2]])]:
  x=prep(a[None]);y=prep(b[None]);z,k=overlap(a,b,x['inv'][0],y['inv'][0],1e-12);assert abs(z-e)<1e-12,(z,k,e);assert k not in ('hullDisagreement','unresolvedHull')
print('VOLUME_FIXTURES',15,flush=True)
def integrate(X,Y):
    A=X['T'];B=Y['T'];groups=[];rad=Y['r'];keys=np.floor(np.log2(np.maximum(rad,1e-15))).astype(int)
    for key in np.unique(keys):
      ids=np.flatnonzero(keys==key);groups.append((ids,cKDTree(Y['c'][ids]),rad[ids].max()))
    n=0;ns=0;tot=0.;ref=0.;diff=0.;cnt=Counter();perA=np.zeros(len(A));perB=np.zeros(len(B));examples=[];pairs={}
    # Skip cells outside other full component AABB before local search.
    ar=np.flatnonzero(((X['hi']>=Y['lo'].min(0)-1e-7)&(X['lo']<=Y['hi'].max(0)+1e-7)).all(1))
    for st in range(0,len(ar),128):
      ii=ar[st:st+128];Is=[];Js=[]
      for ids,tree,rmax in groups:
       ls=tree.query_ball_point(X['c'][ii],X['r'][ii]+rmax+1e-7)
       Is.append(np.repeat(ii,[len(x) for x in ls]));Js.append(ids[np.concatenate([np.asarray(x,int) for x in ls])])
      i=np.concatenate(Is);j=np.concatenate(Js)
      ok=(norm(X['c'][i]-Y['c'][j])<=X['r'][i]+Y['r'][j]+1e-7)&((X['lo'][i]<=Y['hi'][j]+1e-7)&(Y['lo'][j]<=X['hi'][i]+1e-7)).all(1)
      i=i[ok];j=j[ok];n+=len(i)
      for k in range(0,len(i),1024):
        u=i[k:k+1024];v=j[k:k+1024];ok=~separation(A[u],B[v])
        for x,y in zip(u[ok],v[ok]):
          ns+=1;val,flag=overlap(A[x],B[y],X['inv'][x],Y['inv'][y],1e-12)
          alt,flag2=overlap(B[y],A[x],Y['inv'][y],X['inv'][x],1e-14)
          cnt[flag]+=1;cnt['alt:'+flag2]+=1
          diff+=abs(val-alt);tot+=val;ref+=alt;perA[x]+=val;perB[y]+=val
          if val>0:pairs[int(x),int(y)]=val
          if flag not in ('ok','lowerDimension') or flag2 not in ('ok','lowerDimension') or abs(val-alt)>1e-8:
            if len(examples)<100:examples.append([int(x),int(y),val,alt,flag,flag2])
      if st%2048==0:print('MATERIAL_OVERLAP_PROGRESS',st,len(ar),n,ns,tot,flush=True)
    return {'volumeMm3':tot,'reverseTighterMm3':ref,'sumAbsDifferenceMm3':diff,'aabbPairs':n,'satPairs':ns,'classification':dict(cnt),'sourceTetOverfilled':int((perA>np.abs(X['v'])+1e-8).sum()),'otherTetOverfilled':int((perB>np.abs(Y['v'])+1e-8).sum()),'examples':examples,'localPairs':pairs,'localA':perA,'localB':perB}
rows=[];baselines={}
for a in [0.,.000625,.0025]:
 if a:
  z=np.load(EARLY_DIR/f'diagnostic-a{a:g}.npz');assert np.array_equal(z['offset'],off)
  Ws={k:z['coordinatesMm'][off[i+3]:off[i+4]]for i,k in enumerate(names)}
 else:Ws={k:mats[k]['W']for k in names}
 data={k:prep(Ws[k][mats[k]['E']])for k in names}
 for k in names:
  q=data[k];base=prep(mats[k]['W'][mats[k]['E']]);assert (q['v']*base['v']>0).all()
  assert np.max(abs(q['v']/base['v']))<=2 and np.min(q['v']/base['v'])>=.5
 for i,x in enumerate(names):
  for y in names[i+1:]:
   r=integrate(data[x],data[y]);pairs=r.pop('localPairs');pa=r.pop('localA');pb=r.pop('localB');key=(x,y)
   ij=np.array(sorted(pairs),np.int64).reshape(-1,2);vv=np.array([pairs[tuple(z)]for z in ij],float)
   f=O/f'{x}-{y}-a{a:g}-pair-volumes.npz';np.savez_compressed(f,indices=ij,volumesMm3=vv,sourceTetVolumes=pa,otherTetVolumes=pb)
   r['file']=f.name;r['fileSHA']=H(f.read_bytes())
   if a==0:baselines[key]=(pairs,pa,pb)
   else:
    base,A0,B0=baselines[key];added={k:v for k,v in pairs.items() if k not in base};removed={k:v for k,v in base.items() if k not in pairs};common=set(base)&set(pairs)
    inc=np.array([pairs[k]-base[k]for k in common]);u=pa-A0;v=pb-B0
    def describe(v):
     return {'positive':int((v>0).sum()),'over1e-10':int((v>1e-10).sum()),'over1e-6':int((v>1e-6).sum()),'sumPositiveMm3':float(np.maximum(v,0).sum()),'maxMm3':float(max(v.max(),0.))}
    plus=np.array(list(added.values())+[0.]);minus=np.array(list(removed.values())+[0.])
    r['localComparison']={'newTetPair':describe(plus),'removedTetPair':describe(minus),'commonPairDifference':describe(np.r_[inc,0.]),'sourceTetNetIncrease':describe(u),'otherTetNetIncrease':describe(v),'topNewPairs':[{'pair':k,'mm3':val,'sourceCenterMm':data[x]['c'][k[0]].tolist(),'otherCenterMm':data[y]['c'][k[1]].tolist()}for k,val in sorted(added.items(),key=lambda kv:-kv[1])[:8]]}
   r.update({'a':a,'pair':[x,y],'positiveTetAndBand':True,'sourceVolumeMm3':float(abs(data[x]['v']).sum()),'otherVolumeMm3':float(abs(data[y]['v']).sum())});rows.append(r)
   print('MATERIAL_OVERLAP_RESULT',json.dumps(r),flush=True)
   (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
