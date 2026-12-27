"""Research-only source-provenance sliding study at p90 45 degrees.
Existing legacy radial-zero points have confirmed fixed-bone incompatibility,
but this does not establish anatomical freedom. Allow a local hypothetical
sliding corridor ONLY on legacy radial falloff with no nearby origin sample;
keep all other legacy fixed coordinates exact. No adoption."""
from pathlib import Path as P
import json,numpy as np
import p90_native_guard90
from transport_common1530 import *
from scipy.sparse import coo_matrix,diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import splu
O=P('recovery1227-2000/work');D=P('recovery1227-1930/work/dynamic-p90-raw-lat1930');j=J(D/'lat-45-state.json')
def arr(k,t,sh):
 p=D/j['files'][k]['name'];assert H(p)==j['files'][k]['SHA'];return np.fromfile(p,t).reshape(sh)
X=arr('rest','<f4',(-1,3)).astype(float)/s;Q=arr('positions','<f4',(-1,3)).astype(float)/s;F=arr('faces','<u4',(-1,3)).astype(int);w=arr('weights','<f4',(-1,));legacy=(w==0)|(w==1);n=len(w);assert np.array_equal(X[legacy],Q[legacy])
prov=np.fromfile(O/'lat-prov.provenance.u8','u1');dr=np.fromfile(O/'lat-prov.origin-sample-distance.f64','<f8');uncertain=legacy&(prov==1)&np.isinf(dr);raw=J(O/'2000-lat-raw-fixed-contact-witness.json');seeds=np.array(next(x for x in raw['rows']if x['angle']==45)['conflictIds']);assert np.all(uncertain[seeds])
E0=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);i,jj=E0.T;L0=N(X[i]-X[jj]);E=E0[L0>=.5];L=L0[L0>=.5];A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert np.all(A>0)
G=coo_matrix((np.r_[L0,L0],(np.r_[i,jj],np.r_[jj,i])),shape=(n,n)).tocsr();dist=dijkstra(G,directed=False,indices=seeds,min_only=True)
W=1/np.maximum(L0,.35)**2;G=coo_matrix((np.r_[W,W],(np.r_[i,jj],np.r_[jj,i])),shape=(n,n)).tocsr();deg=np.maximum(np.asarray(G.sum(1)).ravel(),1e-10);Lap=diags(deg)-G
R,P0,A0,_=poses(45*32,True);bones=a.bones
def query(b,p):
 d=N(np.maximum(np.maximum(b.lo-p,p-b.hi),0));m=np.flatnonzero(d==0)
 if len(m):d[m]=b.signed(p[m])
 return d
def transform(x,k):return R[k].inv().apply(x-P0[k])+A0[k]
def ratios(q):return N(np.cross(q[F[:,1]]-q[F[:,0]],q[F[:,2]]-q[F[:,0]]))/A,N(q[E[:,1]]-q[E[:,0]])/L
ar0,er0=ratios(Q);fa0=(ar0<.5)|(ar0>2);ea0=(er0<.5)|(er0>2);df=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
def run(radius,lam,cont,cap):
 allowed=(dist<radius)&(~legacy|uncertain);ids=np.flatnonzero(allowed);vf=np.full(n,-1,int);vf[ids]=np.arange(len(ids));assert allowed[seeds].all()
 affected=np.flatnonzero(allowed[F].any(1));Sidx=np.r_[np.c_[ids,ids,ids],F[affected]];Sb=np.r_[np.c_[np.ones(len(ids)),np.zeros((len(ids),2))],np.full((len(affected),3),1/3)]
 sp=lambda q:(q[Sidx]*Sb[:,:,None]).sum(1);src=sp(X);base=sp(Q);sr={k:np.maximum(-query(b,src),0)for k,b in bones.items()};old={k:np.maximum(-query(b,transform(base,k)),0)-sr[k]for k,b in bones.items()};vf0=vf[Sidx].ravel();keep=vf0>=0;B=coo_matrix((Sb.ravel()[keep],(np.repeat(np.arange(len(Sidx)),3)[keep],vf0[keep])),shape=(len(Sidx),len(ids))).tocsr();q=Q.copy();d0=deg[ids];sampleDeg=np.maximum(np.asarray(B@d0).ravel(),1e-8);crowd=np.maximum(np.asarray(B@(B.T@np.ones(len(Sidx)))).ravel(),1);baseA=Lap[ids][:,ids]+diags(lam*d0)
 def stats(q,it):
  q=(q*s).astype('<f4').astype(float)/s;assert np.array_equal(q[~allowed],Q[~allowed]);ar,er=ratios(q);af=(ar<.5)|(ar>2);ef=(er<.5)|(er>2);changed=(q!=Q).any(1);yy=sp(q);bd={}
  for k,b in bones.items():
   now=np.maximum(-query(b,transform(yy,k)),0)-sr[k];bd[k]=dict(oldDeficit=float(np.maximum(old[k]-.1,0).sum()),newDeficit=float(np.maximum(now-.1,0).sum()),oldBad=int((old[k]>.1).sum()),newBad=int((now>.1).sum()),newBeyond=int(((now>.1)&(old[k]<=.1)).sum()),worse=int((now>np.maximum(.1,old[k])+1e-6).sum()))
  k='scapula';b=bones[k];oldSeed=np.maximum(-query(b,transform(Q[seeds],k)),0)-np.maximum(-query(b,X[seeds]),0);newSeed=np.maximum(-query(b,transform(q[seeds],k)),0)-np.maximum(-query(b,X[seeds]),0)
  row=dict(radius=radius,lambdaFit=lam,contact=cont,cap=cap,it=it,allowed=len(ids),legacyAllowed=int((allowed&legacy).sum()),legacyMoved=int((changed&legacy).sum()),originalPinGatePassed=not(changed&legacy).any(),fixedOutsideExact=True,seedOldBad=int((oldSeed>.1).sum()),seedNewBad=int((newSeed>.1).sum()),seedOldDeficit=float(np.maximum(oldSeed-.1,0).sum()),seedNewDeficit=float(np.maximum(newSeed-.1,0).sum()),seedMaxNew=float(newSeed.max()),areaOld=int(fa0.sum()),areaNew=int(af.sum()),edgeOld=int(ea0.sum()),edgeNew=int(ef.sum()),newArea=int((af&~fa0).sum()),newEdge=int((ef&~ea0).sum()),worseArea=int((df(ar)>df(ar0)+1e-5).sum()),worseEdge=int((df(er)>df(er0)+1e-5).sum()),sampledBone=bd,maxMove=float(N(q-Q).max()))
  file=O/f'2000-lat-sliding-{radius}-{it}.f32';(q*s).astype('<f4').tofile(file);row['file']=file.name;row['sha']=H(file);return row
 rows=[]
 for it in range(10):
  yy=sp(q);C=coo_matrix((len(ids),len(ids))).tocsc();rhs=np.zeros((len(ids),3))
  for k,b in bones.items():
   p=transform(yy,k);sd=query(b,p)
   # Existing source depth allowed, not arbitrary displacement.
   # Scapula clear old and new contacts. Other bones only prevent worsening.
   bound=.075 if k=='scapula' else np.maximum(.075,old[k]);viol=-sd-sr[k]-bound
   sel=np.flatnonzero((viol>0)&(sampleDeg>1e-7))
   if not len(sel):continue
   gr=R[k].apply(b.grad(p[sel]));ll=N(gr);ok=ll>1e-12;sel=sel[ok];gr=gr[ok]/ll[ok,None];target=yy[sel]-base[sel]+gr*np.minimum(viol[sel]+.015,4)[:,None]
   vv=cont*sampleDeg[sel]/crowd[sel];bb=B[sel];C=C+bb.T@diags(vv)@bb;rhs+=bb.T@(vv[:,None]*target)
  d=splu((baseA+C).tocsc()).solve(rhs);mag=N(d);d*=np.minimum(1,cap/np.maximum(mag,1e-12))[:,None];target=Q[ids]+d;diff=target-q[ids];q[ids]+=diff*np.minimum(1,.65/np.maximum(N(diff),1e-12))[:,None]
  if it in [3,9]:
   z=stats(q,it);rows.append(z);print(radius,it,z['legacyMoved'],z['seedNewBad'],z['seedNewDeficit'],z['newArea'],z['newEdge'],z['worseArea'],z['worseEdge'],flush=True)
 return rows
out=[]
for r,l,c,cap in [(10,.25,10,4),(20,.12,15,5)]:
 out+=run(r,l,c,cap);(O/'2000-lat-sliding-source-study.json').write_text(json.dumps(dict(scope=__doc__,sourcePoseSHA=j['files']['positions']['SHA'],rawConflictCount=len(seeds),rows=out,releaseReady=False),indent=2))
print('COMPLETE',len(out),flush=True)
