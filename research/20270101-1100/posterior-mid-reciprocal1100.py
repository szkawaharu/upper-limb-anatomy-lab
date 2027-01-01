"""Independent full sampled reciprocal signed-depth on same closed raw
mid/post charts; only posterior changes in the proximal patch."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
G=Path('../grid1100');tag=sys.argv[1];base='posterior-proximal-h3-base1030';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def load(t,k):
 p=G/(t+'-parts');q=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);b=(p/f'{k}-decoded.bin').read_bytes();assert H(b)==q['decodedSHA'];a=(p/f'{k}-faces.bin').read_bytes();assert H(a)==q['facesSHA'];return np.frombuffer(b,'<f8').reshape(-1,3)/S,np.frombuffer(a,'<u4').reshape(-1,3)
P,F=load(base,'v60DeltPost');Q,G0=load(tag,'v60DeltPost');M,T=load(base,'v60DeltMid');M1,T1=load(tag,'v60DeltMid');assert np.array_equal(F,G0)and np.array_equal(M,M1)and np.array_equal(T,T1)
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
def res(k,a,b,f,g):
 u=np.maximum(-a,0);v=np.maximum(-b,0);unc0=(f!=0)&(abs(a)>1e-6);unc1=(g!=0)&(abs(b)>1e-6)
 return dict(direction=k,samples=len(a),worsened=int((v>np.maximum(u,.005)+1e-6).sum()),newUncertain=int((unc1&~unc0).sum()),priorUncertain=int(unc0.sum()),beforeAdverse=int((u>.005).sum()),afterAdverse=int((v>.005).sum()))
moved=np.any(P!=Q,axis=1);I=np.flatnonzero(moved[F].any(1));a=samples(P,F[I]);b=samples(Q,F[I]);lo=np.minimum(a.min(0),b.min(0))-.25;hi=np.maximum(a.max(0),b.max(0))+.25
q=[];i=(((a>=M.min(0)-.25)&(a<=M.max(0)+.25)).all(1)|((b>=M.min(0)-.25)&(b<=M.max(0)+.25)).all(1))
if i.any():
 with nd.Mesh(M,T)as U:d0,_,_,f0,_=U.query(a[i],threads=3);d1,_,_,f1,_=U.query(b[i],threads=3)
 q.append(res('postToMid',d0,d1,f0,f1))
p=samples(M,T[((M[T].min(1)<=hi)&(M[T].max(1)>=lo)).all(1)]);p=p[((p>=lo)&(p<=hi)).all(1)]
if len(p):
 with nd.Mesh(P,F)as U: d0,_,_,f0,_=U.query(p,threads=3)
 with nd.Mesh(Q,F)as U:d1,_,_,f1,_=U.query(p,threads=3)
 q.append(res('midToPost',d0,d1,f0,f1))
out=dict(scope=__doc__,rows=q,allPassed=all(x['worsened']==x['newUncertain']==0 for x in q),releaseReady=False);(G/(tag+'-mid-reciprocal.json')).write_text(json.dumps(out,indent=2));print(out)
