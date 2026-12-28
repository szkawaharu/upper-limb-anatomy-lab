"""Exact original source-rest and posed fixed-face feasibility for ISP vs actual posterior deltoid."""
import numpy as np,json,hashlib
from pathlib import Path as P
D=P('recovery1229-0730');O=P('recovery1229-0800');S=P('recovery1229-0430/p53');s=.00555
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
q=np.load(D/'infraspinatus-source.npz');V=q['source'];F=q['faces'];m=np.load(D/'infraspinatus-bindings.npz');o=m['origin'];i=m['insertion'];pin=o|i;Y=np.fromfile(D/'0-infraspinatus-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
q=json.load(open(O/'coupled/receipt.json'));raw=(O/'coupled/infraspinatus-coupled-0.f32').read_bytes();assert H(raw)==q['sourceSurfaces']['infraspinatus']['sha256'];C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(Y[pin],C[pin])
r=json.load(open(S/'receipt.json'));a=next(x for x in next(z for z in r['source']if z['elev']==0)['rows']if x['id']=='v60DeltPost')
def b(k):
 p=a[k];b=(S/p['file']).read_bytes();assert H(b)==p['sha'];return b
B0=np.frombuffer(b('rest'),'<f4').reshape(-1,3).astype(float)/s;B1=np.frombuffer(b('positions'),'<f4').reshape(-1,3).astype(float)/s;G=np.frombuffer(b('faces'),'<u4').reshape(-1,3);w=np.frombuffer(b('weights'),'<f4');bo=w==0;bi=w==1;bp=bo|bi
print('target',int(o.sum()),int(i.sum()),'neighbor',int(bo.sum()),int(bi.sum()))
h0,u0,_=enumerate_pairs(V[F],B0[G]);h1,u1,_=enumerate_pairs(Y[F],B1[G]);h2,u2,_=enumerate_pairs(C[F],B1[G])
def group(h):
 ij=np.asarray(sorted(h),int).reshape(-1,2);aa=F[ij[:,0]];bb=G[ij[:,1]];T=pin[aa].sum(1);N=bp[bb].sum(1)
 res={'pairs':len(ij),'targetPinnedVertexCount':np.bincount(T,minlength=4).tolist(),'neighborPinnedVertexCount':np.bincount(N,minlength=4).tolist(),'bothAllFixed':int(((T==3)&(N==3)).sum()),'bothOrigin':int((o[aa].all(1)&bo[bb].all(1)).sum()),'bothInsertion':int((i[aa].all(1)&bi[bb].all(1)).sum()),'targetOriginNeighborInsertion':int((o[aa].all(1)&bi[bb].all(1)).sum()),'targetInsertionNeighborOrigin':int((i[aa].all(1)&bo[bb].all(1)).sum()),'allFixedPairIds':ij[(T==3)&(N==3)].tolist()}
 return res
rows={k:group(h)for k,h in [('rest',h0),('DQS',h1),('coupled',h2),('newDQS',h1-h0),('newCoupled',h2-h0)]}
print(json.dumps({k:{l:v for l,v in z.items()if l!='allFixedPairIds'}for k,z in rows.items()}),flush=True)
(O/'infra-fixed-post-proof.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'unresolved':[len(u0),len(u1),len(u2)],'releaseReady':False},indent=2))
