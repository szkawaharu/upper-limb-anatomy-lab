"""Fresh independent coarse serratus source initializer prolongated exactly
onto the established local H3 partition. Fixed coarse/fine boundary nodes
retain their exact dyadic values; all inherited static raw proxy points
unchanged. This is a mathematical initializer, not a rejected fitted field
as source and not an accepted pose."""
from pathlib import Path
from fractions import Fraction as Q
import itertools,numpy as np,json,hashlib
G=Path('../grid1900');P=Path('../grid1830/serratus');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
z=np.load(G/'serratus-fresh1351900-h12.npz');r=json.load(open(G/'serratus-fresh1351900-h12.json'));assert H(z['field'].tobytes())==r['fieldSHA']and r['final']['badTets']==r['final']['monoBad']==0
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
lo=np.array([72.,264.,24.]);hi=np.array([108.,300.,60.]);h=3.;n=((hi-lo)/h).astype(int)+1;coord=np.indices(tuple(n)).reshape(3,-1).T;node=coord*h+lo;j,w=weights(node,z['lo'],z['n'],12.);iw=np.rint(w*4).astype(int);assert np.array_equal(iw,w*4)
A=[[Q(float(x))for x in v]for v in z['field']];exact=[[sum(Q(int(iw[i,k]),4)*A[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];Y=np.array([[float(v)for v in a]for a in exact])
proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);raw=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);src=np.c_[-(raw[:,0]+14),1.7/float(S)+raw[:,2]-1341,raw[:,1]+72+.08/float(S)];inside=((src>=lo)&(src<=hi)).all(1);ip=np.flatnonzero(proxy&inside);jp,wp=weights(src[ip],lo,n,h)
bd=np.flatnonzero(((coord==0)|(coord==n-1)).any(1));fixed=np.union1d(bd,np.unique(jp.ravel()));free=np.setdiff1d(np.arange(len(node)),fixed)
def canon(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
def shape(p):
 u=[(p[k]-Q(float(lo[k])))/3 for k in range(3)];cell=[min(int(n[k])-2,int(v//1))for k,v in enumerate(u)];v=[u[k]-cell[k]for k in range(3)];o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]];nodes=[cell.copy()]
 for a in o:
  t=nodes[-1].copy();t[a]+=1;nodes.append(t)
 ids=[np.ravel_multi_index(tuple(t),tuple(n))for t in nodes];assert min(w)>=0 and sum(w)==1
 return ids,w
for i in ip:
 p=canon(raw[i]);jj,ww=shape(p);assert all(v in fixed for v,k in zip(jj,ww)if k);dest=tuple(sum(ww[k]*exact[jj[k]][c]for k in range(4))for c in range(3));assert dest==p,(i,dest,p)
# Prove all fine tetrahedra lie in one coarse Freudenthal tetra by integer
# coordinates at subdivision ratio four. Boundary interpolation is exactly
# unchanged (not merely matching rounded Float32 positions).
cell0=np.indices(tuple(n-1)).reshape(3,-1).T;T=[]
for o in itertools.permutations(range(3)):
 v=np.repeat(cell0[:,None,:],4,axis=1)
 for k in range(3):v[:,k+1:,:]+=np.eye(3,dtype=int)[o[k]]
 T.append(v)
T=np.concatenate(T);shift=np.rint((lo-z['lo'])/h).astype(int);assert np.array_equal(z['lo']+h*shift,lo);T=T+shift;co=T.sum(1)//16;u=T-4*co[:,None,:];assert (u>=0).all()and(u<=4).all();o=np.argsort(-u.sum(1),axis=1,kind='stable');q=np.take_along_axis(u,o[:,None,:],axis=2);assert (q[:,:,:-1]>=q[:,:,1:]).all()
den=max(v.denominator for a in exact for v in a);assert all(den%v.denominator==0 for a in exact for v in a)
name='serratus-localh3-fresh1900';I=[[int(v*den)for v in a]for a in exact];p=G/(name+'-integers.json');p.write_text(json.dumps(dict(den=den,I=I),separators=(',',':')));np.savez_compressed(G/(name+'-meta.npz'),lo=lo,n=n,step=h,field=Y,base=Y,fixed=fixed,free=free,referenceRotation=np.eye(3));q=dict(scope=__doc__,coarseFieldSHA=H(z['field'].tobytes()),fineFieldSHA=H(Y.tobytes()),integerFieldSHA=H(p.read_bytes()),patchLo=lo.tolist(),patchHi=hi.tolist(),nodes=len(node),boundaryNodes=len(bd),fixedNodes=len(fixed),freeNodes=len(free),staticRawInPatch=len(ip),allStaticRaw=len(np.flatnonzero(proxy)),exactStaticPointsInPatch=True,allFineTetsNestedExact=len(T),releaseReady=False);(G/(name+'.json')).write_text(json.dumps(q,indent=2));print(q)
