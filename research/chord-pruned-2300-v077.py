"""Research-only conservative chord diagnostics between exact retrieved 50,
52.5 and 55-degree native knots. Neither source nor candidate chord is the
actual skinned intermediate motion. Compare only these chords. No release."""
from pathlib import Path as P
src=P('recovery1228-2300/transport_native2300.py').read_text()
# Exact source/payload validation and narrow-phase routines, no old trials.
exec(compile(src[:src.index('out=dict(scope=__doc__')],'exact validated source setup','exec'))
from scipy.spatial.transform import Slerp
r=J(W/'pose-common-pruned2300.json');assert r['complete'] and r['allStaticRelativeNonworse'];ids=np.array(r['commonChangedIDs']);fids=np.flatnonzero(np.isin(F,ids).any(1));eids=np.flatnonzero(np.isin(E,ids).any(1));f=F[fids];e=E[eids];srcA=area(X,f);srcE=length(X,e)
def broad(a0,a1,b0,b1):
 lo=np.minimum(a0.min(1),a1.min(1));hi=np.maximum(a0.max(1),a1.max(1));lo2=np.minimum(b0.min(1),b1.min(1));hi2=np.maximum(b0.max(1),b1.max(1))
 p=np.ascontiguousarray(np.c_[lo,hi],dtype='<f8');q=np.ascontiguousarray(np.c_[lo2,hi2],dtype='<f8');raw=subprocess.run([str(exe)],input=struct.pack('<IId',len(p),len(q),EPS)+p.tobytes()+q.tobytes(),stdout=subprocess.PIPE,check=True).stdout
 return np.frombuffer(raw,dtype='<u4').reshape(-1,2).astype(int)
def pairs_union(*groups):return np.unique(np.concatenate(groups,axis=0),axis=0)
def uniq_self(pp):
 ij=np.c_[fids[pp[:,0]],pp[:,1]];keep=ij[:,0]!=ij[:,1];pp=pp[keep];ij=ij[keep];_,ix=np.unique(np.sort(ij,axis=1),axis=0,return_index=True);pp=pp[ix];ij=ij[ix];return pp,ij
def get(ang):
 pr=next(x for x in manifest['rows']if x['angle']==ang);rr=next(x for x in r['rows']if float(x['angle'])==ang);stock=next(x for x in P0['poses']if x['angle']==ang)
 old=C/pr['lat']['v'];new=W/rr['best']['file'];assert H(old)==pr['lat']['vSHA']and H(new)==rr['best']['fileSHA']
 A=np.fromfile(old,'<f4').reshape(-1,3);B=np.fromfile(new,'<f4').reshape(-1,3)
 assert np.array_equal(np.flatnonzero(np.any(A!=B,axis=1)),ids)and np.array_equal(A[fix],B[fix])
 others={}
 for sr in source['source']:
  k=sr['id']
  if k=='v59Lat':continue
  if k=='v59TrapUpper':
   v=C/pr['trap']['v'];ft=C/pr['trap']['f'];assert H(v)==pr['trap']['vSHA']and H(ft)==pr['trap']['fSHA']
  else:
   v=W0/'stock-poses'/stock['files'][k]['name'];ft=srcdir/sr['files']['faces']['name'];assert H(v)==stock['files'][k]['sha']and H(ft)==sr['files']['faces']['sha']
  others[k]=np.fromfile(v,'<f4').reshape(-1,3).astype(float)[np.fromfile(ft,'<u4').reshape(-1,3)]/s
 return A.astype(float)/s,B.astype(float)/s,others
def certset(A0,A1,B0,B1,pp):
 fail=set()
 for q in range(0,len(pp),2048):
  ij=pp[q:q+2048];i,j=ij.T;bad,_=cert(A0[i],A1[i],B0[j],B1[j],max_depth=5);fail|={tuple(v)for v in ij[list(bad)].tolist()}
 return fail
out=dict(scope=__doc__,ids=ids.tolist(),fixed=len(fix),affectedFaces=len(fids),affectedEdges=len(eids),segments=[],releaseReady=False)
def save():(W/'chord-pruned2300.json').write_text(json.dumps(out,indent=2))
for aa,bb in [(50,52.5),(52.5,55)]:
 Y0,V0,O0=get(aa);Y1,V1,O1=get(bb)
 pp,ij=uniq_self(pairs_union(broad(Y0[f],Y1[f],Y0[F],Y1[F]),broad(V0[f],V1[f],V0[F],V1[F])))
 eq=F[ij[:,0],:,None]==F[ij[:,1],None,:];k=eq.sum((1,2));selfp=pp[k==0];sh={}
 for n in [1,2]:
  h=ij[k==n];S=[];A=[];B=[]
  for i,j in h:
   cc=np.intersect1d(F[i],F[j]);S.append(cc);A.append(np.setdiff1d(F[i],cc));B.append(np.setdiff1d(F[j],cc))
  sh[n]=(np.stack(S),np.stack(A),np.stack(B),h)
 op=[]
 for id in O0:
  p=pairs_union(broad(Y0[f],Y1[f],O0[id],O1[id]),broad(V0[f],V1[f],O0[id],O1[id]))
  op.append((id,p))
 def sharedscreen(a,b,depth):
  x=set()
  for n,(S,A,B,h)in sh.items():
   bad,_=shared(a,b,S,A,B,max_depth=depth);x|={tuple(h[i])for i in bad}
  return x
 def mix(a,b,t):return a+t*(b-a)
 # broad unions cover all endpoint triangles along each affine chord.
 seg=dict(start=aa,end=bb,stepDegrees=.03125,selfBroadPairs=len(selfp),sharedPairs={str(n):len(x[0])for n,x in sh.items()},opponentBroadPairs={id:len(p)for id,p in op},rows=[],intervals=[])
 out['segments'].append(seg);save();print('CHORD',aa,bb,len(selfp),sum(len(p)for _,p in op),flush=True)
 last=None
 for j in range(81):
  t=j/80;Y=mix(Y0,Y1,t);V=mix(V0,V1,t);O={k:mix(O0[k],O1[k],t)for k in O0}
  ar=area(V,f)/srcA;er=length(V,e)/srcE;ap=deviations(ar)-deviations(area(Y,f)/srcA);ep=deviations(er)-deviations(length(Y,e)/srcE);nn=normals(V,f);yn=normals(Y,f);cos=(nn*yn).sum(1)/(N(nn)*N(yn))
  a=screen(Y[f],Y[F],selfp);b=screen(V[f],V[F],selfp);sr=stat(a,b);shA=sharedscreen(Y,Y,0);shB=sharedscreen(V,V,0)
  mu={id:stat(screen(Y[f],O[id],p),screen(V[f],O[id],p))for id,p in op}
  row=dict(angle=aa+(bb-aa)*t,areaWorse=int((ap>1e-7).sum()),edgeWorse=int((ep>1e-7).sum()),maxAreaWorse=float(ap.max(initial=0)),maxEdgeWorse=float(ep.max(initial=0)),negativeOrientation=int((cos<=0).sum()),self=sr,sharedNewUnknown=len(shB-shA),mutualNew=sum(v['new']for v in mu.values()),mutualUnknownNew=sum(v['unknownNew']for v in mu.values()))
  seg['rows'].append(row)
  if last:
   lY,lV,lO=last
   A=certset(lY[f],Y[f],lY[F],Y[F],selfp);B=certset(lV[f],V[f],lV[F],V[F],selfp)
   A2=sharedscreen(lY,Y,5);B2=sharedscreen(lV,V,5)
   nov={}
   for id,p in op:
    aa0=certset(lY[f],Y[f],lO[id],O[id],p);bb0=certset(lV[f],V[f],lO[id],O[id],p);nov[id]=len(bb0-aa0)
   seg['intervals'].append(dict(angle=[row['angle']-.03125,row['angle']],newUnresolvedSelf=len(B-A),newUnresolvedShared=len(B2-A2),newUnresolvedMutual=sum(nov.values()),baselineUnresolvedSelf=len(A),candidateUnresolvedSelf=len(B)))
  last=(Y,V,O)
  if j%10==0:print('CHORD ROW',row['angle'],row['areaWorse'],row['edgeWorse'],sr['new'],row['sharedNewUnknown'],row['mutualNew'],flush=True);save()
 save()
out['complete']=True;save();print('DONE CHORD',flush=True)
