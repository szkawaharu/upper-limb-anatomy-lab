"""Static source-provenance sliding eventlock at p90 45 degrees.
Hypothetical release of unverified radial legacy zeros ONLY; no acceptance
as anatomical attachment revision. Revert affected points until relative
shape, three sampled bone guards and nonadjacent self contact do not worsen."""
from pathlib import Path as P
import numpy as np,json,hashlib,struct,subprocess,sys,types,vtk
O=P('recovery1227-2000/work');code=(O/'lat_sliding_source_study2000.py').read_text();exec(compile(code[:code.index('def run(')],'actual source sliding study baseline','exec'))
def metric(q):
 ar,er=ratios(q);af=(ar<.5)|(ar>2);ef=(er<.5)|(er>2);return ar,er,af,ef
def sample(q):
 changed=(q!=Q).any(1);ids=np.flatnonzero(changed);fi=np.flatnonzero(changed[F].any(1));pts=np.r_[q[ids],q[F[fi]].mean(1)];src=np.r_[X[ids],X[F[fi]].mean(1)];before=np.r_[Q[ids],Q[F[fi]].mean(1)];return changed,ids,fi,pts,src,before
def blockers(q):
 ar,er,af,ef=metric(q);badf=np.flatnonzero((df(ar)>df(ar0)+1e-5)|(af&~fa0));bade=np.flatnonzero((df(er)>df(er0)+1e-5)|(ef&~ea0));changed,ids,fi,p,src,before=sample(q);locks=[F[badf].ravel(),E[bade].ravel()];boneRows={}
 for k,b in bones.items():
  sr=np.maximum(-query(b,src),0);bd=np.maximum(-query(b,transform(before,k)),0)-sr;ad=np.maximum(-query(b,transform(p,k)),0)-sr;bad=np.flatnonzero(ad>np.maximum(.1,bd)+1e-6);v=bad[bad<len(ids)];fidx=bad[bad>=len(ids)]-len(ids);locks.extend([ids[v],F[fi[fidx]].ravel()]);boneRows[k]=dict(oldDeficit=float(np.maximum(bd-.1,0).sum()),newDeficit=float(np.maximum(ad-.1,0).sum()),new=int(((ad>.1)&(bd<=.1)).sum()),worse=len(bad))
 ix=np.unique(np.concatenate(locks));ix=ix[changed[ix]]
 return ix,dict(newArea=int((af&~fa0).sum()),newEdge=int((ef&~ea0).sum()),worseArea=len(badf),worseEdge=len(bade),areaBefore=int(fa0.sum()),areaAfter=int(af.sum()),edgeBefore=int(ea0.sum()),edgeAfter=int(ef.sum()),bone=boneRows)
src2=P('recovery2230/work/chest_cross_disjoint2230.py').read_text();exec(compile(src2[src2.index("mod=P("):src2.index('def envelope')]+src2[src2.index('def broad'):src2.index('def check')],'old independent SAT and broad','exec'))
def hits(q,cf):
 ij=broad(q,q,q,q,F[cf],F,np.zeros(len(q)),np.zeros(len(q)));ij[:,0]=cf[ij[:,0]];ij=np.unique(np.sort(ij,axis=1),axis=0);same=(F[ij[:,0],:,None]==F[ij[:,1],None,:]).any((1,2));ij=ij[~same]
 hit=set();unc=set()
 for k in range(0,len(ij),4096):
  z=ij[k:k+4096];a=q[F[z[:,0]]];b=q[F[z[:,1]]];bad,_=cert(a,a,b,b,max_depth=0)
  for i in bad:
   pair=tuple(map(int,z[i]));(hit if vtk.vtkTriangle.TrianglesIntersect(*a[i].tolist(),*b[i].tolist())else unc).add(pair)
 return hit,unc
row=J(O/'2000-lat-sliding-source-study.json')['rows'][-1];p=O/row['file'];assert H(p)==row['sha'];q=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(q[legacy&~uncertain],Q[legacy&~uncertain]);hist=[]
for rnd in range(5):
 for it in range(24):
  lock,stats=blockers(q);print('shape',rnd,it,len(lock),stats['worseArea'],stats['worseEdge'],sum(x['worse']for x in stats['bone'].values()),flush=True)
  if not len(lock):break
  q[lock]=Q[lock]
 changed=(q!=Q).any(1);cf=np.flatnonzero(changed[F].any(1));rb,ub=hits(Q,cf);ra,ua=hits(q,cf);new=ra-rb;uu=ua-ub
 k='scapula';b=bones[k];sr=np.maximum(-query(b,X[seeds]),0);before=np.maximum(-query(b,transform(Q[seeds],k)),0)-sr;after=np.maximum(-query(b,transform(q[seeds],k)),0)-sr
 st=dict(round=rnd,changed=int(changed.sum()),legacyMoved=int((changed&legacy).sum()),outsideLegacyExact=bool(np.array_equal(q[legacy&~uncertain],Q[legacy&~uncertain])),seedBeforeCount=int((before>.1).sum()),seedAfterCount=int((after>.1).sum()),seedBeforeDeficit=float(np.maximum(before-.1,0).sum()),seedAfterDeficit=float(np.maximum(after-.1,0).sum()),newSelf=len(new),newUnresolved=len(uu),oldSelf=len(rb),afterSelf=len(ra),shapeBone=stats)
 file=O/f'2000-lat-sliding-eventlock-{rnd}.f32';(q*s).astype('<f4').tofile(file);st['file']=file.name;st['sha']=H(file);hist.append(st);(O/'2000-lat-sliding-eventlock-result.json').write_text(json.dumps(dict(scope=__doc__,parent=row,rows=hist,releaseReady=False),indent=2));print('ROUND',st,flush=True)
 if not new and not uu and not len(lock):break
 if new or uu:
  ff=np.unique(np.array(list(new|uu),int));vix=np.unique(F[ff]);q[vix]=Q[vix]
print('COMPLETE',len(hist),flush=True)
