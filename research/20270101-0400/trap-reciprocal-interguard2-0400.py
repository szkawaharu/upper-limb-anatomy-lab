"""Measured135° reciprocal same-point depth comparison against exact
raw vs LOD target. Fixed query vertices/edges/centroids from each
displayed neighbor; both raw and LOD query surfaces for changed trap
neighbors. Guard is same-pose absolute extra overlap, not source
footprint or clinical validation."""
from pathlib import Path
import numpy as np,json,sys,hashlib,importlib.util,time
G=Path('../grid0300');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;ts=time.time();name=sys.argv[1];mid=sys.argv[2]if len(sys.argv)>2 else 'middle-lod-depth2-chart135-0300';specs={'upper':('trap','upper-contact-h3-bidirectional-b0130','upper-lod-depth2-chart135-0300'),'middle':('middle','middle-shoulder-gap-b0130-hybrid',mid),'lower':('lower','lower-visible-seam-a135-interguard2-0330','lower-lod-residual-interguard2-a135-0400')}
def read(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
def mesh(k,which):
 pfx,raw,lod=specs[k];P=D/((raw if which=='raw'else lod)+'-part');r=json.load(open(P/'receipt.json'));return read(P/(pfx+'-decoded.bin'),'<f8',r['decodedSHA'])/S,read(P/(pfx+'-faces.bin'),'<u4',r['facesSHA'])
V,F=mesh(name,'raw');W,J=mesh(name,'lod');lo=np.minimum(V.min(0),W.min(0))-.25;hi=np.maximum(V.max(0),W.max(0))+.25
p=Path('../grid0200/lower-actual-neighbors0200.json')if name=='lower'else Path('../grid0130/nine-B-'+name+'-neighbors0130.json');rn=json.load(open(p));neighbors=[r for r in rn['neighbors']if 135 in r['angles']]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def samp(A,AF):
 ids=np.flatnonzero(((A[AF].min(1)<=hi)&(A[AF].max(1)>=lo)).all(1))
 if not len(ids):return np.empty((0,3),float)
 I=np.unique(AF[ids]);E=np.unique(np.sort(AF[ids][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q=np.vstack([A[I],A[E].mean(1),A[AF[ids]].mean(1)]);return Q[((Q>=lo)&(Q<=hi)).all(1)]
rawParents=set();lodParents=set();rows=[];wits=[]
pfx,traw,tlod=specs[name];R0=D/(traw+'-part');R1=D/(tlod+'-part');q0=json.load(open(R0/'receipt.json'));q1=json.load(open(R1/'receipt.json'));P0=read(R0/(pfx+'-parents.bin'),'<u4',q0['parentSHA'],1).ravel();P1=read(R1/(pfx+'-parents.bin'),'<u4',q1['parentSHA'],1).ravel()
assert len(P0)==len(F) and len(P1)==len(J)
with nd.Mesh(V,F)as M0,nd.Mesh(W,J)as M1:
 for r in neighbors:
  k=r['muscle'];changed={'v59TrapUpper':'upper','v59TrapMiddle':'middle','v59TrapLower':'lower'}.get(k)
  entries=[]
  if changed:
   assert changed!=name
   for md in ['raw','lod']:entries.append((md,*mesh(changed,md)))
  else:
   f=r['files'];A=read(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S;AF=read(f['faces']['path'],'<u4',f['faces']['hash']);entries=[('actual',A,AF)]
  for md,A,AF in entries:
   Q=samp(A,AF);row=dict(neighbor=k,queryMode=md,points=len(Q),worsened=0,uncertain=0,newlyInside=0,beforeAdverse=0,afterAdverse=0,maxRawMm=0.,maxLodMm=0.,maxWorseningMm=0.)
   if len(Q):
    d0,ff0,_,f0,_=M0.query(Q,threads=4);d1,ff,bc,f1,_=M1.query(Q,threads=4);x=np.maximum(-d0,0);y=np.maximum(-d1,0);bad=y>np.maximum(x,.005)+1e-6;unc=((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6));row.update(worsened=int(bad.sum()),uncertain=int(unc.sum()),newlyInside=int(((y>.005)&(x<=.005)).sum()),beforeAdverse=int((x>.005).sum()),afterAdverse=int((y>.005).sum()),maxRawMm=float(x.max(initial=0)),maxLodMm=float(y.max(initial=0)),maxWorseningMm=float((y-np.maximum(x,.005)).max(initial=0)))
    rawParents.update(P0[ff0[bad|unc]].tolist());lodParents.update(P1[ff[bad|unc]].tolist())
    for i in np.flatnonzero(bad|unc)[:30]:wits.append(dict(neighbor=k,queryMode=md,pointMm=Q[i].tolist(),before=float(x[i]),after=float(y[i]),lodFace=int(ff[i]),bary=bc[i].tolist()))
   rows.append(row)
   if len(Q):print(row,flush=True)
q=dict(scope=__doc__,target=name,middleLOD=mid,rows=rows,totals={k:sum(r[k]for r in rows)for k in ['points','worsened','uncertain','newlyInside','beforeAdverse','afterAdverse']},witnesses=wits,rawNearestParents=sorted(rawParents),lodNearestParents=sorted(lodParents),releaseReady=False,seconds=time.time()-ts);(G/(f'trap-{name}-lod-reciprocal-interguard2-0400.json')).write_text(json.dumps(q,indent=2));print(q['totals'])
