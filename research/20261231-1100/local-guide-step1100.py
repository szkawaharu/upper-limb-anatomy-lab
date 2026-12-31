"""Group7-only constrained trust step using actual screen-linked source
guide and dynamic same-bone source point witnesses. Start from the newly
independently certified FIXED local chart at 90 (not an accepted whole body).
For slide, drop only 8 approved uncertain pin rows, retain patch and signed
reserve and require genuine relative movement measured separately. All
other source geometry unchanged. Contact and actual contour not inferred.
"""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,sys,json,importlib.util,time,os
P=Path('research/20261231-1000');C=Path('research/20261231-1030');O=Path('../grid1100')
def load(n,path):
 s=importlib.util.spec_from_file_location(n,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat',P/'component-material1000.py');p=mat.p;g=p.g
tm=load('tan',C/'tangent-step1030.py');vg=load('vg',C/'visible-guide-objective1030.py');sg=load('sg',C/'sliding-coupled-patch1030.py');bm=load('bm',C/'refresh-bone-planes1030.py')
def run(mode,h,phase,steps,wbone,trust):
 t0=time.time();c=7;extra=os.environ.get('EXTRA_1100_WITNESSES','0')=='1';tag=f'{"local2" if extra else "local"}-g7-{mode}-h{h:g}-p{"".join(map(str,phase))}-b{wbone:g}'
 seed=O/f'cont-g7-fixed-h{h:g}-p{"".join(map(str,phase))}.npz';a=np.load(seed);q0=json.load(open(seed.with_name(seed.stem+'-exact-material.json')));assert q0['allPassed']and q0['fieldSHA']==g.H(a['field'].tobytes())
 lo,n,node,ix,pin,po,sp,V,d,info=p.constraint(c,mode,h,phase,90);assert info['targetResidualMm']<5e-8
 assert np.array_equal(lo,a['lo']) and np.array_equal(n,a['n'])and np.array_equal(ix,a['sourceIndices'])
 N=len(node);occ=a['retained'];boundary=a['boundary'];allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(boundary.ravel(),6)[active];ia,ib=allia[active],allib[active]
 ch=SimpleNamespace(c=c,lo=lo,n=n,ia=ia,ib=ib,surf=surf,V=V,support=sp,N=N)
 def scatter(j,w,gg):
  val=(w[:,:,None]*gg[:,None,:]).reshape(-1,3)
  return np.stack([np.bincount(j.ravel(),weights=val[:,k],minlength=N)for k in range(3)],1)
 ch.scatter=scatter
 def project(Y):
  y=Y.copy();y[sp]+=V.T@(d-V@y[sp]);return y
 def gp(G):
  G=G.copy();G[sp]-=V.T@(V@G[sp]);return G
 m=SimpleNamespace(mode=mode,g=g,h=h,charts={7:ch},offset=np.array([0,N]),flatten=lambda x:x[7].ravel())
 guide=vg.VisibleGuide(m,ch);assert guide.count>0
 os.environ['SLIDE_RESERVE_TIGHTEN']='.005';guard=sg.Guard(m,c,ch,20)if mode=='slide'else None
 guards={7:guard} if guard else {}
 # Prior exact point-witness indices only; never stale contact direction.
 R=Path('../grid1000');rows=[np.load(R/f'contact-planes90-{mode}.npz'),np.load(R/f'extra-contact-planes1030-{mode}.npz')]
 if extra:rows.extend(np.load(f)for f in sorted(O.glob('contact-planes1100-*.npz')))
 z=np.concatenate([np.rec.fromarrays([x['indices'],x['bone']],names='idx,bone') for x in rows]);z=np.unique(z[g.grp[z['idx']]==c]);m.planes={'bone':z['bone']};m.pi=z['idx'];m.pn=np.zeros((len(z),3));m.pr=np.zeros(len(z));j,w=g.weights(g.X[m.pi],lo,n,h);m.maps={c:(None,None,None,np.arange(len(z)),j,w)};bones=bm.DynamicBones(m)
 # Restrict arbitrary zero-objective LP choices to retained material nodes.
 activeNodes=np.zeros(N,bool);activeNodes[ia.ravel()]=True;activeNodes[ib.ravel()]=True;activeNodes[sp]=True
 # Source nodes outside the retained material are irrelevant to all shape
 # tests and are held in place to avoid spurious changes.
 tmSrc=(C/'tangent-step1030.py').read_text().replace("bounds=(-trust,trust)","bounds=[(-trust,trust) if v else (0.,0.) for v in np.repeat(m.activeNodes,3)]")
 exec(compile(tmSrc,'local-active-node-LP','exec'),tm.__dict__);m.activeNodes=activeNodes
 def met(Y):
  a=mat.metrics(g.J(Y,ia,ib,h),surf);b=guard.measure(Y)if guard else {'patchGapCount':0,'signedDepthCount':0,'severity':0.}
  v=guide.measure(Y);d1=bones.refresh({7:Y},False)
  return {**a,**b,**d1,'visibleGuideRMSmm':v['rmsMm'],'visibleGuideSquared':v['squared'],'objective':v['squared']+wbone*d1['actualWitnessDepthSeverity']}
 def good(q):return not(q['badTets'] or q['patchGapCount']or q['signedDepthCount'])
 Y=project(a['field']);old=met(Y);assert good(old),old;history=[{'iteration':0,**old}];best=Y.copy();bestq=old
 oldSlide=np.einsum('ij,ijk->ik',guard.pw,Y[guard.pj])if guard else None
 stable=0
 for i in range(1,steps+1):
  old=met(Y);bones.refresh({7:Y},True)
  _,G=guide.objective(Y,1.);P0=bones.points({7:Y});gap=np.maximum(m.pr-np.einsum('ij,ij->i',m.pn,P0),0)
  G+=scatter(j,w,-2*wbone*gap[:,None]*m.pn/(h*h))
  G=gp(G);d0,lp=tm.lp_direction(m,{7:Y},{7:G},guards,trust=trust,interior=.0005)
  if d0 is None:history.append({'iteration':i,'lp':lp,'alpha':0.,**old});break
  delta=d0.reshape(N,3);alpha=1.;ok=False
  for _ in range(14):
   trial=project(Y+alpha*delta);q=met(trial)
   if good(q) and q['objective']<old['objective']-1e-7:ok=True;break
   alpha/=2
  if ok:Y=trial;best=Y.copy();bestq=q;stable=0
  else:alpha=0.;q=old;stable+=1;trust*=.5
  history.append({'iteration':i,'lp':lp,'alpha':alpha,**q})
  if i%3==0 or not ok:print(mode,h,'i',i,'alpha',alpha,'guide',round(q['visibleGuideRMSmm'],3),'bone',q['actualWitnessDepthDeficits'],'max',round(q['actualWitnessMaxDepthReserveMm'],3),'sec',round(time.time()-t0,1),flush=True)
  if stable>=4:break
 j0,w0=g.weights(g.X[ix],lo,n,h);v=np.einsum('ij,ijk->ik',w0,best[j0]);pos=(v*g.S).astype('<f4');dest=g.X[pin].copy()
 for k in [1,2]:dest[po==k]=g.transform(g.X[pin[po==k]],k,g.rigs[90])
 assert np.array_equal(pos[np.searchsorted(ix,pin)],(dest*g.S).astype('<f4'))
 movement=None
 if guard:
  new=np.einsum('ij,ijk->ik',guard.pw,best[guard.pj]);v=np.linalg.norm(new-oldSlide,axis=1);movement={'points':len(v),'minMm':float(v.min()),'maxMm':float(v.max()),'medianMm':float(np.median(v)),'movedAbove0.1Mm':int((v>.1).sum())}
 fp=O/(tag+'.npz');np.savez_compressed(fp,lo=lo,n=n,step=h,field=best,sourceIndices=ix,position=pos,retained=occ,boundary=boundary)
 report={'scope':__doc__,'mode':mode,'h':h,'phase':phase,'boneWeight':wbone,'sourceSeedFieldSHA':q0['fieldSHA'],'pointWitnessCount':len(z),'activeNodes':int(activeNodes.sum()),'truePins':len(pin),'pinFloat32Exact':True,'initial':history[0],'best':bestq,'movementRelativeFixed':movement,'history':history,'fieldSHA':g.H(best.tobytes()),'positionSHA':g.H(pos.tobytes()),'seconds':time.time()-t0,'releaseReady':False};(O/(tag+'.json')).write_text(json.dumps(report,indent=2));print('DONE',tag,bestq,movement,flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),tuple(map(int,sys.argv[3])),int(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]))
