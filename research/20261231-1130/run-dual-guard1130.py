"""Matched fixed/guarded sliding comparison from fresh joint source homotopy
material-certified local math initializers. No accepted whole body; preserve
all previous gates and only the explicitly approved uncertain sliding rows.
Use retained-source coupling plus source-facing gap soft proposal."""
from pathlib import Path
import sys
BASE=Path('research/20261231-1100/coupled-mixed-active1100.py');v=BASE.read_text()
v=v.replace("tag=f'jointactive-{mode}-h{h7:g}-w{weight:g}'","cw=float(sys.argv[5]);ow=float(sys.argv[6]);tag=f'jointdualguard-{mode}-h{h7:g}-w{weight:g}-cw{cw:g}-ow{ow:g}'")
v=v.replace("name=f'cont-g{c}-{seedMode}-h{h:g}-p{pt}.npz'","assert h7==8;name=f'joint-hom-fixed-h8-c0.3-g{c}.npz'")
v=v.replace("bones=bm.DynamicBones(m)","bones=bm.DynamicBones(m)\nnear=load('ori',Path('research/20261231-1130/oriented-interface1130.py')).Oriented(m,Path('../grid1130/source-coupling-retained1130.npz'))")
v=v.replace("return {'materialBad':","nearReport,_=near.measure(Y);oriReport,_=near.direction(Y)\n return {'nearSource':nearReport,'orientedSource':oriReport,'materialBad':")
v=v.replace("+.2*gs)}","+.2*gs+cw*nearReport['weightedLoss']+ow*oriReport['weightedLoss'])}")
v=v.replace("for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective","_,ng=near.measure(Y,True);_,og=near.direction(Y,True)\n for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective")
v=v.replace("+ch.h**2*g0)","+ch.h**2*g0+cw*ng[c]+ow*og[c])")
v=v.replace("'guide',round(q['visibleRMSmm'],3),","'guide',round(q['visibleRMSmm'],3),'near',round(q['nearSource']['RMSmm'],3),'reverse',q['orientedSource']['reversedFacingPairs'],")
v=v.replace("*sorted(O.glob('contact-planes1100-*.npz'))]","*sorted(O.glob('contact-planes1100-*.npz')),Path('../grid1130/bone-ledger-points1130.npz')]")
v=v.replace('bones=bm.DynamicBones(m)','bcode=(C/\'refresh-bone-planes1030.py\').read_text().replace("if update:m.pn=pn;m.pr=pr","if update:m.pn=pn;m.pr=pr\\n  self.lastDP=dp.copy()");exec(compile(bcode,\'depth-ledger\',\'exec\'),bm.__dict__)\nbones=bm.DynamicBones(m)\nbguard=load(\'bguard\',Path(\'research/20261231-1130/bone-point-guard1130.py\'));m.extraInequalities=bguard.make(m,bones)')
v=v.replace("exec(compile(ts,'mixed-local-material-LP','exec'),tm.__dict__)",'ts=ts.replace(\' A=coo_matrix((vu,(ru,cu))\',\' extra=m.extraInequalities(Y,trust,inequality,off)\\n A=coo_matrix((vu,(ru,cu))\').replace("meta={\'success\':bool(r.success)","meta={\'bonePointGuard\':extra,\'success\':bool(r.success)")\nexec(compile(ts,\'mixed-local-material-LP\',\'exec\'),tm.__dict__)')
v=v.replace('bones.refresh(Y,True);gap,d,i0,i1','bones.refresh(Y,True);prevDepth=bones.lastDP.copy();gap,d,i0,i1')
v=v.replace("if good(q)and q['objective']<old['objective']-1e-7:ok=True;break","if good(q)and not ((prevDepth<=.02)&(bones.lastDP>.02)).any()and q['objective']<old['objective']-1e-7:ok=True;break")
v=v.replace('trust=.4;stable=0','trust=.2;stable=0')
v=v.replace('if ok:Y=trial;stable=0','if ok:Y=trial;stable=0;trust=max(.02,min(.3,trust*max(.35,min(1.2,alpha*2))))')
assert "prevDepth=bones.lastDP.copy()" in v and "bone-ledger-points1130" in v
INSERT="""def pointInfo():
 info=[None]*len(W0)
 for c,(s,j,w,t,pj,pw) in m.maps.items():
  for k,u in enumerate(s):info[int(u)]=(c,j[k],w[k])
 assert all(x is not None for x in info)
 return info
cg=load('cg',Path('research/20261231-1130/known-contact-guard1130.py'))
boneExtra=m.extraInequalities;interExtra=cg.make(m,pointInfo,choose,positions,lambda:pair)
def combinedExtra(Y,trust,inequality,off):
 return {'bone':boneExtra(Y,trust,inequality,off),'intergroup':interExtra(Y,trust,inequality,off)}
m.extraInequalities=combinedExtra
def guardedStep(old,new,axis):
 A=np.einsum('ijkd,id->ijk',positions(old)[pair],axis);B=np.einsum('ijkd,id->ijk',positions(new)[pair],axis)
 sa=A[:,1].min(1)-A[:,0].max(1);sb=B[:,1].min(1)-B[:,0].max(1)
 k=sa>1e-6;return bool((sb[k]>0).all())
"""
v=v.replace("def constraints(Y,axis):",INSERT+"def constraints(Y,axis):")
v=v.replace("and q['objective']<old['objective']-1e-7:ok=True;break","and guardedStep(Y,trial,axis)and q['objective']<old['objective']-1e-7:ok=True;break")
v=v.replace("if delta is None:history.append({'iteration':it,'lp':lp,'alpha':0,**old});break", """if delta is None:
  history.append({'iteration':it,'lp':lp,'alpha':0,**old});trust*=.5
  print(mode,'LP direction unavailable; shrinking trust to',trust,flush=True)
  if trust<.018:break
  continue""")
assert 'guardedStep(Y,trial,axis)' in v and 'm.extraInequalities=combinedExtra' in v
assert 'ow*og[c]' in v and 'ow*oriReport' in v and 'joint-hom-fixed-h8-c0.3-g' in v
exec(compile(v,str(BASE),'exec'))
