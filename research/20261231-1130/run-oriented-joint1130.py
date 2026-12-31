"""Matched fixed/guarded sliding comparison from fresh joint source homotopy
material-certified local math initializers. No accepted whole body; preserve
all previous gates and only the explicitly approved uncertain sliding rows.
Use retained-source coupling plus source-facing gap soft proposal."""
from pathlib import Path
import sys
BASE=Path('research/20261231-1100/coupled-mixed-active1100.py');v=BASE.read_text()
v=v.replace("tag=f'jointactive-{mode}-h{h7:g}-w{weight:g}'","cw=float(sys.argv[5]);ow=float(sys.argv[6]);tag=f'jointnear-{mode}-h{h7:g}-w{weight:g}-cw{cw:g}-ow{ow:g}'")
v=v.replace("name=f'cont-g{c}-{seedMode}-h{h:g}-p{pt}.npz'","assert h7==8;name=f'joint-hom-fixed-h8-c0.3-g{c}.npz'")
v=v.replace("bones=bm.DynamicBones(m)","bones=bm.DynamicBones(m)\nnear=load('ori',Path('research/20261231-1130/oriented-interface1130.py')).Oriented(m,Path('../grid1130/source-coupling-retained1130.npz'))")
v=v.replace("return {'materialBad':","nearReport,_=near.measure(Y);oriReport,_=near.direction(Y)\n return {'nearSource':nearReport,'orientedSource':oriReport,'materialBad':")
v=v.replace("+.2*gs)}","+.2*gs+cw*nearReport['weightedLoss']+ow*oriReport['weightedLoss'])}")
v=v.replace("for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective","_,ng=near.measure(Y,True);_,og=near.direction(Y,True)\n for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective")
v=v.replace("+ch.h**2*g0)","+ch.h**2*g0+cw*ng[c]+ow*og[c])")
v=v.replace("'guide',round(q['visibleRMSmm'],3),","'guide',round(q['visibleRMSmm'],3),'near',round(q['nearSource']['RMSmm'],3),'reverse',q['orientedSource']['reversedFacingPairs'],")
assert 'ow*og[c]' in v and 'ow*oriReport' in v and 'joint-hom-fixed-h8-c0.3-g' in v
exec(compile(v,str(BASE),'exec'))
