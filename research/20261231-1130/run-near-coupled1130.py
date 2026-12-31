"""Controlled same-source test of source proximity coupling added to previous
active mixed objective. Initialize from independent material-confirmed local
charts, never from rejected global geometry. All release gates unchanged."""
from pathlib import Path
import sys
BASE=Path('research/20261231-1100/coupled-mixed-active1100.py')
v=BASE.read_text()
v=v.replace("tag=f'jointactive-{mode}-h{h7:g}-w{weight:g}'","cw=float(sys.argv[5]);tag=f'nearcoherent-{mode}-h{h7:g}-w{weight:g}-cw{cw:g}'")
assert "cw=float" in v
v=v.replace("bones=bm.DynamicBones(m)","bones=bm.DynamicBones(m)\nnear=load('near',Path('research/20261231-1130/near-source-coupling1130.py')).Coupling(m,Path('../grid1130/source-coupling1130.npz'))")
v=v.replace("return {'materialBad':","nearReport,_=near.measure(Y)\n return {'nearSource':nearReport,'materialBad':")
v=v.replace("+.2*gs)}","+.2*gs+cw*nearReport['weightedLoss'])}")
v=v.replace("for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective","_,ng=near.measure(Y,True)\n for c,ch in charts.items():\n  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective")
v=v.replace("+ch.h**2*g0)","+ch.h**2*g0+cw*ng[c])")
v=v.replace("'guide',round(q['visibleRMSmm'],3),","'guide',round(q['visibleRMSmm'],3),'near',round(q['nearSource']['RMSmm'],3),")
assert "cw*ng[c]" in v and "cw*nearReport" in v
exec(compile(v,str(BASE),'exec'))
