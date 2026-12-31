"""Independent full native body source-conforming child audit for mixed
group-local lattice charts. Exact original owner representations, seams,
all material-cell coverage, source parent identity and shape. Contact
and actual rendering are independent tests."""
from pathlib import Path
import sys,json,hashlib,numpy as np
D=Path('research/20261231-1000');R=Path('../grid1000');W=Path('../grid1100')
mode,h,phase,variant=sys.argv[1:5];suffix=sys.argv[5] if len(sys.argv)>5 else '';layout=sys.argv[6] if len(sys.argv)>6 else '';M=W/f'mixed{layout}-h{h}-p{phase}';out=W/f'{variant}{layout}-{mode}-h{h}-p{phase}-part';out.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
# new candidate local certificate and all unchanged groups
mf='selected90-component-material1000.json'if mode=='fixed'else 'guarded-selected90-material1000.json';ref=next(x for x in json.load(open(D/mf))['rows']if x['mode']==mode)
f=W/f'{variant}-g7-{mode}-h{h}-p{phase}{suffix}.npz';proof=f.with_name(f.stem+'-exact-material.json');a=np.load(f);p=json.load(open(proof));assert p['allPassed'] and H(a['field'].tobytes())==p['fieldSHA']
fields=[x for x in ref['fields']if x['group']!=7]+[{'group':7,'file':str(f.resolve()),'fileSHA':H(f.read_bytes()),'fieldSHA':H(a['field'].tobytes()),'materialReceipt':str(proof.resolve())}]
base=R/('combined90-fixed.f32'if mode=='fixed'else 'guarded-combined90-slide.f32');assert H(base.read_bytes())==ref['combinedPositionSHA'];combined=np.fromfile(base,'<f4').reshape(-1,3).copy();combined[a['sourceIndices']]=a['position'];combined.tofile(out/'combined.f32')
selection={'fields':fields,'combinedPositionSHA':H((out/'combined.f32').read_bytes())}
src=(D/'evaluate-partition1000.py').read_text()
src=src.replace("O=R/f'part90-{m}'","O=target")
src=src.replace("B=R/'partition16'","B=mixed")
src=src.replace("component-source-partition16-1000.json","mixed.json").replace("component-source-partition16-1000.npz","mixed.npz").replace("component-source-partition16-1000-exact.json.gz","mixed-exact.json.gz")
src=src.replace("chosen=next(q for q in json.load(open(D/'selected90-component-material1000.json'))['rows']if q['mode']==m)","chosen=selection")
src=src.replace("orig=(R/f'combined90-{m}.f32').read_bytes()","orig=(target/'combined.f32').read_bytes()")
# Independent coverage: per-group declared exact source tetra plane.
start=src.index("origin=np.array(p['origin']);");end=src.index("hi=Y.astype",start)
src=src[:start]+'''cells=tk[:,:3];orders=np.array(np.unravel_index(tk[:,3],(3,3,3))).T;assert np.all(np.sort(orders,axis=1)==np.arange(3))
nearCount=0
for is7 in [False,True]:
 sel=(facegroup==7)==is7;faceIDs=np.flatnonzero(sel);origin=np.array(p['group7Origin']if is7 else p['baseOrigin']);h=float(p['group7Step']if is7 else p['baseStep']);glob=(X-origin)/h;U=glob[F[sel]]-cells[sel,None,:];V=np.take_along_axis(U,orders[sel,None,:],2);mar=np.concatenate([U,1-U,V[:,:,:-1]-V[:,:,1:]],2);assert mar.min()>-2e-11
 near=np.any(mar<2e-11,axis=2);nearCount+=int(near.sum());qlo=tuple(Q.from_float(float(v))for v in origin);qh=Q.from_float(h)
 @lru_cache(None)
 def verify(i,k,o):
  v=coord(i);u=tuple((v[j]-qlo[j])/qh-k[j]for j in range(3));return all(0<=x<=1 for x in u) and u[o[0]]>=u[o[1]]>=u[o[2]]
 for j,i in zip(*np.nonzero(near)):
  fi=faceIDs[j];assert verify(int(F[fi,i]),tuple(map(int,cells[fi])),tuple(map(int,orders[fi]))),(fi,i)
 for c,q in fields.items():
  if (c==7)!=is7:continue
  assert float(q['h'])==h
  s=facegroup==c;offset=np.rint((origin-np.array(q['lo'],float))/h).astype(int);local=cells[s]+offset;assert (local>=0).all() and (local<np.array(q['n'])-1).all() and q['retained'][tuple(local.T)].all() and q['boundary'][tuple(local.T)].all()
'''+src[end:]
src=src.replace("int(near.sum())","nearCount") if False else src.replace("'nearBoundaryExactChecks':int(near.sum())","'nearBoundaryExactChecks':nearCount")
sys.argv=[sys.argv[0],mode];exec(compile(src,'mixed-exact-independent-evaluator','exec'),{'target':out,'mixed':M,'selection':selection})
