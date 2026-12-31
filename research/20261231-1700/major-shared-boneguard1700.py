"""Bone-aware shared rhomboid-major / frozen middle source-support chart.
All exact middle surface-support nodes, true owner constraints, and H2
cube are hard frozen, but unused ambient nodes may change. Keep stock
rhomboid weight-derived motion as soft guide, no source reassignments.
Numerical local LP only; exact material, middle byte equality, bone
and mixed pair checks independently required."""
from pathlib import Path
import ast,itertools
s=Path('research/20261231-1400/trap-bone-tangent1400.py').read_text();a=s.index("t=load('tr'");b=s.index("seed=sys.argv[1]",a)
s=s[:a]+"""
D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;t=SimpleNamespace();nd=load('nd','research/20261231-1330/native-depth1330.py')
gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def weights('):gs.index('def locks(')]);exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')]);g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J)
gs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')]);ar=SimpleNamespace(met=met)
R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';k='v58RhomboidMajor';sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);p0=next(x for x in sr['poses']if x['angle']==105);rf=st['files'];X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/rf['weights']['name'],'<f4');assert not np.any((w==0)|(w==1));c=np.fromfile(R/'reference'/rf['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;v=np.fromfile(R/p0['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;C=np.zeros(len(X),bool);t.Y=X+v[parent]-c[parent];t.target=(t.Y*S).astype('<f4')
"""+s[b:]
s=s.replace("tag=seed+'-boneguard'","tag=seed+'-boneguard1700'").replace("np.sort(np.r_[z['pinTrunk'],z['pinClavicle']])","np.empty(0,int)").replace("if x['angle']==135)","if x['angle']==105)").replace("rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))","rr=json.load(open('/tmp/stock-component1000/receipt.json'))")
needle="E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);"
insert="""oldtag='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630';oldz=np.load(D/(oldtag+'.npz'));mid=np.fromfile(D/'middle-last-local-h2-1600-combined-adaptive1630-part/middle-source-mm.bin','<f8').reshape(-1,3);mj,mw=g.weights(mid,oldz['lo'],oldz['n'],4);lc=np.load('../grid1500/middle-last-local-h2-1600.npz');on=np.indices(tuple(oldz['n'])).reshape(3,-1).T*4+oldz['lo'];fix=np.unique(np.r_[mj.ravel(),oldz['pinScapula'],np.flatnonzero(((on>=lc['lo'])&(on<=lc['lo']+(lc['n']-1)*2)).all(1))]);fixed=z['oldChartNodes'][fix];assert len(fixed)==2589 and np.array_equal(Y[fixed],oldz['field'][fix]);print('frozen middle actual support',len(fixed),flush=True)
"""
s=s.replace(needle,insert+needle)
# Reuse exact witness separation proxy against stock neighbors.
p=Path('research/20261231-1600/middle-h4-mixed1600.py').read_text()
extra=next(ast.literal_eval(x.value)for x in ast.parse(p).body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name)and t.id=='extra'for t in x.targets))
start=extra.index("class Neighbor:");end=extra.index("'''",start);Ncode=extra[start:end]
Ncode=Ncode.replace("middle-source-mm","major-source-mm").replace("middle-faces","major-faces").replace("middle-parents","major-parents").replace("v59TrapMiddle--","v58RhomboidMajor--")
Ncode=Ncode.replace("neighbors=[Neighbor(k)for k in ['v58RhomboidMajor','v58Levator','v59TrapUpper','v59TrapLower']]","neighbors=[Neighbor(k)for k in ['v58RhomboidMinor','v58Serratus'] if json.load(gzip.open(D/(seed+'-parts')/('v58RhomboidMajor--'+k+'-ledger.json.gz')))['witnesses']]")
i=s.index('def metrics(Y,grad=False):');s=s[:i]+Ncode+s[i:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl","contacts=[]\n for neigh in neighbors:\n  if grad:r0,G=neigh.metric(Y,True);GG+=(4./12)*G\n  else:r0=neigh.metric(Y)\n  contacts.append(r0)\n contactLoss=sum(r0['proxyLoss']for r0 in contacts)\n loss=12*sum(x['loss']for x in rows)+.6*fl+4*contactLoss")
s=s.replace("'fitRMSMm':float(np.sqrt(fl/1000)),'loss':loss","'fitRMSMm':float(np.sqrt(fl/1000)),'contactProxy':contacts,'contactProxyLoss':contactLoss,'loss':loss")
# Conservative separating-axis guards for all non-common neighbors.
p=Path('research/20261231-1600/middle-near-guard1600.py').read_text()
guard=next(ast.literal_eval(x.value)for x in ast.parse(p).body if isinstance(x,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='guard'for t in x.targets))
start=guard.index('class NearGuard:');end=guard.index('"""',start);ng=guard[start:end]
ng=ng.replace("middle-source-mm","major-source-mm").replace("middle-faces","major-faces").replace("middle-parents","major-parents").replace("v59TrapMiddle--","v58RhomboidMajor--").replace("if k=='v59TrapMiddle':continue","if k in ['v58RhomboidMajor','v59TrapMiddle']:continue")
i=s.index('def extra(YY,trust,inequality,off):');s=s[:i]+ng+s[i:]
s=s.replace("return {'monoRows':nmono,'bonePointGuardRows':npoint}","return {'monoRows':nmono,'bonePointGuardRows':npoint,'nearMixed':nearGuard.constraints(YY[0],trust,inequality)}")
# Reuse local-LP variable map from validated middle guard, 300 nodes.
start=extra.index("s=s.replace(\"N=3*int(m.offset");end=extra.index("'''",start);local=extra[start:end];local=local.replace("[:300]","[:350]")
needle="exec(compile(s,'trap-bone-guard-tangent','exec'),tm.__dict__)";s=s.replace(needle,local)
s=s.replace("trust=.6","trust=.25").replace("time.time()-ts>350","time.time()-ts>330")
s=s.replace("and v['boneSeverity']<=q['boneSeverity']+1e-7:","and v['boneSeverity']<=q['boneSeverity']+1e-7 and v['contactProxyLoss']<=q['contactProxyLoss']+1e-7:")
s=s.replace("pinTrunk=z['pinTrunk'],pinClavicle=z['pinClavicle']","pinTrunk=fixed,pinScapula=np.empty(0,int),oldChartNodes=z['oldChartNodes']")
exec(compile(s,'major-shared-boneguard','exec'))
