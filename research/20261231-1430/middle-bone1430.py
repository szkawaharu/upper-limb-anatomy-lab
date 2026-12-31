"""Independent whole-body original-source point-depth checks at measured
60 for separate middle-trap variants. Original stock raw lift is only
a guide reference, not clinical or actual frame proof."""
from pathlib import Path
s=Path('research/20261231-1430/bone-common-subset1430.py').read_text()
a=s.index("tag=sys.argv[1]");b=s.index("atlas=json.load(",a)
s=s[:a]+'''
a=60;k='v59TrapMiddle';sr=json.load(open(R/'receipt.json'));p=next(x for x in sr['poses']if x['angle']==a);rig=p['meta']['bones'];r=next(x for x in sr['source']if x['id']==k);f=r['files'];raw=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=np.fromfile(P/f'{k}-parent.bin','<u4');c=np.fromfile(R/'reference'/f['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;v=np.fromfile(R/p['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f['weights']['name'],'<f4');base=raw+v[par]-c[par];b=rig['scapula'];rot=Rotation.from_quat(b['q']);base[w[par]==1]=rot.apply(raw[w[par]==1]-np.array(b['rest'])/S)+np.array(b['p'])/S
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.concatenate([x,x[E].mean(1),x[F].mean(1)]);X0=sample(raw);Y={'priorGuide':sample(base)}
for mode in sys.argv[1:]:
 z=np.load(D/(mode+'.npz'));j,w0=g.weights(X0,z['lo'],z['n'],float(z['step']));Y[mode]=np.einsum('ij,ijk->ik',w0,z['field'][j])
ids=[k];sizes=[len(X0)];start=[0,len(X0)];N=len(X0);tag='middle-60-1430';Z=z
'''+s[b:]
s=s.replace("summary[k]['common']['bad']","{m:summary[k][m]['bad']for m in Y}").replace("D/(tag+'-bone1430.json')","D/'middle-bone60-1430.json'")
exec(compile(s,'middle-bone-depth','exec'))
