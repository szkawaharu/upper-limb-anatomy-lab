"""Research independent intermediate 132-degree bone-aware free node
refinement; immutable original owners, existing material gates. This is
a local snapshot, never inserted into continuous motion without retest."""
from pathlib import Path
import sys,itertools
angle=int(sys.argv[1]);iters=int(sys.argv[2]);assert angle in [130,132]
sys.argv=[sys.argv[0],f'trap-intermediate-{angle}-1500',str(iters)]
s=Path('research/20261231-1400/trap-bone-tangent1400.py').read_text()
a=s.index("t=load('tr'");b=s.index("seed=sys.argv",a)
prefix="""D=Path('../grid1400');P=D/'trap';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();manifest=json.load(open(P/'trap-compare-manifest.json'));X=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(P/'trap-owner.u8','u1');assert H(X.tobytes())==manifest['sourceRestSHA'] and H(F.tobytes())==manifest['facesSHA'] and H(C.tobytes())==manifest['classesSHA']
q=Path('research/20261231-1000/component-grid1000.py').read_text();exec(q[q.index('def weights('):q.index('def locks(')]);exec(q[q.index('def tetra_edges('):q.index('def metrics(')]);g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J)
q=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(q[q.index('def met('):q.index('def proj(')]);ar=SimpleNamespace(met=met);nd=load('nd','research/20261231-1330/native-depth1330.py')
zz=np.load(D/(sys.argv[1]+'.npz'));ij,iw=weights(X,zz['lo'],zz['n'],float(zz['step']));oldY=np.einsum('ij,ijk->ik',iw,zz['field'][ij]);t=SimpleNamespace(Y=oldY,target=(oldY*S).astype('<f4'))
"""
s=s[:a]+prefix+s[b:]
s=s.replace("rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==135)", "rr=json.load(open('../grid1500/trap-intermediate1500.json'));rig=next(x['bones']for x in rr['rows']if x['angle']==angle)")
s=s.replace("time.time()-ts>350","time.time()-ts>140")
exec(compile(s,'intermediate-boneguard','exec'))
