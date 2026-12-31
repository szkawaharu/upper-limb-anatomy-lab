"""Existing-source depth reserve vs all 82 closed source bones for five
direct intervening poses. Ideal chart samples only, not triangulated
continuous contact proof, actual display, or clinical acceptance."""
from pathlib import Path
import sys
angle=int(sys.argv[1]);assert angle in [45,75,105,130,132]
s=Path('research/20261231-1400/trap-bone-audit1400.py').read_text()
s=s.replace("t=load('t','research/20261231-1400/trap-grid-screen1400.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;X=t.X;F=t.F;C=t.C;S=t.S;D=t.D;H=t.H;ts=time.time()","nd=load('nd','research/20261231-1330/native-depth1330.py');D=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();manifest=json.load(open(D/'trap/trap-compare-manifest.json'));X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);assert H(X.tobytes())==manifest['sourceRestSHA'] and H(F.tobytes())==manifest['facesSHA'];q=Path('research/20261231-1000/component-grid1000.py').read_text();exec(q[q.index('def weights('):q.index('def locks(')])")
s=s.replace("old=sample(t.Y);N=len(X0);modes=sys.argv[1:];Y={'old':old};identity={'old':H(t.target.tobytes())}","N=len(X0);modes=['trap-intermediate-'+str(angle)+'-1500','trap-intermediate-'+str(angle)+'-1500-boneguard'];Y={};identity={}")
s=s.replace("g.weights(X0,z['lo'],z['n'],float(z['step']))","weights(X0,z['lo'],z['n'],float(z['step']))").replace(";assert np.max(np.abs(a[:len(X)]*S-z['position'].astype(float)))<5e-7","")
s=s.replace("r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in r['poses']if x['angle']==135)","r=json.load(open('../grid1500/trap-intermediate1500.json'));rig=next(x['bones']for x in r['rows']if x['angle']==angle)")
s=s.replace("'angle':135,'sourceSHA':t.r['sourceRestSHA']","'angle':angle,'sourceSHA':manifest['sourceRestSHA']").replace("D/'trap-bone-audit1400.json'","Path('../grid1500')/('intermediate-boneguard-audit-'+str(angle)+'-1500.json')")
exec(compile(s,'intermediate-bone','exec'))
