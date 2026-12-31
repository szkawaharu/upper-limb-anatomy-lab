"""Guide removal of four measured-neighbor posterior/anterior contacts,
from exact current child pair identities. Separating-axis soft objective,
independent exact contact ledger required. No owner reassignment."""
from pathlib import Path
import json,gzip,numpy as np,sys,hashlib
S=.00555;tag=sys.argv[1];P=Path('../grid1400')/(tag+'-parts');R=Path('/tmp/stock-neighbor0000');sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==134.5);H=lambda b:hashlib.sha256(b).hexdigest()
r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']=='v60DeltPost')
def read(p,t,h):b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
X=read(P/'v60DeltPost-source-mm.bin','<f8',r['sourceMmSHA']);Y=read(P/'v60DeltPost-decoded.bin','<f8',r['decodedSHA'])/S;F=read(P/'v60DeltPost-faces.bin','<u4',r['facesSHA'])
st=next(x for x in sr['source']if x['id']=='v60DeltAnt');a=read(R/pose['files']['v60DeltAnt']['name'],'<f4',pose['files']['v60DeltAnt']['sha']).astype(float)/S;fa=read(R/'reference'/st['files']['faces']['name'],'<u4',st['files']['faces']['sha'])
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
ledger=json.load(gzip.open(P/'v60DeltPost--v60DeltAnt-ledger.json.gz'));assert len(ledger['witnesses'])==4 and ledger['broad']['exactCandidates']==4
rows=[];w=[];acc={}
for q in ledger['witnesses']:
 i,j=q['childA'],q['childB'];gap,ax=sat(Y[F[i]],a[fa[j]]);assert gap<=0 and gap>-.001
 for k in F[i]:acc[int(k)]=acc.get(int(k),np.zeros(3))-ax*.008
 w.append(dict(**q,gapMm=gap,axis=ax.tolist()))
for k,v in acc.items():rows.append(dict(muscle='v60DeltPost',source=X[k].tolist(),current=Y[k].tolist(),safeDelta=v.tolist(),safeAlpha=1.,visibilityWeight=1.,sourceVertex=k))
out=dict(scope=__doc__,kind='crease',candidate=tag,rows=rows,witnesses=w,releaseReady=False);Path('../grid0000/neighbor-four-contact-guide0000.json').write_text(json.dumps(out,indent=2));print(w,len(rows))
