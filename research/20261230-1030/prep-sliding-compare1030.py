"""Actual same-pose variant comparison; none is qualified for release."""
from pathlib import Path
import json,hashlib,numpy as np
R=Path('research');D=Path('/tmp/native-lat-field0200');O=Path('/tmp/baseline0700');out=Path('/tmp/sliding-compare1030');out.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(D/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(D/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
Lf=rd('faces').astype('<u4');L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
q=np.load(O/'serratus-native-repaired-870700.npz');G=q['faces'].astype('<u4');B=q['positionsF32'];n=len(L);orig=np.r_[L,B]
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');assert (owners==1).sum()==38
def expand(p,sha):
 assert H(p.read_bytes())==sha,(p,H(p.read_bytes()));a=np.load(p);z=orig.copy();z[a['index']]=a['position'];return z
baseP=R/'20261230-0900/material-pixel-guard-7-4-0900.npz';base=expand(baseP,'0e18cfeef7cff2f91ca9eec65c9201f2c69ba983b712ba88f5e92c258d6735ba')
p=Path('/tmp/variant1000/sliding-combined-first1000.npz');slide=expand(p,'013965159826434e3d6ffa15ffae067c3cf415cccc445f27127a1545e8aeb533')
candidates=[('fixed',base),('slide-free',slide)]
meta=R/'20261230-1030/compare-candidates1030.json'
if meta.exists():
 for r in json.load(open(meta))['candidates']:
  v=expand(Path('/tmp/variant1030')/r['file'],r['sha']);candidates.append((r['mode'],v))
for k,z in candidates:
 assert np.array_equal(z[pins[owners!=1]],base[pins[owners!=1]]) and np.array_equal(z[n:],base[n:])
tr=np.load('/tmp/native85-87-0630.npz');TB=tr['nodesWorldFloat32'];delta=np.load(R/'20261230-0630/lower-opt-delta0630.npz');assert str(delta['candidateSHA'])=='b8de2c44ad8c0093d676f69e1de60cef1dee1b6b808993cec551270362be3ead'
v=TB[:,delta['baseIndices']].copy();v.view('<u4')[:,np.searchsorted(delta['baseIndices'],delta['index'])]^=delta['xor'];assert [H(q.tobytes())for q in v]==list(delta['frameSHA']);trp=TB.copy();trp[:,delta['baseIndices']]=v;assert np.array_equal(trp[:,tr['classes']!=0],TB[:,tr['classes']!=0]);assert H(trp[-1].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c';trap=trp[-1];Tf=tr['sourceFaces'].astype('<u4')
rig=json.load(open(R/'20261230-0630/rig-native85-87.json'))['87'];rows=[]
for mode,V in candidates:
 for kind,v0,f0 in [('lat',V[:n],Lf),('serr',V[n:],G),('trap',trap,Tf)]:
  name=f'87-{mode}-{kind}.f32';fn=kind+'.u32';vb=v0.astype('<f4').tobytes();fb=f0.astype('<u4').tobytes();(out/name).write_bytes(vb);(out/fn).write_bytes(fb);rows.append({'angle':87,'mode':mode,'kind':kind,'v':name,'f':fn,'vSHA':H(vb),'fSHA':H(fb),'vertices':len(v0),'faces':len(f0)})
res={'scope':__doc__,'poses':{'87':{'angle':87,'bones':rig}},'modes':[k for k,_ in candidates],'rows':rows,'releaseReady':False};(out/'manifest.json').write_text(json.dumps(res,indent=2));print('verified',len(rows),'exact native payloads',flush=True)
