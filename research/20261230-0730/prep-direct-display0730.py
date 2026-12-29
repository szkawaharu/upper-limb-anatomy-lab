"""Pack exact research 87-degree arrays for diagnostic GPU comparison; the
input candidate is not qualified whole-body geometry. No product edit."""
import sys,json,hashlib,os,numpy as np
from pathlib import Path
R=Path('research');D=Path(os.environ.get('QA_CAND_DIR','../../work0730/results'));O=Path(os.environ.get('QA_BASE_DIR','../results'));P=Path('/tmp/native-lat-field0200')
out=Path('/tmp/direct-display0730');out.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));f=m['files']['faces'];fb=(P/f['file']).read_bytes();assert H(fb)==f['sha256'];F=np.frombuffer(fb,'<u4').reshape(-1,3)
L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes()).startswith('1d5b1a01')
q=np.load(O/'serratus-native-repaired-870700.npz');G=q['faces'].astype('<u4');Q=q['positionsF32'];Z=np.r_[L,Q];candidate=D/sys.argv[1];p=np.load(candidate);assert int(p['latCount'])==len(L);C=Z.copy();C[p['index']]=p['position']
res={'scope':__doc__,'angle':87,'plane':90,'bones':json.load(open(R/'20261230-0630/rig-native85-87.json'))['87'],'candidate':candidate.name,'candidateSHA':H(candidate.read_bytes()),'rows':[],'releaseReady':False}
for mode,z in [('base',Z),('candidate',C)]:
 for key,v,f in [('lat',z[:len(L)],F),('serr',z[len(L):],G)]:
  n=f'{mode}-{key}.f32';fn=key+'.u32';vb=v.astype('<f4').tobytes();fb2=f.astype('<u4').tobytes();(out/n).write_bytes(vb);(out/fn).write_bytes(fb2)
  res['rows'].append({'mode':mode,'kind':key,'v':n,'f':fn,'vSHA':H(vb),'fSHA':H(fb2),'vertices':len(v),'faces':len(f)})
(out/'manifest.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
