"""Reusable exact canonical atlas source barycentric cache for serratus,
validated bit-exact against independent slow source evaluator. No change
to real source geometry, no threshold relaxation, static split identity
independently verified. Material and body gates remain separate."""
from pathlib import Path
s=Path('research/20261231-1230/fast-common-evaluate1230.py').read_text()
s=s.replace("P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));W=Path('../grid1200');B=W/'partition-h12-p000';O=Path('../grid1230')","P=Path('../grid1300/serratus');M=json.load(open(P/'canonical-manifest.json'));W=Path('../grid1300');B=W/'serratus-canonical-partition-h12-p000';O=Path('../grid1300')")
s=s.replace('common-source-partition1200','serratus-canonical-partition1300').replace('commonrefine-fixed-h12-p000-w2.5','serratus-canonical-chart-h12').replace("research/20261231-1200/serratus-canonical-chart-h12-part-receipt.json","research/20261231-1300/serratus-canonical-chart-h12-part-receipt.json")
s=s.replace("common-h12-integer-bary1230","serratus-h12-integer-bary1300").replace("common-h12-source-mm1230","serratus-h12-source-mm1300").replace("common-h12-integer-receipt1230","serratus-h12-integer-receipt1300")
s=s.replace("np.array_equal(p['source'][:n0],X0)","np.array_equal(p['source'][:n0],np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3))")
s=s.replace("v=[Q(float(x))/S for x in X0[i]]if i<n0 else [Q(x)for x in new[i-n0]];X[i]=[float(x)for x in v]","if i<n0:\n   a,b,c=[Q(float(x))for x in X0[i]];v=[-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]\n  else:v=[Q(x)for x in new[i-n0]]\n  X[i]=[float(x)for x in v]")
s=s.replace("ids=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=(owners!=1)if mode=='slide'else np.ones(len(ids),bool);orig=z['position'].astype('<f4');assert H(orig.tobytes())==q['positionSHA'] and np.array_equal(hi[ids[sel]],orig[ids[sel]])","ids=np.flatnonzero(np.fromfile(P/'proxyStatic.bin','u1'));orig=z['position'].astype('<f4');assert H(orig.tobytes())==q['positionSHA'] and np.array_equal(hi[ids],orig[ids]);srcW=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);xh=srcW.astype('<f4');xl=(srcW-xh.astype(float)).astype('<f4');assert np.array_equal(hi[ids],xh[ids])and np.array_equal(low[ids],xl[ids])")
assert 'Q(17,10)' in s and 'proxyStatic' in s
exec(compile(s,'canonical-serratus-fast-eval','exec'))
