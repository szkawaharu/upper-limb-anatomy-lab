"""Independent exact source-conforming child mapping for the separate
native serratus chart. Retain 56,829 existing stock endpoint-proxy raw
static coordinates exactly in actual split encoding. Separate stock and
LAT/other-muscle/bone contact and rendering gates remain."""
from pathlib import Path
import numpy as np,json,hashlib,sys
label=sys.argv[1];R=Path('../grid1300');P=R/'serratus';target=R/(label+'-part');target.mkdir(exist_ok=True);part=R/'serratus-partition-h12-p000';H=lambda b:hashlib.sha256(b).hexdigest()
f=R/(label+'.npz');z=np.load(f);q=json.load(open(R/(label+'.json')));mt=json.load(open(R/(label+'-exact-material.json')));mo=json.load(open(R/(label+'-exact-monotone.json')));assert mt['allPassed'] and mo['allPassed'] and H(f.read_bytes())==q['fileSHA']==mt['fileSHA']==mo['fileSHA'] and mt['fieldSHA']==mo['fieldSHA']==q['fieldSHA']
pos=z['position'].astype('<f4');pbytes=pos.tobytes();assert H(pbytes)==q['positionSHA'];(target/'combined.f32').write_bytes(pbytes)
selection={'fields':[{'group':0,'file':str(f.resolve()),'fileSHA':q['fileSHA'],'fieldSHA':q['fieldSHA'],'materialReceipt':str((R/(label+'-exact-material.json')).resolve())}],'combinedPositionSHA':H(pbytes)}
proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);assert proxy.sum()==q['originalRawStaticProxyVertices']
s=Path('research/20261231-1000/evaluate-partition1000.py').read_text().replace("P=Path('/tmp/native-lat-field0200')","P=Path('../grid1300/serratus')").replace("R=Path('../grid1000')","R=Path('../grid1300')").replace("O=R/f'part90-{m}'","O=target").replace("B=R/'partition16'","B=part").replace("component-source-partition16-1000","serratus-source-partition1300")
s=s.replace("labels=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(labels['F'],F0);labels=labels['labels'];grp=np.where(labels==9,0,labels)","grp=np.zeros(len(X0),int)")
s=s.replace("chosen=next(q for q in json.load(open(D/'selected90-component-material1000.json'))['rows']if q['mode']==m)","chosen=selection")
s=s.replace("ids=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=(owners!=1)if m=='slide'else np.ones(len(ids),bool);orig=(R/f'combined90-{m}.f32').read_bytes()","ids=np.flatnonzero(proxy);sel=np.ones(len(ids),bool);orig=(target/'combined.f32').read_bytes()")
s=s.replace("assert np.array_equal(hi[ids[sel]],orig[ids[sel]])","assert np.array_equal(hi[ids[sel]],orig[ids[sel]]);Xhi=X0.astype('<f4');Xlo=(X0-Xhi.astype(float)).astype('<f4');assert np.array_equal(hi[ids],Xhi[ids]) and np.array_equal(lo[ids],Xlo[ids]),'static source split differs'")
assert "static source split differs" in s and "grp=np.zeros" in s
sys.argv=[sys.argv[0],'serratus'];exec(compile(s,'exact-independent-serratus-evaluator','exec'),{'target':target,'part':part,'selection':selection,'proxy':proxy})
