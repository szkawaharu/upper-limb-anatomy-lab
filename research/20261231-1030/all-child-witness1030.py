"""Store every exact source-separated intergroup child pair, not only one
representative per original parent pair. All source parent contact relation
uses exact predicates. Rejected geometry supplies witnesses only."""
from pathlib import Path
import numpy as np,json,sys,hashlib,gzip
P=Path('research/20261231-1000');D=Path('../grid1000');label=sys.argv[1];target=D/label;mode='slide' if 'slide' in label else 'fixed'
original=(P/'intergroup-witness1000.py').read_text().replace("D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')","D=target")
original=original.replace("w={};ct=Counter();group=Counter();old=0;unresolved=0;t0=time.time()","w={};allrows=[];ct=Counter();group=Counter();old=0;unresolved=0;t0=time.time()")
original=original.replace("if key not in w:w[key]=rec","allrows.append(rec)\n if key not in w:w[key]=rec")
original=original.replace("(D/'intergroup-witness.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));","""# Keep pre-existing representative ledger immutable.
assert len(allrows)==out['newSourceSeparatedChildPairs']
child=np.asarray([q['child']for q in allrows],'<u4');vertices=np.asarray([q['childVertices']for q in allrows],'<u4');parents=np.asarray([q['parents']for q in allrows],'<u4');groups=np.asarray([q['groups']for q in allrows],'u1');axes=np.asarray([q['separatingAxis']or [0,0,0]for q in allrows],'<f8');has=np.asarray([q['separatingAxis']is not None for q in allrows],bool);push=np.asarray([q['minimumSATPushMm']or 0. for q in allrows],'<f8')
meta={k:v for k,v in out.items()if k!='witnesses'};meta['allChildWitnesses']=len(child);meta['uniqueChildPairs']=len(np.unique(np.sort(child,axis=1),axis=0));assert meta['allChildWitnesses']==meta['uniqueChildPairs'];meta['axisMissing']=int((~has).sum());meta['childSHA']=H(child.tobytes());meta['parentsSHA']=H(parents.tobytes())
np.savez_compressed(D/'all-child-witness1030.npz',meta=np.array(json.dumps(meta)),child=child,vertices=vertices,parents=parents,groups=groups,axes=axes,hasAxis=has,push=push)
(D/'all-child-witness1030.json').write_text(json.dumps(meta,indent=2))
""")
sys.argv=[sys.argv[0],mode,label];exec(compile(original,'exact-all-child-intergroup1000','exec'),{'target':target})
