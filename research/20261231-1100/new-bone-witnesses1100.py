"""New chart diagnostics: enumerate actual nearby source-indexed group7
bone witnesses, including newly adverse pairs absent from previous 16mm
ledger. Only constraints are carried into fresh local optimizations."""
from pathlib import Path
import sys
P=Path('research/20261231-1000');labels0=sys.argv[1:];assert labels0
src=(P/'contact-planes1000.py').read_text();start=src.index("D=Path('../grid1000');chosen=");end=src.index("sr=json.load",start)
src=src[:start]+'''D=Path('../grid1100');V={}
for label in candidateLabels:
 a=np.load(D/(label+'.npz'));r=json.load(open(D/(label+'.json')));mode=r['mode'];base=Path('../grid1000')/('combined90-fixed.f32'if mode=='fixed'else 'guarded-combined90-slide.f32');arr=np.fromfile(base,'<f4').reshape(-1,3).copy();assert H(a['field'].tobytes())==r['fieldSHA'];arr[a['sourceIndices']]=a['position'];V[label]=arr.astype(float)/S
'''+src[end:]
src=src.replace("((q>=lo-.5)&(q<=hi+.5)).all(1)","((q>=lo-.5)&(q<=hi+.5)).all(1)&(labels==7)")
src=src.replace("p=D/f'contact-planes90-{m}.npz'","p=D/f'contact-planes1100-{m}.npz'")
src=src.replace("Path('research/20261231-1000/contact-plane-summary1000.json')","(D/'new-bone-planes-summary1100.json')")
exec(compile(src,'source-bound-new-bone-planes','exec'),{'candidateLabels':labels0})
