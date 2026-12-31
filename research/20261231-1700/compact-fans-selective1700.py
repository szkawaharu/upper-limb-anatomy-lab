"""Optional exact geometry variant: retain original centroid fans
whose interpolated original-boundary normal proxy exceeds chosen
research threshold (degrees). This is a visual comparison, not
relaxed anatomical/material/contact acceptance. Run after actual
compact visual comparison if necessary."""
from pathlib import Path
import sys
s=Path('research/20261231-1700/compact-fans1700.py').read_text()
threshold=float(sys.argv[1]);mode=f'middle-adaptive-fancompact-select{threshold:g}-1700'
s=s.replace("name='middle-adaptive-fancompact-1700'","name='"+mode+"'")
s=s.replace("for i in range(len(raw),len(C)):","angle=np.load(O/'fancompact-interpolation-angles1700.npz');skip=set(map(int,angle['removed'][(angle['preservedDegrees']>"+str(threshold)+")|~np.isfinite(angle['preservedDegrees'])]));print('retained high discrepancy fans',len(skip),flush=True)\nfor i in range(len(raw),len(C)):\n if i in skip:continue")
s=s.replace("O/'fan-remap1700.npz'","O/('fan-remap-'+name+'.npz')").replace("O/'fancompact-receipt1700.json'","O/(name+'-receipt.json')")
exec(compile(s,'selective-fancompact','exec'))
