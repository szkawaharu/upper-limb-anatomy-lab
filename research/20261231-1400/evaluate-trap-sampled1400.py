"""Same exact source H24 partition evaluation for a distinct measured
clavicle pose. Verify actual owner rigid F32 values for that pose."""
from pathlib import Path
import sys
angle=int(sys.argv[1]);sys.argv=[sys.argv[0],'trap-sampled-'+str(angle),'001']
s=Path('research/20261231-1400/evaluate-trap-split1400.py').read_text().replace("target=np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3)","from scipy.spatial.transform import Rotation\nrr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==angle)['clavicle'];rot=Rotation.from_quat(rig['q']);target=(X0*float(S)).astype('<f4');target[C==2]=((rot.apply(X0[C==2]-np.asarray(rig['rest'])/float(S))+np.asarray(rig['p'])/float(S))*float(S)).astype('<f4')")
exec(compile(s,'sampled-trap-split','exec'))
