"""Exact same-source partition audit for research intermediate candidate."""
from pathlib import Path
import sys
angle=int(sys.argv[1]);sys.argv=[sys.argv[0],'trap-intermediate-'+str(angle)+'-1500-boneguard','001']
s=Path('research/20261231-1400/evaluate-trap-split1400.py').read_text().replace("target=np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3)","from scipy.spatial.transform import Rotation\nrr=json.load(open('../grid1500/rig-dense-current1500.json'));rig=next(x['bones']for x in rr['rows']if x['angle']==angle)['clavicle'];rot=Rotation.from_quat(rig['q']);target=(X0*float(S)).astype('<f4');target[C==2]=((rot.apply(X0[C==2]-np.asarray(rig['rest'])/float(S))+np.asarray(rig['p'])/float(S))*float(S)).astype('<f4')")
exec(compile(s,'intermediate-trap-split','exec'))
