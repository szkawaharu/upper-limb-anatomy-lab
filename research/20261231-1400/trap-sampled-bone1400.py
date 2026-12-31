"""Independent source-relative bone samples at additional actual measured
30/60/90 pose. Compare historical same source candidate when available,
not medical or continuum acceptance."""
from pathlib import Path
import sys
angle=int(sys.argv.pop(1));assert angle in [30,60,90];s=Path('research/20261231-1400/trap-bone-audit1400.py').read_text();s=s.replace("X0=sample(X);old=sample(t.Y);N=len(X0);modes=sys.argv[1:];Y={'old':old};identity={'old':H(t.target.tobytes())}","X0=sample(X);src=D/('trap/trap-'+str(angle)+'.f32')if angle in [30,60] else D/'trap-flow/dynamic-90.f32';ref=np.fromfile(src,'<f4').reshape(-1,3);old=sample(ref.astype(float)/S);N=len(X0);modes=sys.argv[1:];Y={'old':old};identity={'old':H(ref.tobytes())}")
s=s.replace("if x['angle']==135)","if x['angle']==angle)").replace("'angle':135","'angle':angle").replace("D/'trap-bone-audit1400.json'","D/('trap-sampled-bone-'+str(angle)+'-1400.json')")
exec(compile(s,'sampled-trap-bone-audit','exec'))
