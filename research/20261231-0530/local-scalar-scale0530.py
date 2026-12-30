"""Replay exact compact scalar basis at selected coefficient scale; verify
all original attachment owner bytes via calc and four-pose F32 buffers.
A smaller candidate is a separate research comparison, not adoption."""
from pathlib import Path
import sys,json,numpy as np
factors=[float(x) for x in sys.argv[4:]]
src=Path('work0530/local-scalar0530.py').read_text();exec(compile(src[:src.index('baseq,_=assess(zero)')],'local-scalar','exec'))
p=O/(tag+'.json');r=json.load(open(p));assert np.array_equal(C,np.array(r['centersMm']))and np.array_equal(rad,np.array(r['radiiMm']))
c0x=np.array(r['coefs'])
for fac in factors:
 c=c0x*fac;nt=tag+'-scale'+str(fac);q,posevals=assess(c);rows=[]
 for a,(Y,ratio,det)in posevals.items():
  loss,ro=calc(Y,det,a,nt);rows.append({'angle':a,'loss':loss,'shapeBad':sum(v['edgeBad']+v['areaBad']for v in ro),'nearStationary':sum(v['nearStationary']for v in ro),'rows':ro})
 d={'scope':__doc__,'tag':nt,'baseTag':tag,'factor':fac,'centersMm':C.tolist(),'radiiMm':rad.tolist(),'coefs':c.tolist(),'final':q,'allGeometry':rows,'releaseReady':False}
 (O/(nt+'.json')).write_text(json.dumps(d,indent=2));print(nt,q,[(x['angle'],x['shapeBad'],x['nearStationary'])for x in rows],flush=True)
