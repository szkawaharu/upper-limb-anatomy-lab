"""At the remaining 130–132 rib2 near-onset interval, screen amplitude
increments on the 132 correction at measured 0.125° rigs. Keep all
material thresholds, owners, source and boundary unchanged. If no
scalar candidate clears both, next optimize a separate 131 local field."""
from pathlib import Path
s=Path('research/20261231-1800/upper-h6-trajectory-screen1800.py').read_text();exec(compile(s[:s.index('rows=[];boneRows=[];maxAnchor=0;names=')],'rib2prep','exec'))
W=np.load(G/'dense-upper132-R2-original.npz')['sourceMm'];sel=cKDTree(W).query(Xq,distance_upper_bound=4.)[0]<4.;jq=jQ[sel];wq=wQ[sel];ref=R0['R2'][sel];rows=[]
for x in rig['rows']:
 a=x['angle']
 if not 130<=a<=132:continue
 b=x['bones'];v=lift(b);v[free]+=pc(a);localBase=np.einsum('ij,ijk->ik',wL,v[jL]);T0=Rotation.from_rotvec(.5*Rotation.from_quat(b['clavicle']['q']).as_rotvec()).as_matrix();out=[]
 for gain in [0,.005,.01,.015,.02,.025,.03,.04,.05,.06]:
  y=localBase+delta*(amp(a,120)+gain);A=J(y,iaL,ibL,6);q=met(A);Z=T0.T@A;mono=float(np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5).min());shape=not(q['badTets']or mono<.012)
  if shape:
   p=np.einsum('ij,ijk->ik',wq,y[jq]);d,_,_,flag,_=M['R2'].query(p,threads=2);dep=np.maximum(-d,0)-ref;maxExtra=float(dep.max(initial=0));bad=int((dep>.1).sum());unresolved=int(((flag!=0)&(np.abs(d)>1e-6)).sum())
  else:bad=None;maxExtra=None;unresolved=None
  out.append(dict(gain=gain,shapePass=shape,minPlaneArea=q['minPlaneArea'],bad=bad,maxExtraMm=maxExtra,unresolved=unresolved))
 r=dict(angle=a,modes=out);rows.append(r);best=[q['gain']for q in out if q['shapePass']and q['bad']==q['unresolved']==0];print(a,'base',out[0]['bad'],'passing gains',best,flush=True)
for m in M.values():m.close()
(G/'upper-h6-rib2-amplitude1800.json').write_text(json.dumps(dict(scope=__doc__,sampleCount=len(jq),rows=rows,releaseReady=False),indent=2))
