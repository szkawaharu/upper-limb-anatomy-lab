"""105-degree upper trap source-supported free ray alignment with
independent original owner constraints and all-body point guard. Uses
source-separated neighbor witnesses, rejects worsening SAT proxy.
Not a release or continuous-path test."""
from pathlib import Path
import sys,ast,itertools
angle=int(sys.argv[1]);iters=int(sys.argv[2]);assert angle==105
# Recreate the prior independent single snapshot guard with exact source.
p=Path('research/20261231-1500/intermediate-boneguard1500.py').read_text().replace('assert angle in [130,132]','assert angle==105').replace("time.time()-ts>140","time.time()-ts>300")
exec(compile(p[:p.index("exec(compile(s,'intermediate-boneguard','exec'))")],'prepare-intermediate-guard','exec'))
# Reuse the validated previous neighbor proxy, changing only measured angle.
q=Path('research/20261231-1400/trap-neighbor-tangent1400.py').read_text()
s=s.replace("tag=seed+'-boneguard'","tag=seed+'-neighbor'")
k=s.index('def metrics(Y,grad=False):')
extra=next(ast.literal_eval(x.value)for x in ast.parse(q).body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name)and t.id=='extra' for t in x.targets))
extra=extra.replace("if x['angle']==135)","if x['angle']==angle)")
s=s[:k]+extra+s[k:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl","contacts=[]\n for neigh in neighbors:\n  if grad:r0,G=neigh.metric(Y,True);GG+=2.5*G\n  else:r0=neigh.metric(Y)\n  contacts.append(r0)\n contactLoss=sum(r0['proxyLoss']for r0 in contacts)\n loss=12*sum(x['loss']for x in rows)+.6*fl+30*contactLoss")
s=s.replace("'fitRMSMm':float(np.sqrt(fl/1000)),'loss':loss","'fitRMSMm':float(np.sqrt(fl/1000)),'contactProxy':contacts,'contactProxyLoss':contactLoss,'loss':loss")
s=s.replace("and v['boneSeverity']<=q['boneSeverity']+1e-7:","and v['boneSeverity']<=q['boneSeverity']+1e-7 and v['contactProxyLoss']<q['contactProxyLoss']:")
s=s.replace("round(v['fitRMSMm'],3),'trust'","round(v['fitRMSMm'],3),'contact',round(v['contactProxyLoss'],3),'trust'")
# Ray fit has the same audited source guide selection. Newly covered
# 105 has no all-free parent, so handle empty category without NaNs.
q=Path('research/20261231-1430/trap-ray-fit1430.py').read_text()
extra=next(ast.literal_eval(x.value)for x in ast.parse(q).body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name)and t.id=='extra' for t in x.targets))
extra=extra.replace("tag=seed+'-rayfit1430'","tag=seed+'-rayfit1530'").replace("D/'actual-trap-result/high-ray1430.json'","Path('../grid1500/intermediate-actual/intermediate-ray1530.json')").replace("row['angle']!=135","row['angle']!=angle")
extra=extra.replace("float(np.sqrt(np.mean(np.sum(d[kind=='coveredNear']**2,axis=1))))","(float(np.sqrt(np.mean(np.sum(d[kind=='coveredNear']**2,axis=1)))) if (kind=='coveredNear').any() else None)")
# Exact source ray target only; no forced position. No coveredNear
# target at this pose, but use same actual clavicle transform if present.
extra=extra.replace("t.transform(p[None])[0]","(Rotation.from_quat(rig['clavicle']['q']).apply(p-np.array(rig['clavicle']['rest'])/S)+np.array(rig['clavicle']['p'])/S)")
exec(compile(extra,'intermediate-ray-overlay','exec'))
