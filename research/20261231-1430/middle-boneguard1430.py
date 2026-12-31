"""Bone-aware correction of separate middle-trap ray0.25 chart at
measured60. Existing scapular owner nodes unchanged; source ray targets
stay soft and their fit must not worsen. Exact post-audits separate."""
from pathlib import Path
s=Path('research/20261231-1400/trap-bone-tangent1400.py').read_text()
a=s.index("t=load('tr'");b=s.index("seed=sys.argv[1]",a)
s=s[:a]+"""
t=load('tr','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;D=t.D;H=t.H;S=t.S
R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';k='v59TrapMiddle';sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);p0=next(x for x in sr['poses']if x['angle']==60);rf=st['files'];X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/rf['weights']['name'],'<f4');c=np.fromfile(R/'reference'/rf['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;v=np.fromfile(R/p0['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;C=w[parent]==1
t.Y=X+v[parent]-c[parent];rig0=p0['meta']['bones']['scapula'];t.Y[C]=Rotation.from_quat(rig0['q']).apply(X[C]-np.array(rig0['rest'])/S)+np.array(rig0['p'])/S;t.target=(t.Y*S).astype('<f4')
"""+s[b:]
s=s.replace("tag=seed+'-boneguard'","tag=seed+'-boneguard1430'").replace("np.sort(np.r_[z['pinTrunk'],z['pinClavicle']])","np.sort(z['pinScapula'])").replace("if x['angle']==135)","if x['angle']==60)")
i=s.index('def metrics(Y,grad=False):')
s=s[:i]+"""
ray=json.load(open(D/'middle-separate-a60-h16-1430.json'))['sourceRayTarget'];rv=np.asarray(ray['sourceMm']);rt=np.asarray(ray['transportTargetMm']);rj,rw=g.weights(rv,lo,n,h);rm=1000./len(rv)
def rayMetric(Y,grad=False):
 P=np.einsum('ij,ijk->ik',rw,Y[rj]);d=P-rt;v=float(np.sum(d*d)*rm);q={'loss':v,'rmsMm':float(np.sqrt(v/1000))}
 if grad:return q,scatter(rj,rw,2*rm*d)
 return q
"""+s[i:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl","if grad:rRay,G=rayMetric(Y,True);GG+=.5/12*G\n else:rRay=rayMetric(Y)\n loss=12*sum(x['loss']for x in rows)+.6*fl+.5*rRay['loss']").replace("'fitRMSMm':float(np.sqrt(fl/1000)),'loss':loss","'fitRMSMm':float(np.sqrt(fl/1000)),'rayFit':rRay,'loss':loss")
s=s.replace("and v['boneSeverity']<=q['boneSeverity']+1e-7:","and v['boneSeverity']<=q['boneSeverity']+1e-7 and v['rayFit']['loss']<=q['rayFit']['loss']+1e-7:").replace("'fit',round(v['fitRMSMm'],3),'trust'","'fit',round(v['fitRMSMm'],3),'ray',round(v['rayFit']['rmsMm'],3),'trust'").replace("pinTrunk=z['pinTrunk'],pinClavicle=z['pinClavicle']","pinScapula=z['pinScapula']").replace('time.time()-ts>350','time.time()-ts>450')
exec(compile(s,'middle-boneguard','exec'))
