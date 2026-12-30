"""Separate source-aligned neutral candidate. Original actual zero pose rotates
atlas humerus 14 degrees from raw source, causing a new rib contact. Test
preserving raw source at rest, smooth return to requested original shaft
direction by a chosen transition elevation. This changes the old zero
direction and is NOT a released UI choice. No attachment source coordinates
or SC/AC/GH points changed."""
from pathlib import Path
exec(compile(Path('work0800/gh-transport0800.py').read_text().split('\nout=[]\nfor p in range')[0],'transport','exec'))
# Source frame thorax superior, same as actual solver F.thorax.
L=f.L;u=(L['IJ']+L['C7'])/2-(L['PX']+L['T8'])/2;up=norm(u);n0=next(r['bones']for r in G['rows']if r['angle']==0 and r['plane']==0);H0=R.from_quat(n0['humerus']['q']);r0=H0.inv().as_rotvec()
source0=json.loads(json.dumps(n0));source0['humerus']['q']=R.identity().as_quat().tolist();d0=diff(0,0,source0,'AC')[0]
out=[];motion=[]
for T in [30,45,60,90]:
 for p in range(0,91,10):
  rs=[r for r in G['rows']if r['plane']==p];ds=[];base=[];incs=[]
  for r in rs:
   e=r['angle'];w=1-smooth(e/T);b=json.loads(json.dumps(r['bones']));H=R.from_quat(b['humerus']['q']);Hn=H*R.from_rotvec(r0*w)
   if e==0:Hn=R.identity()
   b['humerus']['q']=Hn.as_quat().tolist();base.append(b);ds.append(diff(e,p,b,'AC'));incs.append(float(np.rad2deg(np.arccos(np.clip(-up@Hn.apply(f.shaft),-1,1)))))
  phase=np.rad2deg(np.unwrap(np.deg2rad([v[0]for v in ds])))
  for r,b,q,phase_i,inc in zip(rs,base,ds,phase,incs):
   e=r['angle'];H=R.from_quat(b['humerus']['q']);ax=-float(phase_i-d0);Hn=H*R.from_rotvec(f.shaft*np.deg2rad(ax));bb=json.loads(json.dumps(b));bb['humerus']['q']=Hn.as_quat().tolist()
   for m,bones in [('sourceRestOnly',b),('sourceRestTransport',bb)]:
    out.append({'angle':e,'plane':p,'transitionDeg':T,'mode':m,'offsetDeg':ax if m=='sourceRestTransport'else 0,'groupShaftMismatchDeg':q[1],'actualInclinationDeg':inc,'shaftDirectionDifferenceFromOriginalDeg':float(np.rad2deg(np.arccos(np.clip(H.apply(f.shaft)@R.from_quat(r['bones']['humerus']['q']).apply(f.shaft),-1,1)))),'baseBones':r['bones'],'bones':bones})
  change=np.diff(incs);motion.append({'plane':p,'transitionDeg':T,'neutralInclinationDeg':incs[0],'minStepDeg':float(change.min()),'nonmonotoneSteps':int((change<-.001).sum()),'maxInclinationErrorDeg':float(max(abs(np.array(incs)-np.array([r['angle']for r in rs]))))})
  print(T,p,'neutral',round(incs[0],3),'min step',round(float(change.min()),3),'nonmonotonic',int((change<-.001).sum()),'max twist',round(max(abs(phase-d0)),3),flush=True)
(O/'gh-source-neutral-dense0800.json').write_text(json.dumps({'scope':__doc__,'originalNeutralCorrectionDeg':float(np.rad2deg(N(r0))),'newNeutralCalibrationDeg':d0,'motion':motion,'rows':out,'releaseReady':False},separators=(',',':')))
