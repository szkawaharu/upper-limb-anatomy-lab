"""Separate source-rest calibration: physical inclination increases from
the immutable atlas source rest (14 degrees) to nominal requested shaft
direction by the transition end; low-angle azimuth smoothly goes from the
source plane to selected plane. No existing UI/default change. Apply the
same paper-transport axial model calibrated at immutable source rest."""
from pathlib import Path
exec(compile(Path('work0800/gh-transport0800.py').read_text().split('\nout=[]\nfor p in range')[0],'transport','exec'))
L=f.L;upper=(L['IJ']+L['C7'])/2;lower=(L['PX']+L['T8'])/2;uy=norm(upper-lower);uz=norm(np.cross(L['C7']-L['IJ'],lower-L['IJ']));uz=uz if uz@[1,0,0]>0 else -uz;ux=norm(np.cross(uy,uz));uz=norm(np.cross(ux,uy));thor=f.bframe(ux,uy,uz)
d=thor.inv().apply(f.shaft);theta0=float(np.rad2deg(np.arccos(np.clip(-d[1],-1,1))));phi0=float(np.rad2deg(np.arctan2(d[0],d[2])));print('source theta phi',theta0,phi0,flush=True)
n0=next(r['bones']for r in G['rows']if r['angle']==0 and r['plane']==0);source0=json.loads(json.dumps(n0));source0['humerus']['q']=R.identity().as_quat().tolist();neutralD=diff(0,0,source0,'AC')[0]
out=[];motion=[]
for T in [45,60]:
 for p in range(0,91,10):
  rs=[r for r in G['rows']if r['plane']==p];ds=[];base=[];incs=[]
  for r in rs:
   e=r['angle'];w=smooth(e/T);theta=e+theta0*(1-w);phi=phi0+(p-phi0)*w;tr,pr=np.deg2rad([theta,phi]);desired=thor.apply([np.sin(tr)*np.sin(pr),-np.cos(tr),np.sin(tr)*np.cos(pr)])
   b=json.loads(json.dumps(r['bones']));H=R.from_quat(b['humerus']['q']);Hn=swing(H.apply(f.shaft),desired)*H
   if e==0:Hn=R.identity()
   if e>=T:Hn=H
   assert N(Hn.apply(f.shaft)-desired)<1e-9
   b['humerus']['q']=Hn.as_quat().tolist();base.append(b);ds.append(diff(e,p,b,'AC'));incs.append(theta)
  phase=np.rad2deg(np.unwrap(np.deg2rad([v[0]for v in ds])))
  for r,b,q,phase_i,inc in zip(rs,base,ds,phase,incs):
   e=r['angle'];H=R.from_quat(b['humerus']['q']);ax=-float(phase_i-neutralD);Hn=H*R.from_rotvec(f.shaft*np.deg2rad(ax));bb=json.loads(json.dumps(b));bb['humerus']['q']=Hn.as_quat().tolist()
   for m,bones in [('sourceRestArcOnly',b),('sourceRestArcTransport',bb)]:
    out.append({'angle':e,'plane':p,'transitionDeg':T,'mode':m,'offsetDeg':ax if m=='sourceRestArcTransport'else 0,'groupShaftMismatchDeg':q[1],'actualInclinationDeg':inc,'shaftDirectionDifferenceFromOriginalDeg':float(np.rad2deg(np.arccos(np.clip(H.apply(f.shaft)@R.from_quat(r['bones']['humerus']['q']).apply(f.shaft),-1,1)))),'baseBones':r['bones'],'bones':bones})
  change=np.diff(incs);motion.append({'plane':p,'transitionDeg':T,'neutralInclinationDeg':incs[0],'minStepDeg':float(change.min()),'nonmonotoneSteps':int((change<-.001).sum()),'maxInclinationErrorDeg':float(max(abs(np.array(incs)-np.array([r['angle']for r in rs]))))})
  print(T,p,'neutral',round(incs[0],3),'min step',round(float(change.min()),3),'nonmonotonic',int((change<-.001).sum()),'max twist',round(max(abs(phase-neutralD)),3),flush=True)
(O/'gh-source-rest-arc0800.json').write_text(json.dumps({'scope':__doc__,'sourceNeutralInclinationDeg':theta0,'sourceNeutralPlaneDeg':phi0,'newNeutralCalibrationDeg':neutralD,'motion':motion,'rows':out,'releaseReady':False},separators=(',',':')))
