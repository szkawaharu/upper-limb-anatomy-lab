"""Audit exact uploaded ordinary v0.55 procedural plate collapse, compare authored intended XY to projected actual XY at 0 degrees.
Actual source atlas dimensions not clinical acceptance."""
import json,numpy as np
from pathlib import Path as P
from scipy.spatial import cKDTree
D=P('recovery1229-0730')
specs={
 'supraspinatus':([-71,-53,1357],[-113,-52,1364],[-145,-57,1350],[-157,-59,1340],.76,1.05,.42,-.068,.040,.78,.030),
 'infraspinatus':([-61,-47,1318],[-81,-50,1202],[-149,-53,1312],[-153,-54,1277],.97,1.07,.48,-.068,.091,1.,.024),
 'teresMinor':([-135,-49,1283],[-119,-50,1226],[-152,-54,1300],[-155,-57,1278],.40,.49,.27,-.029,.032,.65,.010),
 'teresMajor':([-96,-50,1199],[-118,-53,1168],[-148,-57,1245],[-155,-60,1220],.43,.55,.34,-.044,.034,.85,.013)}
# from source immutable index.html: verify teresMajor lowerBend .034
st=np.array([0,.045,.09,.15,.22,.29,.36,.43,.50,.57,.64]);rows=[]
def world(a):
 return np.array([-(a[0]+14),1.70/.00555+a[2]-1341,a[1]+72+.08/.00555])
def smooth(v):return v*v*(3-2*v)
def unique(x):return len(np.unique(np.rint(x*1e4).astype(np.int64),axis=0))
for name,sp in specs.items():
 a,b,c,d=map(np.array,sp[:4]);start,crown,exit,upper,lower,thick,drift=sp[4:]
 z=np.load(D/f'{name}-source.npz');X=z['actualMuscle'];verts=z['source'];F=z['actualMuscleFaces'];C=(X[:121]+X[121:])/2
 trg=[]
 for t in st:
  u=t/st[-1];width=start+(crown-start)*smooth(2*u) if u<=.5 else crown+(exit-crown)*smooth(2*u-1)
  delta=(c+d-a-b)/2;span=np.hypot(delta[0],delta[2]);tangent=np.array([-delta[2]/span,0,delta[0]/span]);bow=np.sin(np.pi*u)
  A=(1-u)*a+u*c+upper*span*bow*tangent;B=(1-u)*b+u*d+lower*span*bow*tangent
  for v in np.linspace(0,1,11):
   lane=.5+(v-.5)*width;trg.append(world((1-lane)*A+lane*B+tangent*drift*span*bow*np.sin(np.pi*v)))
 trg=np.array(trg);xy=np.linalg.norm(trg[:,:2]-C[:,:2],axis=1)
 # at e0 exact scapula pose identity and back normal is +Z, so XY change directly reveals fallback
 fall=xy>1e-3
 # actual cell collapse measured in plate mid-surface and original target geometry
 FF=[]
 for i in range(10):
  for j in range(10):
   a0=i*11+j;b0=a0+11;c0=a0+1;d0=b0+1;FF.extend([[a0,c0,b0],[c0,d0,b0]])
 FF=np.array(FF);area=lambda x:np.linalg.norm(np.cross(x[FF[:,1]]-x[FF[:,0]],x[FF[:,2]]-x[FF[:,0]]),axis=1)/2
 tC=trg.copy();tC[:,2]=0;xyC=C.copy();xyC[:,2]=0;a0=area(tC);a1=area(xyC)
 r={'name':name,'actualStations':11,'lanes':11,'xyFallbackCount':int(fall.sum()),'xyFallbackDisplacementMm':[float(np.max(xy)),float(np.median(xy[fall])) if fall.any()else 0],
 'intendedUniqueXY':unique(trg[:,:2]),'actualUniqueXY':unique(C[:,:2]),'rowsUniqueXY':[unique(C[i:i+11,:2])for i in range(0,121,11)],
 'xyTriangleCount':len(FF),'exactCollapsedXYTriangles':int((a1<1e-6).sum()),'areaLess1pctOriginal':int((a1<.01*a0).sum()),'areaLessHalfOriginal':int((a1<.5*a0).sum()),
 'intendedProjectedArea':float(a0.sum()),'actualProjectedArea':float(a1.sum())}
 rows.append(r);print(r,flush=True)
(D/'projection-root.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'sumFallback':sum(x['xyFallbackCount']for x in rows),'releaseReady':False},indent=2))
