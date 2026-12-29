"""Compare source-correspondent upper-trapezius surface for 906 CPU witness rays.
Do not change pins or target stock visual coverage blindly. Nearest source
triangle with explicit error and barycentric witness, not anatomical proof."""
from pathlib import Path
s=Path('research/four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'pair helper','exec'))
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
P=Path('/tmp/four90-pair0330');q=np.load(P/'shoulder-provenance0330.npz');assert len(q['pixel'])==906;assert set(q['names'][q['priorID']])=={'v59TrapUpper'}
a=Path('/tmp/stock90-0330');r=json.load(open(a/'receipt.json'));row=next(x for x in r['poses'] if x['fullPose']['elev']==90);assert row['bones']==cfg['rig']
r=next(x for x in row['rows'] if x['id']=='v59TrapUpper')
def arr(k,dt):
 z=(a/r[k]['file']).read_bytes();assert H(z)==r[k]['sha'];return np.frombuffer(z,dt)
sx=arr('rest','<f4').reshape(-1,3).astype(float)/S;sy=arr('positions','<f4').reshape(-1,3).astype(float)/S;sf=arr('faces','<u4').reshape(-1,3).astype(int);sw=arr('weights','<f4')
X,Y,F,C=reg['trap'];cls=np.frombuffer(src['trap-classes.u8'],'u1');assert np.array_equal(C,cls>0)
p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));cells=vtk.vtkCellArray();conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));po=vtk.vtkPolyData();po.SetPoints(p);po.SetPolys(cells);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(po);loc.BuildLocator()
def bary(x,t):
 sol=np.linalg.lstsq((t[1:]-t[0]).T,x-t[0],rcond=None)[0];return np.r_[1-sol.sum(),sol]
cam={'yaw':5.497787143782138,'pitch':.075};yaw=cam['yaw'];pitch=cam['pitch'];direction=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)])
xdir=np.cross([0,1,0],direction);xdir/=N(xdir);ydir=np.cross(direction,xdir)
rows=[]
for pix,fid,point,bone,bface,bpoint in zip(q['pixel'],q['priorFace'],q['priorPoint'],q['newID'],q['newFace'],q['newPoint']):
 v=point/S;f=sf[fid];w=bary(v,sy[f]);assert N(w@sy[f]-v)<1e-6;rest=w@sx[f];nr=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(rest,nr,ci,si,dist);fid2=int(ci);face=F[fid2];w2=bary(np.array(nr),X[face]);assert np.min(w2)>-1e-8;new=w2@Y[face];dp=new-v
 rows.append({'pixel':pix.tolist(),'stockFace':int(fid),'candidateFace':fid2,'sourceMatchMm':float(np.sqrt(float(dist))),'stockWeight':float(w@sw[f]),'candidateFixedFraction':float(w2@C[face]),'candidateOwnerClasses':cls[face].tolist(),'deltaMm':N(dp).item(),'alongCameraMm':float(dp@direction),'screenDisplacementMm':float(np.sqrt((dp@xdir)**2+(dp@ydir)**2)),'bone':str(q['names'][bone]),'candidateDepthRelativeToBoneMm':float((new-bpoint/S)@direction)})
out={'scope':__doc__,'witnessCount':len(rows),'rows':rows,'releaseReady':False}
for th in [.001,.01,.1,.5]:
 z=[r for r in rows if r['sourceMatchMm']<=th]
 if z:
  out[f'within{th}Mm']={'count':len(z),'candidateFullyFixed':sum(r['candidateFixedFraction']>1-1e-8 for r in z),'candidateNoFixed':sum(r['candidateFixedFraction']<1e-8 for r in z),'deltaMedianMm':float(np.median([r['deltaMm']for r in z])),'deltaMaxMm':max(r['deltaMm']for r in z),'screenMedianMm':float(np.median([r['screenDisplacementMm']for r in z])),'alongCameraMedianMm':float(np.median([r['alongCameraMm']for r in z]))}
out['sourceMatchMaxMm']=max(r['sourceMatchMm']for r in rows);out['sourceMatchMedianMm']=float(np.median([r['sourceMatchMm']for r in rows]));(P/'shoulder-source0330.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2),flush=True)
