"""Independent Float32 readback, relative source edge/area and attachment
guard; conservative numerical whole changed triangle depth screen against all
82 pinned atlas bones at actual static poses. Signed depth bounds use
1-Lipschitz distance for closed observed meshes, not directed-rounded proof."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';S=.00555;K='v58RhomboidMinor';a=float(sys.argv[1]);tag=sys.argv[2];F=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(R/f'{K}-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S;raw=(D/'results'/f'{tag}-{a:g}.f32').read_bytes();Y=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/S;guard=np.fromfile(D/'results/rhomboid-protected.u8','u1').astype(bool);assert np.array_equal(Y[guard],Q[guard]);H=lambda b:hashlib.sha256(b).hexdigest();norm=lambda v:np.linalg.norm(v,axis=-1)
changed=np.any(Y!=Q,axis=1);cf=np.flatnonzero(changed[F].any(1));ff=F[cf];E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);ee=E[changed[E].any(1)];area=lambda z:np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]);ra=norm(area(X[ff]));re0=norm(X[ee[:,1]]-X[ee[:,0]]);qE=norm(Q[ee[:,1]]-Q[ee[:,0]])/re0;yE=norm(Y[ee[:,1]]-Y[ee[:,0]])/re0;qA=norm(area(Q[ff]))/ra;yA=norm(area(Y[ff]))/ra;cos=np.sum(area(Q[ff])*area(Y[ff]),1)/np.maximum(norm(area(Q[ff]))*norm(area(Y[ff])),1e-30)
def bound(q,y):
 return {'newLow':int(((q>=.5)&(y<.5)).sum()),'newHigh':int(((q<=2)&(y>2)).sum()),'worseLow':int(((q<.5)&(y<q-1e-8)).sum()),'worseHigh':int(((q>2)&(y>q+1e-8)).sum()),'min':float(y.min()),'max':float(y.max())}
xN=area(X[ff]);qN=area(Q[ff]);yN=area(Y[ff]);qc=np.sum(xN*qN,1)/np.maximum(norm(xN)*norm(qN),1e-30);yc=np.sum(xN*yN,1)/np.maximum(norm(xN)*norm(yN),1e-30)
sh={'orientationStockBelowHalf':int((cos<.5).sum()),'orientationSourceNewBelowHalf':int(((qc>=.5)&(yc<.5)).sum()),'orientationSourceWorseAlreadyBelowHalf':int(((qc<.5)&(yc<qc-1e-8)).sum()),'minSourceCos':float(yc.min()),'edge':bound(qE,yE),'area':bound(qA,yA),'minOrientationCosToStock':float(cos.min()),'protectedVertices':int(guard.sum()),'changedVertices':int(changed.sum()),'changedFaces':len(cf),'maxMoveMm':float(norm(Y-Q).max()),'sha':H(raw)}
print('SHAPE',a,sh,flush=True)
manifest=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in manifest['verified']};html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};boneIds.update({x['id']:x['file']for x in man});assert len(boneIds)==82;rig=json.load(open(A/'trap-compare-manifest.json'))['rig'][str(int(a))];ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def split(t,edge):
 i=np.arange(len(t));j=edge;k=(edge+1)%3;l=(edge+2)%3;a=t[i,j];b=t[i,k];c=t[i,l];m=(a+b)*.5;return np.stack([np.stack([a,m,c],1),np.stack([m,b,c],1)],1).reshape(-1,3,3)
rows=[]
for k,fn in boneIds.items():
 p=Path('/tmp/atlas0530')/fn;data=p.read_bytes();assert H(data)==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();q=r.GetOutput();Z=vtk_to_numpy(q.GetPoints().GetData()).astype(float);Z=np.c_[-(Z[:,0]+14),1.70/S+(Z[:,2]-1341),Z[:,1]+72+.08/S];lo=Z.min(0);hi=Z.max(0);v=rig.get(k,ident);rot=Rotation.from_quat(v['q']);off=np.array(v['p'])/S;rest=np.array(v['rest'])/S
 back=lambda z: (rot.inv().apply(z.reshape(-1,3)-off)+rest).reshape(z.shape)
 xt=X[ff];qt=back(Q[ff]);yt=back(Y[ff]);inside=((yt.min(1)<=hi)&(yt.max(1)>=lo)).all(1);faceIds=cf[inside];xt=xt[inside];qt=qt[inside];yt=yt[inside]
 row={'bone':k,'affectedFaces':len(cf),'outsideAABB':int((~inside).sum()),'activeFaces':int(inside.sum()),'visited':0,'certifiedCells':0,'violations':[],'unresolved':[],'maxSampleExtra':0.,'closed':None}
 if len(faceIds):
  q.GetPoints().SetData(numpy_to_vtk(Z,deep=True));q.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(q);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;row['closed']=bool(closed)
  if not closed:row['unresolved']=faceIds.tolist()
  else:
   di=vtk.vtkImplicitPolyDataDistance();di.SetInput(q);sd=lambda P:np.array([di.EvaluateFunction(x)for x in P])
   bad=set();unc=set()
   for dep in range(24):
    if not len(faceIds):break
    row['visited']+=len(faceIds)
    if row['visited']>1500000:unc.update(map(int,faceIds));break
    outside=np.any((yt.min(1)>hi)|(yt.max(1)<lo),1);row['certifiedCells']+=int(outside.sum());keep=~outside;xt,qt,yt,faceIds=xt[keep],qt[keep],yt[keep],faceIds[keep]
    if not len(faceIds):break
    x=xt.mean(1);u=qt.mean(1);y=yt.mean(1);rx=norm(xt-x[:,None]).max(1);rq=norm(qt-u[:,None]).max(1);ry=norm(yt-y[:,None]).max(1)
    sx=sd(x);sq=sd(u);sy=sd(y);dr=np.maximum(-sx,0);dq=np.maximum(-sq,0);dy=np.maximum(-sy,0)
    row['maxSampleExtra']=max(row['maxSampleExtra'],float((dy-dr).max(initial=0)))
    # Absolute source threshold or no increase over baseline sampled depth; .0005 numerical reserve.
    uch=np.maximum(-sy+ry,0);lrx=np.maximum(-sx-rx,0);lq=np.maximum(-sq-rq,0);ok=(sy-ry>=.0005)|(uch-lrx+.0005<=.1)|(uch+.0005<=lq)
    sampled=(dy-dr>.1)&(dy>dq+1e-6);bad.update(map(int,faceIds[sampled]));keep=~(ok|sampled);row['certifiedCells']+=int(ok.sum());xt,qt,yt,faceIds=xt[keep],qt[keep],yt[keep],faceIds[keep]
    if not len(faceIds):break
    if dep==23:unc.update(map(int,faceIds));break
    e=np.argmax(norm(xt[:,[1,2,0]]-xt)+norm(qt[:,[1,2,0]]-qt)+norm(yt[:,[1,2,0]]-yt),1);xt=split(xt,e);qt=split(qt,e);yt=split(yt,e);faceIds=np.repeat(faceIds,2)
   row['violations']=sorted(bad);row['unresolved']=sorted(unc)
 rows.append(row)
out={'scope':__doc__,'angle':a,'tag':tag,'shape':sh,'rows':rows,'summary':{'bones':len(rows),'activeBones':sum(bool(x['activeFaces'])for x in rows),'violations':sum(len(x['violations'])for x in rows),'unresolved':sum(len(x['unresolved'])for x in rows),'visitedCells':sum(x['visited']for x in rows)},'releaseReady':False};(D/'results'/f'{tag}-{a:g}-bone-shape.json').write_text(json.dumps(out,indent=2));print('BONE',a,out['summary'],flush=True)
