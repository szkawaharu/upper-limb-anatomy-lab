"""For non-owner original source-near bone rim points, compare old direct
bone-frame soft target to source-relative normal distance. Permit tangential
sliding of free tissue; never change an original true attachment or impose
bone coverage. Diagnostic/next solver guidance only."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1130');R=Path('research/20270101-1130');P=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];z=np.load(G/(tag+'.npz'));s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
sr=json.load(open(P/'receipt.json'));rig=next(x for x in sr['poses']if x['angle']==135)['meta']['bones'];ix={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
a=json.load(gzip.open('research/20270101-1030/posterior-raw-source-targets1030.json.gz'));b=json.load(gzip.open(R/'fresh-native-bone-reveal-guides1130.json.gz'));seen={}
for q in a:
 if q['rawAllOwner']:continue
 x=np.array(q['rawSourceMm']);seen[('v60DeltPost','scapula',*np.floor(x/2).astype(int))]=dict(muscle='v60DeltPost',bone='scapula',source=x.tolist(),oldDirectTarget=q['targetSourceScapulaFrameMm'])
for q in b:
 if q['rawOwner']:continue
 x=np.array(q['rawSourceMm']);seen[(q['muscle'],q['bone'],*np.floor(x/2).astype(int))]=dict(muscle=q['muscle'],bone=q['bone'],source=x.tolist(),oldDirectTarget=q['targetOriginalBoneFrameMm'])
gg=list(seen.values());rows=[];guide=[]
for name,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 g=[x for x in gg if x['bone']==name]
 if not g:continue
 X=np.array([x['source']for x in g]);T=np.array([x['oldDirectTarget']for x in g]);j,w=weights(X,z['lo'],z['n'],float(z['step']));Y=np.einsum('ij,ijk->ik',w,z['field'][j]);true=np.union1d(z['pinScapula'],z['pinHumerus']);assert not np.any((w*np.isin(j,true)).sum(1)>1-1e-10)
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');rr=rig[name];rot=Rotation.from_quat(rr['q']);bp=np.asarray(rr['p'])/S;br=np.asarray(rr['rest'])/S;L=rot.inv().apply(Y-bp)+br
 with nd.Mesh(B,F)as M:ds,_,_,fs,_=M.query(X,threads=3);d,fi,bc,fl,_=M.query(L,threads=3)
 pt=np.einsum('ij,ijk->ik',bc,B[F[fi]]);v=L-pt;norm=np.linalg.norm(v,axis=1);grad=rot.apply(v/np.maximum(norm[:,None],1e-20)*np.sign(d)[:,None]);valid=(fs==0)&(fl==0)&(abs(ds)<=1.3);gap=np.maximum(d-np.maximum(ds,.05),0);active=valid&(d>2)&(d-ds>1);normalTarget=Y-grad*np.where(active,np.maximum(gap-.15,0),0)[:,None];direct=np.linalg.norm(T-Y,axis=1)
 for i,q in enumerate(g):guide.append(dict(**q,sourceBoneSignedMm=float(ds[i]),candidateBoneSignedMm=float(d[i]),directTargetDistanceMm=float(direct[i]),normalOnlyTargetMm=normalTarget[i].tolist(),normalCorrectionMm=float(np.linalg.norm(normalTarget[i]-Y[i])),active=bool(active[i]),valid=bool(valid[i])))
 rows.append(dict(bone=name,guideCount=len(g),valid=int(valid.sum()),active=int(active.sum()),directRMSMm=float(np.sqrt(np.mean(direct**2))),medianDirectMm=float(np.median(direct)),medianNormalCorrectionActiveMm=float(np.median(gap[active]-.15))if active.any()else 0,maxNormalCorrectionActiveMm=float(np.max(gap[active]-.15,initial=0)),candidateBoneSignedMedianMm=float(np.median(d)),sourceBoneSignedMedianMm=float(np.median(ds))))
out=gzip.compress(json.dumps(guide,separators=(',',':')).encode(),mtime=0);(G/(tag+'-rim-normal-guide.json.gz')).write_bytes(out);r=dict(scope=__doc__,tag=tag,rows=rows,archiveSHA=H(out),releaseReady=False);(G/(tag+'-rim-normal-summary.json')).write_text(json.dumps(r,indent=2));print(r)
