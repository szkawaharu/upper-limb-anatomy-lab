"""Conservative source-proximity guard for rhomboid minor. Original stock
has no exact 0/1 weights; protect estimated origin/insertion neighborhoods
rather than claiming all interior weights imply physically free tissue.
Distances from pinned atlas bone triangles; not measured attachment."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';S=.00555;K='v58RhomboidMinor';w=np.fromfile(R/'reference'/f'{K}-weights.bin','<f4');X=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;G=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3)
manifest=json.loads(Path(D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in manifest['verified']}
def surface(name):
 p=Path('/tmp/atlas0530')/(name+'.stl');b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==ids[name]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();q=r.GetOutput();P=vtk_to_numpy(q.GetPoints().GetData()).astype(float);P=np.c_[-(P[:,0]+14),1.70/S+(P[:,2]-1341),P[:,1]+72+.08/S];q.GetPoints().SetData(numpy_to_vtk(P,deep=True));q.Modified();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(q);return q,di
boneIds={'C6':'FMA12524','C7':'FMA12525','T1':'FMA9165','T2':'FMA9187','scapula':'FMA13395'}
dist=[]
for k,b in boneIds.items():
 q,di=surface(b);v=np.array([di.EvaluateFunction(p)for p in X]);dist.append(v)
near=np.min(np.abs(dist),axis=0);pin=(w==0)|(w==1)|(near<=2.0)|(w<=.03)|(w>=.97)
info={'scope':__doc__,'sourceWeightsSHA':hashlib.sha256(w.tobytes()).hexdigest(),'restSHA':hashlib.sha256((R/'reference'/f'{K}-rest.bin').read_bytes()).hexdigest(),'boneIds':boneIds,'guardCount':int(pin.sum()),'sourceExactWeightPins':int(((w==0)|(w==1)).sum()),'boneProximityPins':int((near<=2).sum()),'weightEndpointNeighborhoodPins':int(((w<=.03)|(w>=.97)).sum()),'actualBoneProximityNotClinical':True,'rows':[],'releaseReady':False}
for a in (30,60):
 rr=json.load(open(D/f'contacts-candidate-{a}/receipt.json'));q=next(x for x in rr['rows']if x['muscle']==K);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');p=np.array([[i,j]for i,j,*_ in q['newWitnesses']],int);sel=(C[F[p[:,0]]]!=0).all(1);faces=G[p[sel,1]];v=np.unique(faces)
 zz={'angle':a,'fullyPinnedTrapNewPairs':int(sel.sum()),'pairedNeighborVertices':len(v),'pairedNeighborProtectedVertices':int(pin[v].sum()),'pairsAlsoFullyProtectedNeighbor':int(pin[faces].all(1).sum()),'minRestBoneDistanceMm':float(near[v].min()),'maxRestBoneDistanceMm':float(near[v].max()),'targetProtectedIDs':v[pin[v]].tolist(),'targetFreeIDs':v[~pin[v]].tolist()};info['rows'].append(zz);print(zz)
pin.astype('u1').tofile(D/'results/rhomboid-protected.u8');np.savez_compressed(D/'results/rhomboid-source-proximity.npz',distance=near,signed=np.array(dist),pins=pin)
(D/'results/rhomboid-attach0300.json').write_text(json.dumps(info,indent=2))
