"""Sampled signed contact into the closed upper-trapezius shell and into
all 82 immutable source bones; compare with previous shared-five rejected pose; stock fields refer to that baseline.
All exact Float32 candidates use original source geometry. Nonmanifold
neighbor shells not used as signed reference. No full-triangle/continuous
or actual-device claim."""
from pathlib import Path
import json,sys,hashlib,re
import numpy as np
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
D=Path('work0330');A=D/'payload';O=Path('work0400/results');R=Path('/tmp/stock-trap0330');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();a=int(sys.argv[1]);k=sys.argv[2];tags=sys.argv[3:];G=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(O/f'{k}-shared-fit-0.5-local0.8-local2.5-{a}.f32','<f4').reshape(-1,3).astype(float)/S;V=[np.fromfile(O/f'{k}-{t}-{a}.f32','<f4').reshape(-1,3).astype(float)/S for t in tags]
E=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda z:np.concatenate([z,z[E].mean(1),z[G].mean(1)]);P=[sample(Y)for Y in [X,Q,*V]]
def poly(V,F):
 b=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));b.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells);return b
def surface(b):
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);return di,closed
def depth(b,di,z):
 v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);lo=v.min(0);hi=v.max(0);sel=((z>=lo)&(z<=hi)).all(1);d=np.zeros(len(z));d[sel]=np.maximum(-np.array([di.EvaluateFunction(t)for t in z[sel]]),0);return d,int(sel.sum())
def row(name,base,now,act,closed):
 m0=base[0];old=base[1]-m0;rows=[]
 for t,y in zip(tags,now):
  new=y-m0;rows.append({'tag':t,'boneOrTrap':name,'active':act,'closed':closed,'stockBad':int((old>.1).sum()),'candidateBad':int((new>.1).sum()),'newAbovePoint1':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum()),'stockDeficit':float(np.maximum(old-.1,0).sum()),'candidateDeficit':float(np.maximum(new-.1,0).sum()),'stockMaxExtra':float(old.max(initial=0)),'candidateMaxExtra':float(new.max(initial=0))})
 return rows
rows=[];F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);t0=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);hist=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3).astype(float)/S;tn='dynslab-centroids-middle'if a==30 else 'hybrid-75';t1=np.fromfile(D/'results'/f'{tn}-{a}.f32','<f4').reshape(-1,3).astype(float)/S
b0=poly(t0,F);b1=poly(hist,F);b2=poly(t1,F);d0,c0=surface(b0);d1,c1=surface(b1);d2,c2=surface(b2);assert c0 and c1 and c2
r0,_=depth(b0,d0,P[0]);r1,_=depth(b1,d1,P[1]);r2,_=depth(b2,d2,P[1]);res=[depth(b2,d2,z)[0]for z in P[2:]]
rows+=row('upperTrapHistoricalComparison',[r0,r1],res,len(P[0]),True);rows+=row('upperTrapSameAlternativeComparison',[r0,r2],res,len(P[0]),True)
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']};B={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};B.update({x['id']:x['file']for x in man});assert len(B)==82
rig=json.load(open(A/'trap-compare-manifest.json'))['rig'][str(a)];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
for name,fn in B.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();di,closed=surface(b)
 q=rig.get(name,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;back=lambda x:rot.inv().apply(x-off)+rest
 p0=[P[0]]+[back(x)for x in P[1:]];bb=[((x>=v.min(0))&(x<=v.max(0))).all(1)for x in p0[1:]];act=int(np.any(bb,axis=0).sum())
 if not act:continue
 if not closed:
  rows.extend({'tag':t,'boneOrTrap':name,'active':act,'closed':False,'unresolvedSamples':act}for t in tags);continue
 ds=[depth(b,di,x)[0]for x in p0];rows+=row(name,ds[:2],ds[2:],act,closed)
out={'scope':__doc__,'muscle':k,'angle':a,'tags':tags,'trapCandidate':tn,'sampleCount':len(P[0]),'rows':rows,'releaseReady':False};(O/f'{k}-{a}-scapguard-contact0400.json').write_text(json.dumps(out,indent=2))
for t in tags:
 q=[x for x in rows if x['tag']==t];bb=[x for x in q if x['boneOrTrap'] not in ('upperTrapHistoricalComparison','upperTrapSameAlternativeComparison') and x['closed']]
 print(k,a,t,'trap',[(x['boneOrTrap'],x['stockBad'],x['candidateBad'],round(x['candidateDeficit'],2),x['newAbovePoint1'])for x in q if x['boneOrTrap'].startswith('upperTrap')], 'bone',sum(x['candidateBad']for x in bb),sum(x['newAbovePoint1']for x in bb),sum(x['worse']for x in bb),[(x['boneOrTrap'],x['candidateBad'])for x in bb if x['candidateBad']],flush=True)
