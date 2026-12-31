"""Read-only source-geometry diagnosis for actual visible alpha5 shoulder
bone pixels. Match actual beige pixels to CPU front-layer shoulder-bone
triangle, inverse transform to same raw source triangle point, and cast
a source-space outward view ray. Nearest original muscle hit is a
spatial coverage clue, not proof of clinical coverage or reason to hide
anatomically exposed bone. No geometry/owner change."""
from pathlib import Path
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split('colors=np.array')[0]
exec(compile(src,'projection-setup','exec'))
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from collections import Counter,defaultdict
G=Path('../grid2200');G.mkdir(exist_ok=True);P0=Path('../grid1500/deltoid-raw');O2=Path('../actual-alpha5-webkit2200');O0=Path('../actual-shared-h6-webkit2130');actual=json.load(open(O2/'receipt.json'));baseline=json.load(open(O0/'receipt.json'));assert actual['complete']and baseline['complete']
def beige(im):
 r,g,b=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
def locator(v,f):
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(v,'<f8'),deep=True));c=vtk.vtkCellArray();cs=np.ascontiguousarray(np.c_[np.full(len(f),3),f].reshape(-1),np.int64);c.SetCells(len(f),numpy_to_vtkIdTypeArray(cs,deep=True));poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(c);l=vtk.vtkStaticCellLocator();l.SetDataSet(poly);l.BuildLocator();return l,poly
rest={}
for a in sr['source']:
 k=a['id']
 if k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
  V=np.fromfile(P0/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P0/f'{k}-faces.bin','<u4').reshape(-1,3);kind='raw-exact'
 else:V=rd(R/'reference',a['files']['rest'],'<f4').astype(float)/S;F=rd(R/'reference',a['files']['faces'],'<u4');kind='stock-reference'
 rest[k]=(locator(V,F),kind)
def ray(point,direction):
 p=point+.03*direction;q=p+45*direction;best=None
 for k,((l,poly),kind) in rest.items():
  t=vtk.reference(0.);x=[0.,0.,0.];pc=[0.,0.,0.];sid=vtk.reference(0);cid=vtk.reference(0)
  if l.IntersectWithLine(p,q,1e-6,t,x,pc,sid,cid):
   dist=float(t)*45+.03
   if dist>=0 and (best is None or dist<best['distanceMm']):best=dict(muscle=k,distanceMm=dist,sourceKind=kind,sourceFace=int(cid))
 return best
views=[(315,1,0,(285,55,535,340)),(270,3,3,(215,40,580,380)),(45,5,6,(270,70,570,340)),(0,7,9,(250,55,550,340))]
rows=[];witnesses=[];montage=Image.new('RGB',(4*380,390),'white');dr=ImageDraw.Draw(montage)
pal={'v60DeltMid':(255,119,55),'v60DeltAnt':(255,212,64),'v60DeltPost':(224,77,168),'v59TrapUpper':(111,220,240),'v59TrapMiddle':(81,172,242),'v59TrapLower':(38,106,170),'v58Levator':(70,210,134),'none':(130,130,130)}
for z0,(yaw,ix,ix0,roi) in enumerate(views):
 f=actual['frames'][ix];base=baseline['frames'][ix0];assert(f['yaw'],f['angle'],f['mode'])==(yaw,135,'candidate');assert all(f[k]==base[k]for k in ['camera','bones','fullPose']);c=f['camera'];rg=f['bones'];p0=next(x for x in sr['poses']if x['angle']==135)
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff)in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,p0['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 geom.update(geom2);geom.update(cand['alpha5']);ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in ras]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));x0,y0,x1,y1=roi
 AR=np.array(Image.open(O2/f'trap-compare-{ix}.png').convert('RGBA'));BR=np.array(Image.open(O0/f'trap-compare-{ix0}.png').convert('RGBA'));assert H(AR[::-1].tobytes())==f['capture']['sha']and H(BR[::-1].tobytes())==base['capture']['sha'];A=AR[y0:y1,x0:x1];B0=BR[y0:y1,x0:x1];mask=beige(A)&valid&(ind<3);new=mask&~beige(B0)
 viewDir=basis(c)[2];cnt=Counter();bynew=Counter();nb=Counter();marks=Image.fromarray(A[:,:,:3]).convert('RGB');md=ImageDraw.Draw(marks);seen=set()
 for y,x in np.argwhere(mask):
  key=(int(y)//4,int(x)//4)
  if key in seen:continue
  seen.add(key);bi=int(ind[y,x]);boneName=names[bi];i=int(ras[bi][0][y,x]);b=ras[bi][2][y,x];V,F=bone[boneName];point=b@V[F[i]];direction=Rotation.from_quat(rg[boneName]['q']).inv().apply(viewDir);direction/=np.linalg.norm(direction);hit=ray(point,direction);k=hit['muscle']if hit else 'none';cnt[k]+=1;nb[boneName]+=1
  if new[y,x]:bynew[k]+=1
  color=pal.get(k,(211,180,230));md.ellipse((x-1,y-1,x+1,y+1),fill=color)
  witnesses.append(dict(yaw=yaw,pixel=[int(x+x0),int(y+y0)],bone=boneName,boneSourceFace=i,bary=b.tolist(),sourcePointMm=point.tolist(),sourceRayDir=direction.tolist(),nearestSourceMuscle=hit,newComparedToStockBase=bool(new[y,x])))
 rows.append(dict(yaw=yaw,actualBeige=int(beige(A).sum()),matchedShoulderBone=int(mask.sum()),matchedNewComparedToStockBase=int(new.sum()),sampled=len(seen),sourceRayNearestMuscle=dict(cnt),newSourceRayNearestMuscle=dict(bynew),matchedBoneSamples=dict(nb)));print(rows[-1],flush=True);marks.thumbnail((360,345));montage.paste(marks,(z0*380,20));dr.text((z0*380+5,3),f'{yaw} source ray clues (colored points)',fill='black')
montage.save(G/'source-ray-bone-exposure2200.jpg',quality=92)
import gzip
(G/'source-ray-bone-exposure2200-witnesses.json.gz').write_bytes(gzip.compress(json.dumps(witnesses,separators=(',',':')).encode(),mtime=0))
(G/'source-ray-bone-exposure2200.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,colorLegend=pal,samples=len(witnesses),releaseReady=False),indent=2))
