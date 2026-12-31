"""Actual visible shoulder-bone color change attributed to same-camera
CPU front layer and exact pinned source-ray clues. This is not a clinical
coverage requirement, model anatomy proof, or physical-device result.
Compare actual baseline and candidate of one completed ordinary GL1 run."""
from pathlib import Path
import sys
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
# Reuse the identical camera and C++ raster code; paths are explicit verified
# artifact directories, not earlier transient state.
src=src.replace("O=Path('../actual-shared-h6-webkit2130')",f"O=Path({str(root)!r})").replace("P=Path('../grid1400/actual-shared-h6-2100')",f"P=Path({str(Path(sys.argv[3]))!r})").replace("G=Path('../grid2130')",f"G=Path({str(out)!r})")
exec(compile(src,'projection-setup','exec'))
import vtk,gzip
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from collections import Counter
P0=Path('../grid1500/deltoid-raw');assert rr['complete'] and len(rr['frames'])==11
def beige(im):
 r,g,b=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
def locator(v,f):
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(v,'<f8'),deep=True));c=vtk.vtkCellArray();cs=np.ascontiguousarray(np.c_[np.full(len(f),3),f].reshape(-1),np.int64);c.SetCells(len(f),numpy_to_vtkIdTypeArray(cs,deep=True));poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(c);l=vtk.vtkStaticCellLocator();l.SetDataSet(poly);l.BuildLocator();return l,poly
rest={}
for a in sr['source']:
 k=a['id']
 if k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
  V=np.fromfile(P0/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P0/f'{k}-faces.bin','<u4').reshape(-1,3);kind='raw-exact'
 else:V=rd(R/'reference',a['files']['rest'],'<f4').astype(float)/S;F=rd(R/'reference',a['files']['faces'],'<u4').reshape(-1,3);kind='stock-reference'
 rest[k]=(locator(V,F),kind)
def ray(point,direction):
 p=point+.03*direction;q=p+45*direction;best=None
 for k,((l,poly),kind) in rest.items():
  t=vtk.reference(0.);x=[0.,0.,0.];pc=[0.,0.,0.];sid=vtk.reference(0);cid=vtk.reference(0)
  if l.IntersectWithLine(p,q,1e-6,t,x,pc,sid,cid):
   dist=float(t)*45+.03
   if dist>=0 and (best is None or dist<best['distanceMm']):best=dict(muscle=k,distanceMm=dist,sourceKind=kind,sourceFace=int(cid))
 return best
def label(i,valid):return names[int(i)] if valid else 'background'
pal={'v60DeltMid':(255,119,55),'v60DeltAnt':(255,212,64),'v60DeltPost':(224,77,168),'v59TrapUpper':(111,220,240),'v59TrapMiddle':(81,172,242),'v59TrapLower':(38,106,170),'v58Levator':(70,210,134),'none':(130,130,130)}
views=[(315,0,(285,55,535,340)),(270,2,(215,40,580,380)),(45,4,(270,70,570,340)),(0,6,(250,55,550,340))];rows=[];witnesses=[];guideRows=[]
guide=json.load(open('../grid2200/ray-safe-guide10mm2200.json'))['rows']
montage=Image.new('RGB',(4*380,390),'white');dr=ImageDraw.Draw(montage)
for zz,(yaw,ix,roi) in enumerate(views):
 b=rr['frames'][ix];f=rr['frames'][ix+1];assert(b['angle'],b['yaw'],b['mode'])==(135,yaw,'joint')and(f['angle'],f['yaw'],f['mode'])==(135,yaw,'candidate');assert all(f[k]==b[k]for k in ['camera','bones','fullPose','visible']);c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff) in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 geom.update(geom2);g0=dict(geom);g1=dict(geom);g0.update({mid:payload(mid,'joint'),post:payload(post,'guard')});g1.update({mid:payload(mid,'candidate'),post:payload(post,'candidate')})
 a0=[fast(*g0[k],roi,c)for k in names];a1=[fast(*g1[k],roi,c)for k in names];z0=np.stack([q[1]for q in a0]);z1=np.stack([q[1]for q in a1]);i0=z0.argmax(0);i1=z1.argmax(0);v0=np.isfinite(z0.max(0));v1=np.isfinite(z1.max(0));x0,y0,x1,y1=roi
 AR=np.array(Image.open(O/f'trap-compare-{ix+1}.png').convert('RGBA'));BR=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(AR[::-1].tobytes())==f['capture']['sha']and H(BR[::-1].tobytes())==b['capture']['sha'];A=AR[y0:y1,x0:x1];B=BR[y0:y1,x0:x1];a=beige(A);b0=beige(B);m0=b0&v0&(i0<3);m1=a&v1&(i1<3);remove=b0&~a;add=a&~b0
 matches=remove&m0&v1&(i1>=3);newmatches=add&m1&v0&(i0>=3);byRemoved=Counter(label(i1[y,x],v1[y,x])for y,x in np.argwhere(matches));byAdded=Counter(label(i0[y,x],v0[y,x])for y,x in np.argwhere(newmatches))
 # Source ray attribution for still-visible bone, with stable 4px sampling.
 view=basis(c)[2];cnt=Counter();nb=Counter();seen=set();marks=Image.fromarray(A[:,:,:3]).convert('RGB');md=ImageDraw.Draw(marks)
 def witness(y,x,ras,ind):
  bi=int(ind[y,x]);bn=names[bi];fi=int(ras[bi][0][y,x]);bc=ras[bi][2][y,x];V,F=bone[bn];p=bc@V[F[fi]];direction=Rotation.from_quat(rg[bn]['q']).inv().apply(view);direction/=np.linalg.norm(direction);hit=ray(p,direction);return bn,fi,bc,p,direction,hit
 for y,x in np.argwhere(m1):
  key=(int(y)//4,int(x)//4)
  if key in seen:continue
  seen.add(key);bn,fi,bc,p,d,hit=witness(y,x,a1,i1);k=hit['muscle'] if hit else 'none';cnt[k]+=1;nb[bn]+=1;md.ellipse((x-1,y-1,x+1,y+1),fill=pal.get(k,(211,180,230)));witnesses.append(dict(yaw=yaw,pixel=[int(x+x0),int(y+y0)],bone=bn,boneSourceFace=fi,bary=bc.tolist(),sourcePointMm=p.tolist(),sourceRayDir=d.tolist(),nearestSourceMuscle=hit))
 # Color actual removed bone-to-muscle matches green on diagnostic copy.
 for y,x in np.argwhere(matches):md.point((int(x),int(y)),fill=(55,255,105))
 for y,x in np.argwhere(newmatches):md.point((int(x),int(y)),fill=(255,40,40))
 if yaw==45:
  for j,q in enumerate(guide):
   x,y=q['pixel'][0]-x0,q['pixel'][1]-y0
   if not(0<=x<m1.shape[1] and 0<=y<m1.shape[0]):continue
   # Exact old center, and a 2px neighborhood to avoid a one-pixel raster inference.
   near=m1[max(y-2,0):y+3,max(x-2,0):x+3]
   guideRows.append(dict(index=j,muscle=q['muscle'],pixel=q['pixel'],beforeMatched=bool(m0[y,x]),afterMatched=bool(m1[y,x]),afterNearbyMatched=int(near.sum())))
 rows.append(dict(yaw=yaw,actualBeigeBefore=int(b0.sum()),actualBeigeAfter=int(a.sum()),matchedBoneBefore=int(m0.sum()),matchedBoneAfter=int(m1.sum()),actualRemovedBeige=int(remove.sum()),actualAddedBeige=int(add.sum()),matchedRemovedBoneToMuscle=int(matches.sum()),matchedAddedMuscleToBone=int(newmatches.sum()),removedByCandidateMuscle=dict(byRemoved),addedAfterBaselineMuscle=dict(byAdded),sourceRayRemainingSample=dict(cnt),boneSamples=dict(nb)));print(rows[-1],flush=True)
 marks.thumbnail((360,345));montage.paste(marks,(zz*380,20));dr.text((zz*380+5,3),f'{yaw} matched green removal, red addition',fill='black')
montage.save(out/'source-attribution2300.jpg',quality=92)
(out/'source-attribution-witnesses2300.json.gz').write_bytes(gzip.compress(json.dumps(witnesses,separators=(',',':')).encode(),mtime=0))
(out/'source-attribution2300.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,priorGuideVisibility=guideRows,samples=len(witnesses),releaseReady=False),indent=2))
