"""Independent CPU orthographic source-supported ROI diagnostic on exact
90° original and guarded candidate geometry; not actual GPU or anatomy
acceptance."""
from pathlib import Path
s=Path('research/four90-shoulder-provenance0330.py').read_text().replace("actual=Path('../four90-original')","actual=Path('../../recover0330/four90-original')")
exec(compile(s[:s.index("modes={'stock'")],'prior visual source','exec'))
O=Path('/tmp/shoulder0400');baseShape=np.load(O/'trap-edge-guarded-0.75-0400.npz');q=np.load(R/'20261230-0330/shoulder-provenance0330.npz');r=json.load(open(O/'source-ray0400.json'))['rows'];src52=np.array([x['bone']=='clavicle' and x.get('neutralFirstCrossMm',1e5)<=20 for x in r]);src73=np.array([x['bone']=='clavicle' and x['neutralRayCrossings']>0 for x in r]);assert src52.sum()==52 and src73.sum()==73
# Actual coordinate matched four variants. Keep all other three native meshes fixed.
def do(raster):
 zbuf=near.copy();lab=np.full((h,w),-1,int);face=np.full((h,w),-1,int)
 for j,k in enumerate(idsName):
  zz,ff,pp=raster[k];ok=zz>zbuf;zbuf[ok]=zz[ok];lab[ok]=j;face[ok]=ff[ok]
 return lab,face,zbuf
modes={'stock':base,'prior-four':base|rep};other=base|rep
# Exact guarded deltoid static candidate alongside trap variants.
dm=np.load(R/'20261230-0330/edge-guarded-delta0330.npz')
for k,n in [('mid','v60DeltMid'),('post','v60DeltPost')]:
 V0,F0=native[n];v=V0.copy();v[dm[k+'Index']]=dm[k+'Position'].astype(float);other[n]=raster_mesh(v,F0)
files=['trap-edge-guarded-0.75-0400.npz','divfree-repaired-0.15-0400.npz','divfree075-repaired-0.15-0400.npz','divfree100-repaired-0.35-0400.npz']
V,F=native['v59TrapUpper']
for n in files:
 d=np.load(O/n);v=V.copy();v[d['index']]=d['position'].astype(float);modes[n]=other|{'v59TrapUpper':raster_mesh(v,F)}
out=[];pixels=q['pixel'];boneids=[idsName.index(k)for k in bones]
for k,rast in modes.items():
 lab,face,z=do(rast);bmask=np.isin(lab,boneids);observed=bmask[pixels[:,0],pixels[:,1]];trap=lab==idsName.index('v59TrapUpper')
 row={'mode':k,'visibleBonePixels':int(bmask.sum()),'boneByID':{k:int((lab==idsName.index(k)).sum())for k in bones},'stillExposedAll906':int(observed.sum()),'stillExposedSource52':int(observed[src52].sum()),'stillExposedSource73':int(observed[src73].sum()),'nowTrapSource52':int(trap[pixels[src52,0],pixels[src52,1]].sum())}
 out.append(row);print(json.dumps(row),flush=True)
(O/'cpu-visual-strong0400.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
