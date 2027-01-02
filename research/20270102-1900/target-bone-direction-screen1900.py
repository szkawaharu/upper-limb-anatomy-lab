"""Rank original-source contact parent groups by tiny predicted bilateral
separating shifts at their actual child vertices and nearby other-muscle
contact density. All82 bone source reserve screened; diagnostic point
shifts only, not a field, no material or final contact acceptance."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
OUT=Path('../grid1900/target-bone-screen');OUT.mkdir(exist_ok=True)
s=Path('research/20270102-1900/hybrid-local-joint1900.py').read_text();s=s[:s.index('# Conservative near-pair guard')].replace("self.fa=G/","self.fa=OUT/").replace("self.vp=G/","self.vp=OUT/").replace("out=G/'pairtmp.u32'","out=OUT/'pairtmp.u32'")
exec(compile(s,'fresh-source-target-screen','exec'))
for a in surfaces:a.update(base)
a,b=surfaces[1],surfaces[2];targetInfo=json.load(open(G/'joint-target-selection1900.json'));eligible={(q['parentA'],q['parentB']):q for q in targetInfo['allGroupInfo']if q['maxRequiredMm']<=.15 and q['minFreeA']>.02 and q['minFreeB']>.02}
p=OUT/'pairs.u32';z=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(a.vp),str(a.fa),str(b.vp),str(b.fa),str(p)],text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2);p.unlink()
@lru_cache(None)
def av(i):return a.posedQ(i)
@lru_cache(None)
def bv(i):return b.posedQ(i)
groups={};old=[];new=[];src=[];gid=[]
for i,j in pairs:
 i,j=int(i),int(j);key=(int(a.pa[i]),int(b.pa[j]))
 if key not in eligible:continue
 cl=classifyQ([av(int(v))for v in a.F[i]],[bv(int(v))for v in b.F[j]])[0]
 if cl=='separated':continue
 assert cl!='degenerate';A=a.Y[a.F[i]];B0=b.Y[b.F[j]];gap,axis=sat(A,B0);need=.003-gap
 if key not in groups:groups[key]=len(groups)
 n=groups[key];old.extend(np.r_[A,B0]);new.extend(np.r_[A-axis*need/2,B0+axis*need/2]);src.extend(np.r_[a.X[a.F[i]],b.X[b.F[j]]]);gid.extend([n]*6)
old=np.asarray(old);new=np.asarray(new);src=np.asarray(src);gid=np.asarray(gid);N=len(groups);assert N==len(eligible);hits=np.zeros(N,int);worse=np.zeros(N,int);minD=np.full(N,np.inf);minReserveMargin=np.full(N,np.inf);checks=np.zeros(N,int);unc=np.zeros(N,int)
# All82 near-pose bone directed sample checks.
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bn.update({x['id']:x['file']for x in mm});assert len(bn)==82
for k,fn in bn.items():
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==ix[path.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);q=rig.get(k);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);A=rot.inv().apply(old-bp)+br;B=rot.inv().apply(new-bp)+br;lo=V.min(0)-2;hi=V.max(0)+2;sel=np.flatnonzero(((A>=lo)&(A<=hi)).all(1)|((B>=lo)&(B<=hi)).all(1))
 if not len(sel):continue
 with nd.Mesh(V,F)as M:
  ds,_,_,fs,_=M.query(src[sel],threads=3);d0,_,_,f0,_=M.query(A[sel],threads=3);d1,_,_,f1,_=M.query(B[sel],threads=3)
 res=np.maximum(-ds,0);x=np.maximum(-d0,0)-res;y=np.maximum(-d1,0)-res;g=gid[sel];np.add.at(checks,g,1);np.add.at(hits,g,((x<=.1)&(y>.1)).astype(int));np.add.at(worse,g,((x>.1)&(y>x+.005)).astype(int));np.add.at(unc,g,(((fs!=0)&(abs(ds)>1e-6))|((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6))).astype(int));np.minimum.at(minD,g,d0);np.minimum.at(minReserveMargin,g,.1-x)
# Nearby other-muscle source contact density in existing independent
# exact encoded baseline. Counts source parent pairs (not live clearance).
led=json.load(gzip.open(G/'encoded-census/base1900-ledger.json.gz'));otherA=[];otherB=[]
for q in led:
 if q['A']==a.k and q['B'] not in [a.k,b.k,'v60DeltMid']:otherA.extend(x[0]for x in q.get('parentPairs',[]))
 if q['A']==b.k and q['B'] not in [a.k,b.k,'v60DeltMid']:otherB.extend(x[0]for x in q.get('parentPairs',[]))
oa=a.rawmm[a.Fraw[np.array(otherA,int)]].mean(1);ob=b.rawmm[b.Fraw[np.array(otherB,int)]].mean(1);rows=[]
for key,g in groups.items():
 q=dict(eligible[key]);A0=a.rawmm[a.Fraw[key[0]]].mean(0);B0=b.rawmm[b.Fraw[key[1]]].mean(0);q.update(boneSamples=int(checks[g]),predictedNewBoneAdverse=int(hits[g]),predictedExistingBoneWorse=int(worse[g]),uncertain=int(unc[g]),minPoseBoneSignedMm=float(minD[g])if np.isfinite(minD[g])else None,minReserveMarginMm=float(minReserveMargin[g])if np.isfinite(minReserveMargin[g])else None,otherSourcePairsWithin4mmA=int((np.linalg.norm(oa-A0,axis=1)<4).sum()),otherSourcePairsWithin4mmB=int((np.linalg.norm(ob-B0,axis=1)<4).sum()));rows.append(q)
rows.sort(key=lambda q:(q['predictedNewBoneAdverse']+q['predictedExistingBoneWorse']+q['uncertain'],q['otherSourcePairsWithin4mmA']+q['otherSourcePairsWithin4mmB'],q['maxRequiredMm']))
report=dict(scope=__doc__,rows=rows,eligible=len(rows),releaseReady=False);(G/'target-bone-direction-screen1900.json').write_text(json.dumps(report,indent=2)+'\n')
print('ranked',[(q['parentA'],q['parentB'],q['maxRequiredMm'],q['predictedNewBoneAdverse'],q['predictedExistingBoneWorse'],q['otherSourcePairsWithin4mmA'],q['otherSourcePairsWithin4mmB'])for q in rows[:12]],flush=True)
for a in surfaces:a.rawMesh.close()
