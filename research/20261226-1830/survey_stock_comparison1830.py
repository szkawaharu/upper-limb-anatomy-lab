"""Actual renderer CPU reference stock vs corrected native trap, all source-matched
triangles. Static pair diagnostics, not absolute penetration or clinical claim."""
import p90_native_guard80
from pec_chart2030 import *
import vtk,struct,subprocess
O=P('recovery1226-1830/work');D=O/'p90-stock-comparison';p=D/'receipt.json';r=J(p);assert r['allPassed'];c=PecChart(P('recovery1226-1730/work/next80/1730-p90-trap-0-80-final-joined.npz'))
src=P('recovery2230/work/chest_cross_disjoint2230.py').read_text();exec(compile(src[src.index("mod=P("):src.index('pairs=[(k,j)')],'native guard','exec'))
def actual(a,b,F,G):
 ij=broad(a,a,b,b,F,G,np.zeros(len(a)),np.zeros(len(b)));hit=set();uncertain=set()
 for k in range(0,len(ij),4096):
  q=ij[k:k+4096];A=a[F[q[:,0]]];B=b[G[q[:,1]]];res,_=cert(A,A,B,B,max_depth=0)
  for l in res:
   i,j=map(int,q[l]);(hit if vtk.vtkTriangle.TrianglesIntersect(*A[l].tolist(),*B[l].tolist()) else uncertain).add((i,j))
 return hit,uncertain,len(ij)
def read(f,dt):
 p=D/f['name'];assert H(p)==f['SHA'];return np.fromfile(p,dt)
t0=r['rows'][0]['files']['v59TrapUpper']
X=read(t0['rest'],'<f4').reshape(-1,3).astype(float)/s; F=read(t0['faces'],'<u4').reshape(-1,3).astype(int)
assert len(F)>0 and F.max()<len(X)
# Stock trap is coarser than the native repaired mesh. Compare their hits
# on identically indexed neighbor triangles, not incompatible trap face IDs.
rows=[]
for name in r['rows'][0]['files']:
 if name=='v59TrapUpper':continue
 first=r['rows'][0]['files'][name];Y=read(first['rest'],'<f4').reshape(-1,3).astype(float)/s;G=read(first['faces'],'<u4').reshape(-1,3).astype(int)
 base,unc,broad0=actual(c.X,Y,c.F,G);bstock,ustock,_=actual(X,Y,F,G);baseN={j for i,j in base};baseS={j for i,j in bstock};area=N(np.cross(Y[G[:,1]]-Y[G[:,0]],Y[G[:,2]]-Y[G[:,0]]))*.5
 w=lambda ids:float(area[list(ids)].sum()) if ids else 0.
 rr=dict(neighbor=name,nativeSourcePairs=len(base),stockSourcePairs=len(bstock),nativeSourceNeighborFaces=len(baseN),stockSourceNeighborFaces=len(baseS),nativeSourceAreaMm2=w(baseN),stockSourceAreaMm2=w(baseS),sourceUnresolved=len(unc)+len(ustock),poses=[])
 for row in r['rows']:
  e=row['angle'];st=round(e*32);neigh=read(row['files'][name]['positions'],'<f4').reshape(-1,3).astype(float)/s;stock=read(row['files']['v59TrapUpper']['positions'],'<f4').reshape(-1,3).astype(float)/s;can=c.world(st)
  x,y,nb=actual(stock,neigh,F,G);a,b,n=actual(can,neigh,c.F,G)
  xs={j for i,j in x};an={j for i,j in a};added=an-xs;removed=xs-an;srcAdded=an-baseN;stockAdded=xs-baseS
  out=dict(elev=e,stockPairs=len(x),nativePairs=len(a),stockNeighborFaces=len(xs),nativeNeighborFaces=len(an),stockNeighborAreaMm2=w(xs),nativeNeighborAreaMm2=w(an),addedNeighborFaces=len(added),removedNeighborFaces=len(removed),addedAreaMm2=w(added),removedAreaMm2=w(removed),stockVsOwnSourceFaces=len(stockAdded),stockVsSourceAreaMm2=w(stockAdded),nativeVsOwnSourceFaces=len(srcAdded),nativeVsSourceAreaMm2=w(srcAdded),stockUncertain=len(y),nativeUncertain=len(b),nativeBroad=n,stockBroad=nb)
  rr['poses'].append(out);print(name,out,flush=True)
 rows.append(rr);(O/'1830-p90-stock-v-native-mutual.json').write_text(json.dumps(dict(scope=__doc__,nativeSHA=H(c.path),stockReceiptSHA=H(p),comparisonMetric='Affected common neighbor triangles and source area; stock/native trap tessellation is different, raw pair counts not comparable.',stockTrapTriangles=len(F),nativeTrapTriangles=len(c.F),rows=rows),indent=2))
