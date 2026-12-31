"""Soft, symmetric, source-proximity correspondence across disconnected LAT charts.
Use source mesh closest points (not posed nearest points), sample at fixed world
voxel size, exclude exact seams, and retain all original owner constraints.
At a correspondence (a,b), match the two charts' *mean near-interface map*
while allowing local material deformation. This is not a tissue attachment,
contact-clearance condition, or medical claim. Poses still need exact audits.
"""
import itertools,json,hashlib
from pathlib import Path
import numpy as np,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
def make(g,out):
    pts=g.X; faces=g.F
    def mesh(c):
        ix=np.flatnonzero(g.grp==c);f=faces[g.grp[faces[:,0]]==c]
        f=np.searchsorted(ix,f);p=vtk.vtkPoints();p.SetData(numpy_to_vtk(pts[ix],deep=True))
        cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(f.astype(np.int64).ravel(),deep=True))
        poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(cells)
        loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();return loc,poly
    poly={c:mesh(c)for c in [0,7,8]};groups=[];A=[];B=[];reports=[]
    for a,b in itertools.permutations([0,7,8],2):
        # Representatives of approximately uniform source voxels, not density-
        # weighted source vertices. Include both directions.
        ix=np.flatnonzero(g.grp==a);v=pts[ix];vox=np.floor(v/2.0).astype(np.int64)
        _,first=np.unique(vox,axis=0,return_index=True)
        v=v[first];p2=pts[g.grp==b];mask=((v>=p2.min(0)-4)&(v<=p2.max(0)+4)).all(1);v=v[mask]
        loc,_=poly[b];cell=vtk.vtkGenericCell()
        near=np.empty_like(v);dist=np.empty(len(v))
        for k,x in enumerate(v):
            q=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d=vtk.reference(0.)
            loc.FindClosestPoint(x,q,cell,ci,si,d);near[k]=q;dist[k]=float(d)**.5
        good=(dist>=.025)&(dist<=4)
        x,y=v[good],near[good]
        if a>b:x,y=y,x
        A.extend(x);B.extend(y);groups.extend([[min(a,b),max(a,b)]]*len(x));reports.append({'sourceGroup':a,'targetGroup':b,'sampled':int(len(v)),'insideGap':int(good.sum()),'medianGapMm':float(np.median(dist[good]))})
    A=np.asarray(A);B=np.asarray(B);groups=np.asarray(groups);z=np.linalg.norm(A-B,axis=1)
    # A source gap from another group is not declared a physical attachment.
    # Weight by smooth compact support, with a modest floor for 4mm range.
    w=np.maximum(.15,(1-z/5)**2)
    np.savez_compressed(out,groups=groups,a=A,b=B,weights=w)
    return {'scope':__doc__,'rows':reports,'correspondences':len(A),'minGapMm':float(z.min()),'medianGapMm':float(np.median(z)),'maxGapMm':float(z.max()),'fieldSHA':hashlib.sha256(Path(out).read_bytes()).hexdigest()}
class Coupling:
    def __init__(self,m,archive):
        self.m=m;x=np.load(archive);self.groups=x['groups'];self.weights=x['weights'];self.maps={}
        self.X1=x['a'];self.X2=x['b']
        for c,ch in m.charts.items():
            r,s=np.where(self.groups==c);x1=self.X1[r];x2=self.X2[r]
            j1,w1=m.g.weights(x1,ch.lo,ch.n,ch.h);j2,w2=m.g.weights(x2,ch.lo,ch.n,ch.h)
            self.maps[c]=(r,s,j1,w1,j2,w2)
    def measure(self,Y,grad=False):
        z=np.zeros((len(self.groups),2,3));g={}
        for c,(r,s,j,w,k,v) in self.maps.items():
            z[r,s]=.5*(np.einsum('ij,ijk->ik',w,Y[c][j])+np.einsum('ij,ijk->ik',v,Y[c][k]))
        d=z[:,0]-z[:,1];d2=np.linalg.norm(d,axis=1)**2
        loss=float(self.weights@d2)
        report={'samples':len(d),'RMSmm':float(np.sqrt(d2.mean())),'weightedLoss':loss,'medianMm':float(np.sqrt(np.median(d2))),'p95Mm':float(np.sqrt(np.quantile(d2,.95))),'rows':[]}
        for a,b in [(0,7),(0,8),(7,8)]:
            sel=(self.groups==[a,b]).all(1);report['rows'].append({'groups':[a,b],'n':int(sel.sum()),'medianMm':float(np.sqrt(np.median(d2[sel]))),'p95Mm':float(np.sqrt(np.quantile(d2[sel],.95)))})
        if grad:
            D=d*self.weights[:,None]
            for c,(r,s,j,w,k,v) in self.maps.items():
                dc=D[r]*(1-2*s[:,None]);g[c]=self.m.charts[c].scatter(j,w,dc)+self.m.charts[c].scatter(k,v,dc)
        return report,g
if __name__=='__main__':
    import importlib.util
    p='research/20261231-1000/component-grid1000.py';s=importlib.util.spec_from_file_location('g',p);g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
    out=Path('../grid1130/source-coupling1130.npz');r=make(g,out)
    out.with_suffix('.json').write_text(json.dumps(r,indent=2));print(r)
