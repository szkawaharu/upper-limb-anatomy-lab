"""Research-only multi-part silhouette gap targets from ordinary stock and posed
mesh projections. Screen-space coverage is not anatomical accuracy. Output
is a proposed guide, never a validated mesh or a rendering-only overlay."""
from __future__ import annotations
import numpy as np
from scipy.ndimage import distance_transform_edt

def raster_parts(parts, roi):
    """Pixel-center z-buffer and owning face from projected (x,y,z) arrays.
    Each part is (vertices, triangles). Smaller projected z is nearer."""
    x0,y0,x1,y1=map(int,roi)
    depth=np.full((y1-y0,x1-x0),np.inf)
    owner=np.full(depth.shape,-1,np.int32);face=np.full(depth.shape,-1,np.int32)
    for j,(xy,faces) in enumerate(parts):
        for i,t in enumerate(np.asarray(xy)[np.asarray(faces)]):
            lo=np.maximum(np.floor(t[:,:2].min(0)).astype(int),[x0,y0]);hi=np.minimum(np.ceil(t[:,:2].max(0)).astype(int)+1,[x1,y1])
            if np.any(lo>=hi):continue
            u=t[1]-t[0];v=t[2]-t[0];det=u[0]*v[1]-u[1]*v[0]
            if abs(det)<1e-12:continue
            xx,yy=np.meshgrid(np.arange(lo[0],hi[0])+.5,np.arange(lo[1],hi[1])+.5);dx=xx-t[0,0];dy=yy-t[0,1];a=(dx*v[1]-dy*v[0])/det;b=(u[0]*dy-u[1]*dx)/det;z=t[0,2]+a*u[2]+b*v[2]
            s=np.s_[lo[1]-y0:hi[1]-y0,lo[0]-x0:hi[0]-x0]
            hit=(a>=-1e-8)&(b>=-1e-8)&(a+b<=1+1e-8)&(z<depth[s])
            depth[s][hit]=z[hit];owner[s][hit]=j;face[s][hit]=i
    return owner,face,depth

def boundary_targets(stock, current, current_faces, valid_pixels=None,max_distance=25.,max_shift=15.):
    """Assign missing stock pixels to nearest currently visible boundary in the
    same part, only if close enough. Returns per-vertex 2D soft shifts and
    support counts, not a guarantee of correspondence or coverage.
    valid_pixels optionally intersects a matched observed-image defect mask."""
    so,_,_=stock;co,cf,_=current
    if so.shape!=co.shape:raise ValueError("image shapes")
    missing=(so>=0)&(co<0)
    if valid_pixels is not None:
        if valid_pixels.shape!=missing.shape:raise ValueError("image shapes")
        missing &=valid_pixels
    targets=[];stats=[]
    for k,(faces,nverts) in enumerate(current_faces):
        faces=np.asarray(faces);mask=co==k;ys,xs=np.where(missing&(so==k))
        sums=np.zeros((nverts,2));weights=np.zeros(nverts)
        if mask.any() and len(xs):
            distances,nearest=distance_transform_edt(~mask,return_indices=True)
            ds=distances[ys,xs];ny=nearest[0,ys,xs];nx=nearest[1,ys,xs]
            use=(ds<=max_distance)&(cf[ny,nx]>=0)
            ds=ds[use];ny=ny[use];nx=nx[use];ys0=ys[use];xs0=xs[use]
            if len(ds):
                v=np.column_stack([xs0-nx,ys0-ny]).astype(float);v*=np.minimum(1,max_shift/np.maximum(ds,1.e-12))[:,None]
                w=np.exp(-ds/max_distance);ids=faces[cf[ny,nx]]
                for c in range(3):
                    np.add.at(sums,ids[:,c],w[:,None]*v)
                    np.add.at(weights,ids[:,c],w)
        else:use=np.zeros(len(xs),bool);ds=np.array([])
        nonzero=weights>0;sums[nonzero]/=weights[nonzero,None]
        targets.append((sums,weights));stats.append(dict(part=k,missingPixels=len(xs),supportedPixels=int(use.sum()),vertices=int(nonzero.sum()),maxGap=float(ds.max())if len(ds)else None))
    return targets,stats

def pixel_affine(pv,model,width,height,world_scale):
    """Jacobian for orthographic renderer; reject perspective assumptions."""
    M=np.asarray(pv,float).reshape(4,4,order='F')@np.asarray(model,float).reshape(4,4,order='F')
    if np.max(np.abs(M[3,:3]))>1.e-12 or abs(M[3,3])<1.e-12:raise ValueError("not orthographic")
    return np.diag([width/2,-height/2])@M[:2,:3]*world_scale/M[3,3]
