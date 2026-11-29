"""Independent static triangle separation audit including coplanar pairs.
For disjoint topology use separating-axis candidates (face normals, all
edge-edge crosses, in-plane edge normals). Shared topology is evaluated
separately: detect non-coplanar intersections outside the shared feature and
coplanar positive-area overlap. Floating-point numerical screen, not CCD."""
import os,json
from pathlib import Path
import numpy as np
from rtree.index import Index,Property
from surface_crossing_screen import screen

EPS=1e-9 # source mm, numerical tolerance, not tissue clearance
def coplanar_area(A,B,n):
    # Clip A against the three oriented halfplanes of B after projection
    # onto a stable orthonormal basis of the common plane.
    e=B[1]-B[0];e=e/np.linalg.norm(e);v=np.cross(n,e)
    a=(A-B[0])@np.stack([e,v],axis=1)
    b=(B-B[0])@np.stack([e,v],axis=1)
    cross=lambda u,w:u[0]*w[1]-u[1]*w[0]
    if cross(b[1]-b[0],b[2]-b[0])<0:b=b[::-1]
    poly=list(a)
    for i in range(3):
        start=b[i];edge=b[(i+1)%3]-start
        if not poly:return 0.
        new=[]
        for p,q in zip(poly,poly[1:]+poly[:1]):
            x=cross(edge,p-start);y=cross(edge,q-start)
            if x>=0:new.append(p)
            if (x<0)!=(y<0):new.append(p+(q-p)*(x/(x-y)))
        poly=new
    return abs(sum(cross(p,q) for p,q in zip(poly,poly[1:]+poly[:1])))*.5 if len(poly)>=3 else 0.

def finite_hits(A,B):
    e1=B[1]-B[0];e2=B[2]-B[0];normal=np.cross(e1,e2)
    points=[]
    for p,q in zip(A,np.roll(A,-1,axis=0)):
        d=q-p;den=normal@d
        if abs(den)<=1e-12*np.linalg.norm(normal)*np.linalg.norm(d):continue
        t=(normal@(B[0]-p))/den
        if not -1e-10<=t<=1+1e-10:continue
        x=p+t*d
        # Barycentric coordinates in the actual plane.
        E=np.stack([e1,e2],axis=1)
        u=np.linalg.lstsq(E,x-B[0],rcond=None)[0]
        if u.min()>=-1e-10 and u.sum()<=1+1e-10:points.append(x)
    return points

def shared_pair(A,B,shared):
    na=np.cross(A[1]-A[0],A[2]-A[0]);nb=np.cross(B[1]-B[0],B[2]-B[0])
    na=na/np.linalg.norm(na);nb=nb/np.linalg.norm(nb)
    coplanar=(np.linalg.norm(np.cross(na,nb))<=1e-9 and np.max(abs((B-A[0])@na))<=EPS)
    if coplanar:
        area=coplanar_area(A,B,na)
        # Absolute tiny tolerance and relative roundoff scale.
        return area>max(1e-14,1e-10*min(np.linalg.norm(np.cross(A[1]-A[0],A[2]-A[0])),np.linalg.norm(np.cross(B[1]-B[0],B[2]-B[0])))),True,area
    hits=finite_hits(A,B)+finite_hits(B,A)
    distance=0.
    for x in hits:
        if len(shared)==1:d=np.linalg.norm(x-shared[0])
        else:
            e=shared[1]-shared[0];t=np.clip((x-shared[0])@e/(e@e),0,1)
            d=np.linalg.norm(x-shared[0]-t*e)
        distance=max(distance,float(d))
    return distance>EPS,False,distance

def sat_batch(A,B):
    ea=np.roll(A,-1,axis=1)-A;eb=np.roll(B,-1,axis=1)-B
    na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
    axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1)
    norms=np.linalg.norm(axes,axis=2)
    unit=np.divide(axes,norms[:,:,None],out=np.zeros_like(axes),where=norms[:,:,None]>1e-18)
    # Center each pair for projection accuracy.
    origin=A[:,0,None];a=np.einsum('nvi,nki->nvk',A-origin,unit);b=np.einsum('nvi,nki->nvk',B-origin,unit)
    gaps=np.maximum(b.min(1)-a.max(1),a.min(1)-b.max(1))
    gap=np.where(norms>1e-18,gaps,-np.inf).max(1)
    return gap<=EPS,gap

def audit(points,faces):
    tri=points[faces];lo=tri.min(1);hi=tri.max(1)
    assert np.all(np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)>0)
    prop=Property();prop.dimension=3
    tree=Index(((i,tuple(np.r_[lo[i],hi[i]]),None) for i in range(len(tri))),properties=prop)
    nonadj=[];adj=[];coplanar_adj=0;checked=[0,0];batch=[]
    def consume(rows):
        nonlocal coplanar_adj
        if not rows:return
        ij=np.array(rows);shared=np.any(faces[ij[:,0],:,None]==faces[ij[:,1],None,:],axis=(1,2))
        distinct=ij[~shared];checked[0]+=len(distinct)
        if len(distinct):
            hit,gap=sat_batch(tri[distinct[:,0]],tri[distinct[:,1]])
            nonadj.extend({'pair':pair.tolist(),'maxSeparatingGapMm':float(g)} for pair,g in zip(distinct[hit],gap[hit]))
        for i,j in ij[shared]:
            ids=np.intersect1d(faces[i],faces[j]);assert len(ids) in (1,2)
            checked[1]+=1
            bad,flat,measure=shared_pair(tri[i],tri[j],points[ids])
            coplanar_adj+=int(flat)
            if bad:adj.append({'pair':[int(i),int(j)],'sharedVertices':ids.tolist(),'coplanar':flat,'overlapAreaMm2OrDistanceMm':measure})
    for i in range(len(tri)):
        batch.extend((i,j) for j in tree.intersection(tuple(np.r_[lo[i]-EPS,hi[i]+EPS])) if j>i)
        if len(batch)>=4096:consume(batch);batch=[]
    consume(batch);tree.close()
    legacy,_=screen(points,faces)
    return {'nonadjacentCandidates':checked[0],'adjacentCandidates':checked[1],'coplanarAdjacentCandidates':coplanar_adj,'nonadjacentTouchOrOverlapCandidates':nonadj,'adjacentBeyondSharedFeatureCandidates':adj,'legacyCrossings':sorted(legacy)}

def synthetic():
    A=np.array([[0.,0,0],[1,0,0],[0,1,0]])
    B=np.array([[.2,.2,0],[.7,.2,0],[.2,.7,0]])
    assert sat_batch(A[None],B[None])[0][0]
    assert not sat_batch(A[None],(B+[0,0,.01])[None])[0][0]
    C=np.array([[0.,0,0],[1,0,0],[.2,-.2,0]])
    assert not shared_pair(A,C,A[:2])[0]
    D=np.array([[0.,0,0],[1,0,0],[.2,.2,0]])
    assert shared_pair(A,D,A[:2])[0]
    E=np.array([[0.,0,0],[.2,.2,-1],[.2,.2,1]])
    assert shared_pair(A,E,A[:1])[0]
    F=np.array([[0.,0,0],[-1,0,1],[0,-1,1]])
    assert not shared_pair(A,F,A[:1])[0]
    print('PASS triangle audit: coplanar overlap, distinct parallel planes, shared edge, shared vertex crossing',flush=True)
synthetic()
a=np.load(os.environ['QA_CHECKPOINT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
rest=a['rest'];now=a['nodes'];faces=a['faces']
base=audit(rest,faces);posed=audit(now,faces)
def pairs(d,key):return {tuple(v['pair']) for v in d[key]}
report={'index':int(a['index']),'baseline':base,'posed':posed,'newNonadjacentTouchOrOverlap':sorted(pairs(posed,'nonadjacentTouchOrOverlapCandidates')-pairs(base,'nonadjacentTouchOrOverlapCandidates')),'newAdjacentBeyondSharedFeature':sorted(pairs(posed,'adjacentBeyondSharedFeatureCandidates')-pairs(base,'adjacentBeyondSharedFeatureCandidates')),'staticNumericalScreenOnly':True,'continuousCollisionCertified':False,'productAccepted':False}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_TRIANGLE_AUDIT '+json.dumps({'index':report['index'],'baselineNonadjacent':len(base['nonadjacentTouchOrOverlapCandidates']),'posedNonadjacent':len(posed['nonadjacentTouchOrOverlapCandidates']),'baselineAdjacent':len(base['adjacentBeyondSharedFeatureCandidates']),'posedAdjacent':len(posed['adjacentBeyondSharedFeatureCandidates']),'newNonadjacent':len(report['newNonadjacentTouchOrOverlap']),'newAdjacent':len(report['newAdjacentBeyondSharedFeature']),'newNonadjacentPairs':report['newNonadjacentTouchOrOverlap'][:20],'newAdjacentPairs':report['newAdjacentBeyondSharedFeature'][:20]}),flush=True)
