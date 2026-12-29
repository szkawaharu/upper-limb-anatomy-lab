"""Verify pinned source anatomy of triceps with original cuff neighbors; not a posed mesh."""
import hashlib,json,subprocess,pathlib,collections,re
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
root=pathlib.Path("test-results/v077-triceps-neighbors-1000");root.mkdir(parents=True,exist_ok=True)
repo=pathlib.Path("/tmp/v077-triceps-source-neighbors");repo.mkdir(exist_ok=True)
origin="https://github.com/Kevin-Mattheus-Moerman/BodyParts3D.git";rev="2c83c698788cff57f6317bddcf712e7acfbea7d8";prefix="assets/BodyParts3D_data/stl"
def git(*a):return subprocess.check_output(("git","-C",str(repo),*a))
git("init","-q");git("remote","add","origin",origin);git("config","remote.origin.promisor","true");git("config","remote.origin.partialclonefilter","blob:none");git("-c","protocol.version=2","fetch","--no-tags","--depth=1","--filter=blob:none","origin",rev)
assert git("rev-parse","FETCH_HEAD").decode().strip()==rev
tree=git("ls-tree","-r",rev).decode().splitlines();paths={x.split("\t",1)[1]:x.split("\t",1)[0].split()[2] for x in tree if "\t" in x}
def data(path):
    raw=git("show",f"{rev}:{path}");assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==paths[path];return raw
metadata=data("assets/BodyParts3D_data/composite_parts.txt").decode(errors="replace")
labels={}
for line in metadata.splitlines():
    split=line.split("\t")
    for i in range(0,len(split)-1,2):
        if re.fullmatch("FMA[0-9]+",split[i]):labels.setdefault(split[i],set()).add(split[i+1].lower())
catalog={}
for query in ["teres minor","infraspinatus","supraspinatus","teres major","subscapularis"]:
    ans={k:sorted(v) for k,v in labels.items() if any("right" in x and query in x for x in v) and f"{prefix}/{k}.stl" in paths}
    print("CUFF_MAPPING",query,json.dumps(ans));catalog[query]=ans
    exact={k:v for k,v in ans.items() if any(x in ("right "+query,"right "+query+" muscle",query+" of right side",query+" of right upper limb",query+" of right arm") for x in v)}
    if len(ans)==1:catalog[query]=next(iter(ans))
    elif len(exact)==1:catalog[query]=next(iter(exact))
    else:catalog[query]=None
ids=["FMA37695","FMA37697","FMA37699",*filter(None,catalog.values())];ids=list(dict.fromkeys(ids))
parts={};pts={};components={}
for k in ids:
    path=f"{prefix}/{k}.stl";raw=data(path);(root/(k+".stl")).write_bytes(raw)
    r=vtk.vtkSTLReader();r.SetFileName(str(root/(k+".stl")));r.MergingOn();r.Update()
    poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());parts[k]=poly
    p=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);pts[k]=p
    c=vtk.vtkPolyDataConnectivityFilter();c.SetInputData(poly);c.SetExtractionModeToAllRegions();c.Update();n=c.GetNumberOfExtractedRegions()
    rows=[];pieces=[]
    for j in range(n):
        q=vtk.vtkPolyDataConnectivityFilter();q.SetInputData(poly);q.SetExtractionModeToSpecifiedRegions();q.AddSpecifiedRegion(j);q.Update()
        cl=vtk.vtkCleanPolyData();cl.SetInputConnection(q.GetOutputPort());cl.PointMergingOn();cl.Update()
        piece=vtk.vtkPolyData();piece.DeepCopy(cl.GetOutput());pieces.append(piece)
        v=vtk_to_numpy(piece.GetPoints().GetData()).astype(float);f=vtk_to_numpy(piece.GetPolys().GetConnectivityArray()).reshape(-1,3)
        signed=float(np.einsum("ij,ij->i",v[f[:,0]],np.cross(v[f[:,1]],v[f[:,2]])).sum()/6)
        # Translation-invariant determinant with local centroid, stable cancellation for tiny components.
        w=v-v.mean(0);local=float(np.einsum("ij,ij->i",w[f[:,0]],np.cross(w[f[:,1]],w[f[:,2]])).sum()/6)
        area=np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1).sum()/2
        rows.append({"component":j,"vertices":len(v),"faces":len(f),"areaMm2":float(area),"signedVolume":signed,"localSignedVolume":local,"min":v.min(0).tolist(),"max":v.max(0).tolist()})
    major=max(range(n),key=lambda j:abs(rows[j]["localSignedVolume"]));components[k]=(pieces,major)
    print("COMPONENTS",k,json.dumps({"labels":sorted(labels.get(k,[])),"sha256":hashlib.sha256(raw).hexdigest(),"blob":paths[path],"components":rows,"largest":major}))
def dist(poly,points):
    d=vtk.vtkImplicitPolyDataDistance();d.SetInput(poly);return np.array([d.EvaluateFunction(v) for v in points])
def parity(poly,points):
    pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(points,deep=True));cloud=vtk.vtkPolyData();cloud.SetPoints(pp)
    sel=vtk.vtkSelectEnclosedPoints();sel.SetInputData(cloud);sel.SetSurfaceData(poly);sel.SetTolerance(1e-8);sel.CheckSurfaceOn();sel.Update()
    arr=sel.GetOutput().GetPointData().GetArray("SelectedPoints")
    if arr is None: return None
    return vtk_to_numpy(arr).astype(bool)
records=[]
for i in ids:
    for j in ids:
        if i==j or not (i.startswith("FMA376") or j.startswith("FMA376")):continue
        x=pts[i];piece,major=components[j];p=piece[major]
        d=dist(parts[j],x);dm=dist(p,x);inside=parity(p,x)
        r={"from":i,"to":j,"vertices":len(x),"allSignedMin":float(d.min()),"allSignedOverPoint1":int((d<-.1).sum()),"largestSignedMin":float(dm.min()),"largestSignedOverPoint1":int((dm<-.1).sum()),"parityOverPoint1":None if inside is None else int((inside&(abs(dm)>.1)).sum()),"parityVsSignMismatchOverPoint1":None if inside is None else int(((inside!=(dm<0))&(abs(dm)>.1)).sum())}
        records.append(r);print("PAIR",json.dumps(r))
(root/"receipt.json").write_text(json.dumps({"upstream":origin,"revision":rev,"cuff":catalog,"pairs":records,"limitations":"Static original source vertices; component split retained, no bone-pin, pose, or clinical assertions."},indent=2))
