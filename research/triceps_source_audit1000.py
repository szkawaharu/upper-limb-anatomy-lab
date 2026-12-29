"""Source inventory only; preserve original bytes, no clinical or attachment inference."""
import hashlib,json,subprocess,pathlib,collections,os
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
root=pathlib.Path("test-results/v077-triceps-source-1000")
root.mkdir(parents=True,exist_ok=True)
repo=pathlib.Path("/tmp/v077-triceps-source")
origin="https://github.com/Kevin-Mattheus-Moerman/BodyParts3D.git"
rev="2c83c698788cff57f6317bddcf712e7acfbea7d8"
prefix="assets/BodyParts3D_data/stl"
def cmd(*a):return subprocess.check_output(a)
if not repo.exists():
    cmd("git","clone","--filter=blob:none","--no-checkout",origin,str(repo))
def git(*a): return cmd("git","-C",str(repo),*a)
git("fetch","--filter=blob:none","origin",rev)
tree=git("ls-tree","-r",rev).decode().splitlines()
paths={x.split("\t",1)[1]:x.split("\t",1)[0].split()[2] for x in tree if "\t" in x}
metadata=[x for x in paths if not x.lower().endswith((".stl",".obj",".png",".jpg",".jpeg",".gif",".blend",".pdf",".zip",".tar.gz"))]
print("METADATA_PATHS",json.dumps(metadata[:200],ensure_ascii=False))
ids=[37695,37696,37697,37698,37699,37700,37694,37688,13395,23130,23467]
labels={37695:"candidate_right_medial",37696:"candidate_left_medial",37697:"candidate_right_lateral",37698:"candidate_left_lateral",37699:"candidate_right_long",37700:"candidate_left_long",37694:"candidate_parent",37688:"candidate_parent",13395:"right_scapula",23130:"right_humerus",23467:"right_ulna"}
records={}; polys={}; xyz={}
for i in ids:
    name=f"FMA{i}.stl"; path=f"{prefix}/{name}"
    if path not in paths:
        records[i]={"present":False,"label_hypothesis":labels[i]};print("SOURCE",i,records[i]);continue
    data=git("show",f"{rev}:{path}")
    sha=hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest();assert sha==paths[path]
    (root/name).write_bytes(data)
    r=vtk.vtkSTLReader();r.SetFileName(str(root/name));r.MergingOn();r.Update()
    poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());polys[i]=poly
    pts=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);xyz[i]=pts
    faces=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
    edge=np.sort(np.concatenate((faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]])),axis=1)
    _,cnt=np.unique(edge,axis=0,return_counts=True)
    conn=vtk.vtkPolyDataConnectivityFilter();conn.SetInputData(poly);conn.SetExtractionModeToAllRegions();conn.Update()
    volume=float(np.einsum("ij,ij->i",pts[faces[:,0]],np.cross(pts[faces[:,1]],pts[faces[:,2]])).sum()/6)
    rec={"present":True,"label_hypothesis":labels[i],"gitBlob":sha,"sha256":hashlib.sha256(data).hexdigest(),"bytes":len(data),"vertices":len(pts),"triangles":len(faces),"boundsMin":pts.min(0).tolist(),"boundsMax":pts.max(0).tolist(),"center":pts.mean(0).tolist(),"components":conn.GetNumberOfExtractedRegions(),"boundaryEdges":int((cnt==1).sum()),"nonmanifoldEdges":int((cnt>2).sum()),"signedVolumeMm3":volume}
    records[i]=rec;print("SOURCE",i,json.dumps(rec))
def signed_distance(poly,pts):
    d=vtk.vtkImplicitPolyDataDistance();d.SetInput(poly)
    return np.array([d.EvaluateFunction(x) for x in pts],float)
distances=[]
for i in [37695,37696,37697,37698,37699,37700]:
    if i not in xyz:continue
    pts=xyz[i]
    for j in [13395,23130,23467]:
        if j not in polys:continue
        v=signed_distance(polys[j],pts); order=np.argsort(abs(v)); near=pts[abs(v)<2]
        q={"source":i,"bone":j,"sampleType":"all source vertices","n":len(v),"minSigned":float(v.min()),"minAbs":float(abs(v).min()),"insideOverPoint1":int((v<-.1).sum()),"within2mm":len(near),"nearBounds":([near.min(0).tolist(),near.max(0).tolist()] if len(near) else None),"closest20Mean":pts[order[:20]].mean(0).tolist()}
        distances.append(q);print("BONE",json.dumps(q))
pairs=[]
for i in [37695,37697,37699,37696,37698,37700]:
    if i not in xyz:continue
    for j in [37695,37697,37699,37696,37698,37700]:
        if i==j or j not in xyz:continue
        if (i%2)!=(j%2):continue
        v=signed_distance(polys[j],xyz[i])
        q={"source":i,"other":j,"n":len(v),"insideOverPoint1":int((v<-.1).sum()),"minSigned":float(v.min()),"within1mm":int((abs(v)<1).sum())}
        pairs.append(q);print("MUSCLE_PAIR",json.dumps(q))
# Search source metadata text for FMA IDs; names are not asserted unless present.
matches=[]
for path in metadata:
    if not path.lower().endswith((".csv",".tsv",".txt",".json",".xml",".md",".owl",".rdf")):continue
    size=int(git("cat-file","-s",paths[path]))
    if size>25_000_000:continue
    data=git("show",f"{rev}:{path}").decode("utf-8",errors="ignore")
    for line in data.splitlines():
        if any(f"FMA{i}" in line or f"fma{i}" in line for i in ids[:8]):
            matches.append({"path":path,"line":line[:1000]})
            if len(matches)>=100:break
    if len(matches)>=100:break
print("METADATA_MATCHES",json.dumps(matches,ensure_ascii=False))
result={"upstream":origin,"commit":rev,"metadataCandidates":metadata[:200],"metadataMatches":matches,"records":records,"boneDistances":distances,"muscleDistances":pairs,"limitations":"Static estimated atlas; labels hypotheses until ontology mapping confirms; source vertex signed distances not full surface intersections or measured anatomy, left/right based on coordinates relative to listed right bones. No application change."}
(root/"audit.json").write_text(json.dumps(result,indent=2,ensure_ascii=False))
