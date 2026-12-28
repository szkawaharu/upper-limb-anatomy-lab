"""Research-only independent human shoulder dissection archive inventory.
van Beesel et al. 2025 (DOI 10.1111/joa.14199), CC BY 4.0, dataset DOI 10.5281/zenodo.14063538.
Only public donor specimen 36 geometry metadata; do not retain archive or other specimen details.
No attachment/rig changes. No claims of same-person registration or clinical validity.
"""
import hashlib,json,os,pathlib,re,zipfile
Z=pathlib.Path('/tmp/v077-shoulder-36/MeshFiles.zip')
OUT=pathlib.Path('test-results/v077-human-footprints-0400');OUT.mkdir(parents=True,exist_ok=True)
def hashes(data):return {'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)}
h=hashlib.md5();s=hashlib.sha256()
with Z.open('rb') as f:
 for b in iter(lambda:f.read(1024*1024),b''):h.update(b);s.update(b)
assert h.hexdigest()=='33d585f34d76ece5bd90cd36f7f2a237'
R={'source':'https://doi.org/10.5281/zenodo.14063538','article':'https://doi.org/10.1111/joa.14199','license':'CC BY 4.0','archiveMd5':h.hexdigest(),'archiveSha256':s.hexdigest(),'humanSpecimen':36,'scope':'independent publicly released human dissection-derived geometry inventory, not current-model attachment proof','files':[]}
with zipfile.ZipFile(Z) as z:
 names=[p for p in z.namelist() if not p.endswith('/') and '__MACOSX' not in p]
 R['rootDirectories']=sorted(set('/'.join(p.split('/')[:2]) for p in names if p.count('/')>=2))[:150]
 human=[n for n in names if any(re.search(r'(?<!\d)36(?!\d)|human|homo',p,re.I) for p in n.split('/')[:-1])]
 R['candidateFileNames']=human
 for n in human:
  if not n.lower().endswith('.obj'):continue
  b=z.read(n);verts=[];faces=0
  for l in b.splitlines():
   if l.startswith(b'v '):
    try:verts.append([float(x) for x in l.split()[1:4]])
    except Exception as e:raise ValueError((n,l[:90])) from e
   elif l.startswith(b'f '):faces+=1
  assert verts and faces>0,(n,len(verts),faces)
  R['files'].append({'name':n,**hashes(b),'vertices':len(verts),'faces':faces,'bboxMin':[min(v[i] for v in verts) for i in range(3)],'bboxMax':[max(v[i] for v in verts) for i in range(3)]})
R['complete']=len(R['files'])>0
(OUT/'receipt.json').write_text(json.dumps(R,ensure_ascii=False,indent=2))
print(json.dumps(R,ensure_ascii=False,indent=2))
assert R['complete']
