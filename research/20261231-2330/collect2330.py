import pathlib,json,gzip,hashlib,shutil,sys
r=pathlib.Path('research/20261231-2330')
g=pathlib.Path('../grid2330')
h=pathlib.Path('../grid1400')
q=pathlib.Path('../grid2200')
b=pathlib.Path('../grid2030')
tag,alias=sys.argv[1:]
for p in [g/(tag+'.json'),g/(tag+'-close-excess-delta2330.json'),h/(tag+'.npz'),h/(tag+'-exact-material.json'),h/(tag+'-exact-monotone.json'),q/(tag+'-pairdiff.json'),q/(tag+'-guide-comparison.json')]:
 shutil.copy2(p,r/p.name)
for p,name in [(h/(tag+'-parts')/'receipt.json',tag+'-parts.json'),(h/(tag+'-parts')/'contact-receipt2030.json',tag+'-contact.json'),(g/(alias+'-comparison')/'close-seam-visible2330.json',alias+'-close-seam2330.json'),(g/(alias+'-comparison')/'close-seam-witnesses2330.json.gz',alias+'-close-seam-witnesses2330.json.gz')]:
 shutil.copy2(p,r/name)
for k in ['v60DeltMid','v60DeltPost']:
 rows=[];parts=[]
 for w in ['shoulder','others']:
  p=b/f'tight-{tag}-{k}'/f'tight-bone-{w}-1700.json';parts.append({'file':p.name,'sha':hashlib.sha256(p.read_bytes()).hexdigest()});rows+=json.loads(p.read_bytes())['rows']
 assert len(rows)==82 and len({x['bone'] for x in rows})==82
 # Same compact receipt format used by central candidate.
 for x in rows:
  x['adverseWitnesses']=x['adverseWitnesses'][:8]
 with gzip.GzipFile(filename=str(r/f'{tag}-{k}-bone.json.gz'),mode='wb',mtime=0) as f:f.write(json.dumps(dict(parts=parts,rows=rows,releaseReady=False),separators=(',',':')).encode())
 print(k,sum(sum(l['adverseSampleHits'] for l in x['levels']) for x in rows),sum(x['unresolvedLastLevel'] for x in rows))
