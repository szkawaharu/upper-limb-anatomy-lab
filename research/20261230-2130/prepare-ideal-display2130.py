from pathlib import Path
import hashlib,json,shutil
A=Path('work2100render/actual-display');R=Path('work0700/repo/research/20261230-2130');B=Path('work2100idealruntime/idealowner-pose-1.0546875');D=Path('work2130visualci/actual-display');D.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
manifest=json.load(open(A/'manifest.json'));E=json.load(open(R/'expected-ideal-mid2130.json'));x=1.0546875
rows=[]
for r in manifest['rows']:
 if r['angle']!=x:continue
 for k in ['hi','lo','f']:shutil.copyfile(A/r[k],D/r[k])
 rows.append(r)
for m in ['fixed','slide']:
 q=json.load(open(B/f'{m}-split.json'));e=next(z for z in E['rows']if z['mode']==m)
 assert all(q[k]==e[k]for k in ['highSHA','lowSHA','decodedSHA','evalSHA','facesSHA','sourceSHA','trueOwnerCount']);assert q['materialPassed']and q['originalOwnerHighExact']
 orig=next(z for z in rows if z['mode']==m);row=dict(orig);row['mode']=m+'Ideal';row['decodedSHA']=q['decodedSHA']
 for k,s in [('hi','highSHA'),('lo','lowSHA')]:
  f=f'{x}-{m}Ideal-{k}.bin';v=(B/f'{m}-{k}.bin').read_bytes();assert H(v)==q[s];(D/f).write_bytes(v);row[k]=f;row[s]=q[s]
 rows.append(row)
manifest['rows']=rows;manifest['poses']={str(x):manifest['poses'][str(x)]};manifest['sequence']=[x];manifest['modes']=['fixed','fixedIdeal','slide','slideIdeal'];manifest['scope']='Exact measured midpoint solved and independently-qualified exact actual-owner interpolation, same body and actual rig; research-only.';(D/'manifest.json').write_text(json.dumps(manifest,indent=2))
