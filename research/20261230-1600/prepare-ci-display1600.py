from pathlib import Path
import hashlib,json,shutil
D=Path('work1600');O=D/'actual-display';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
P=Path('/tmp/registry-display1330');shutil.copy2(P/'lat.u32',O/'lat.u32');F=H((O/'lat.u32').read_bytes());rig=json.load(open(D/'interior-rig-bones1600.json'));seq=[.09375,.09521484375,.09375];rows=[]
# Exact decoded SHA from independently regenerated cloud samples;
# same source/grid identities must match before actual render.
R=json.load(open('work0700/repo/research/20261230-1600/ci-expected-split1600.json'))
for a in sorted(set(seq)):
 for m in ['fixed','slide']:
  p=D/f'pose-{a:g}';r=json.load(open(p/f'{m}-split.json'));ref=next(x for x in R if x['angle']==a and x['mode']==m)
  assert r['angle']==a and r['mode']==m and r['facesSHA']==F and r['exactDecodedBinary64']
  for k in ['gridSHA','highSHA','lowSHA','decodedSHA','sourceSHA']:assert r[k]==ref[k],(a,m,k,r[k],ref[k])
  row={'angle':a,'mode':m,'kind':'lat','f':'lat.u32','fSHA':F,'vertices':r['vertices'],'faces':483880,'decodedSHA':r['decodedSHA']}
  for k,sha in [('hi','highSHA'),('lo','lowSHA')]:
   fn=f'{a:g}-{m}-{k}.bin';b=(p/f'{m}-{k}.bin').read_bytes();assert H(b)==r[sha];(O/fn).write_bytes(b);row[k]=fn;row[sha]=r[sha]
  rows.append(row)
manifest={'scope':'direct high+low actual sampled rig; research-only','poses':{str(a):{'angle':a,'bones':rig[str(a)]}for a in sorted(set(seq))},'rows':rows,'sequence':seq,'modes':['fixed','slide'],'releaseReady':False};(O/'manifest.json').write_text(json.dumps(manifest,indent=2))
