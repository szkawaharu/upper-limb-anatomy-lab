from pathlib import Path
import hashlib,json,numpy as np
D=Path('work1730adaptexact');R=Path('work0700/repo/research/20261230-1900');O=Path('work1900render/actual-display');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rig=json.load(open('work0700/repo/research/20261230-1830/rig-refine-bones1830.json'));expected=json.load(open(R/'ci-expected-near1900.json'));p=np.load(D/'expanded-source/compact-common-partition1200.npz');F=p['faces'].astype('<u4');F.tofile(O/'lat.u32');fSHA=H(F.tobytes());assert fSHA==expected['facesSHA'];assert H(p['parent'].tobytes())==expected['parentSHA'] and H(p['used'].tobytes())==expected['usedSHA'];rows=[]
seq=[.75,.765625,.78125,.796875,.8125,.796875,.78125,.765625,.75]
for a in sorted(set(seq)):
 for m in ['fixed','slide']:
  p0=D/f'pose-{a:g}';q=json.load(open(p0/f'{m}-split.json'));e=next(x for x in expected['rows']if x['mode']==m and x['angle']==a)
  for k in ['gridSHA','sourceSHA','facesSHA','highSHA','lowSHA','decodedSHA']:assert q[k]==e[k],(a,m,k,q[k],e[k])
  row={'angle':a,'mode':m,'kind':'lat','f':'lat.u32','fSHA':fSHA,'vertices':q['vertices'],'faces':len(F),'decodedSHA':q['decodedSHA']}
  for k,s in [('hi','highSHA'),('lo','lowSHA')]:
   fn=f'{a:g}-{m}-{k}.bin';b=(p0/f'{m}-{k}.bin').read_bytes();assert H(b)==q[s];(O/fn).write_bytes(b);row[k]=fn;row[s]=q[s]
  rows.append(row)
(O/'manifest.json').write_text(json.dumps({'scope':'Actual sampled second expansion split field, research-only','poses':{str(a):{'angle':a,'bones':rig[str(a)]}for a in sorted(set(seq))},'rows':rows,'sequence':seq,'modes':['fixed','slide'],'releaseReady':False},indent=2))
