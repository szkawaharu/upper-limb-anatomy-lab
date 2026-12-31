from pathlib import Path
import hashlib,json,numpy as np
D=Path('work1730adaptexact');R=Path('work0700/repo/research/20261231-0930');O=Path('work0000renderfast/actual-display');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest();rig=json.load(open(R/'rig-merged0930.json'));expected=json.load(open(R/'expected-actual0930.json'));p=np.load(D/'expanded-source/compact-common-partition1200.npz');F=p['faces'].astype('<u4');F.tofile(O/'lat.u32');fSHA=H(F.tobytes());assert fSHA==expected['facesSHA']and H(p['parent'].tobytes())==expected['parentSHA']and H(p['used'].tobytes())==expected['usedSHA'];rows=[];seq=expected['sequence'];assert seq[0]==seq[-1];assert expected['guardAngle']not in seq
for a in sorted(set(seq)):
 for m in ['fixed','slide']:
  p0=D/f'pose-{a:.12g}';q=json.load(open(p0/f'{m}-split.json'));e=next(x for x in expected['rows']if x['mode']==m and x['angle']==a)
  for k in ['gridSHA','sourceSHA','facesSHA','highSHA','lowSHA','decodedSHA','evalSHA']:assert q[k]==e[k],(a,m,k,q[k],e[k])
  row={'angle':a,'mode':m,'kind':'lat','f':'lat.u32','fSHA':fSHA,'vertices':q['vertices'],'faces':len(F),'decodedSHA':q['decodedSHA']}
  for k,s in [('hi','highSHA'),('lo','lowSHA')]:
   fn=f'{a:.12g}-{m}-{k}.bin';b=(p0/f'{m}-{k}.bin').read_bytes();assert H(b)==q[s];(O/fn).write_bytes(b);row[k]=fn;row[s]=q[s]
  rows.append(row)
(O/'manifest.json').write_text(json.dumps({'scope':'Actual accepted measured sample poses, fast exact source cache, research only','poses':{str(a):{'angle':a,'bones':rig[f'{a:.12g}']}for a in sorted(set(seq))},'rows':rows,'sequence':seq,'altAngles':expected['altAngles'],'guardAngle':expected['guardAngle'],'modes':['fixed','slide'],'releaseReady':False},indent=2))
