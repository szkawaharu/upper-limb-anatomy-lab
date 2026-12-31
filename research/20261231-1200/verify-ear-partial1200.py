"""Verify only actual produced fixed lateral frames of cancelled paired run.
No inference about missing sliding/alternate views, time or release."""
from pathlib import Path
import sys,json,hashlib,numpy as np
from PIL import Image
E=Path(sys.argv[1]);B=Path(sys.argv[2]);P=Path(sys.argv[3]);H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(E/'receipt.json'));b=json.load(open(B/'receipt.json'));p=json.load(open(P/'receipt.json'));n=json.load(open(E/'single-normal-proof.json'))
assert not r.get('complete',False) and len(r['frames'])==2 and n['mode']=='fixed'
rows=[]
for i,x in enumerate(r['frames']):
 assert x['mode']=='fixed'and x['angle']==90 and x['normalSHA']==n['sha'];m=x['r'];t=b['frames'][i]['r']
 for k in ['camera','fullPose','bones','visible']:assert m[k]==t[k]
 for k,v in [('highSHA','hi'),('lowSHA','lo'),('decodedSHA','decoded'),('indexSHA','faces')]:assert H((P/f'fixed-{v}.bin').read_bytes())==x[k]==p['facesSHA'if k=='indexSHA'else k]
 assert m['guard']and m['guardInfo']['boneMatch']and m['guardInfo']['boneMaxDiff']==0 and len(m['visible'])==17 and len(m['draws'])==1 and m['capture']['err']==0
 for a,y in [(E,m),(B,t)]:
  im=np.asarray(Image.open(a/f'sequence-{i}.png').convert('RGBA'));assert H(im[::-1].tobytes())==y['capture']['sha']
 a=np.asarray(Image.open(B/f'sequence-{i}.png').convert('RGB'));q=np.asarray(Image.open(E/f'sequence-{i}.png').convert('RGB'));d=np.abs(a.astype(np.int16)-q.astype(np.int16));m0=d.max(axis=2)
 rows.append({'frame':i,'originalRGBA':t['capture']['sha'],'earRGBA':m['capture']['sha'],'changedPixels':int((m0>0).sum()),'pixelsOver8':int((m0>8).sum()),'pixelsOver32':int((m0>32).sum()),'maxChannelDelta':int(m0.max()),'meanAbsRGB':float(d.mean()),'baseFinishMs':t['capture']['finish'],'earFinishMs':m['capture']['finish'],'baseNormalMs':b['frames'][i]['normalMs'],'earNormalMs':x['normalMs']})
assert rows[0]['earRGBA']==rows[1]['earRGBA']
q={'scope':__doc__,'rawVerified':2,'baseRawVerified':14,'fixedRepeatExact':True,'missingEar':['slide','oblique/default315','guard','returns'],'rows':rows,'releaseReady':False}
(E/'partial-proof1200.json').write_text(json.dumps(q,indent=2));print(q)
