"""Independent artifact receipt and actual raw captured pixel readback
for all combined latest interaction test jobs. Browser touch emulation,
not physical iPhone/iPad, user operation acceptance or geometry release."""
from pathlib import Path
import hashlib,json,gzip
import numpy as np
from PIL import Image,ImageDraw
D=Path('../grid1330/ui-ci');O=Path('research/20261231-1330');H=lambda v:hashlib.sha256(v).hexdigest()
expected={
 'iPhone-left':(18304436893,'96c3ba27faef50097dc3e119cadb4695681920bd3794aeb0b376bdfc3294c229'),
 'iPhone-right':(18303743102,'3e23c6793f90b70fccbe9aa45045e0b2a612d655ee7a992d8abf6980d34d6147'),
 'iPad-left':(18303673255,'e8c21fb50374c510b25a8544a02b062134ba3658f9fb090cab31d3aac6f7b251'),
 'iPad-right':(18304121977,'37b4fc2fa8c99637629cd8a0298600f80480da0ccc20b7e065279e70767d86af')}
rows=[];M=Image.new('RGB',(4*300,4*330),'white');dr=ImageDraw.Draw(M);art=[]
for j,(k,(ai,sh))in enumerate(expected.items()):
 p=D/('combined-touch-1330-'+k);assert H(Path(str(p)+'.zip').read_bytes())==sh;art.append({'id':ai,'name':p.name,'sha256':sh});x=json.load(open(p/'receipt.json'));assert x['complete']and not x['errors']and not x['releaseReady']and x['candidate']['candidateSHA']=='90ec6bb7bd8d9761f1bef13c0db54ce74e88c4c9beb3d866e8a485ac89635faf'and x['candidate']['engineSHA']=='6741206daa1be4d31b5cde440b46e20ff73e702cf59b4ed657d25d613cb6b9f7';assert len(x['rows'])==2
 for r in x['rows']:
  tag=r['profile'].replace(' ','-')+'-'+r['side'];assert k==r['profile'].split(' ')[0]+'-'+r['side'];prot=r['protect'];angles=[];moves=[];hashes=[];frameSequences=[]
  for g in r['gestures']:
   a,b,c=g['before'],g['held'],g['after'];z=g['z'];assert a['other']==c['other']and all(a['meta']['pose'][s]==c['meta']['pose'][s]for s in a['meta']['pose']if s not in ['elev','plane']);assert b['meta']['camera']==a['meta']['camera']==g['mid']['meta']['camera'];assert b['direct']['field']=='elev'and b['direct']['side']==r['side'];assert abs(b['direct']['origin'][0]-(g['p']['x']+g['j']))<1;assert not c['pointerCount']and not c['moving']and not c['pending']and not c['direct']and not c['hold'];assert c['meta']['actual']==c['meta']['requested']and c['meta']['protect']==prot and not c['meta']['auto'];trace=g['trace']['events'];assert all(e['trusted']and e['type']=='touch'for e in trace);assert any(e['kind']=='pointerdown'for e in trace)and any(e['kind']=='pointerup'for e in trace);assert any(e['kind']=='pointermove'and e['direct']for e in trace);assert not z or any(e['kind']=='pointermove'and e['hold']and not e['direct']for e in trace)
   angles.append([a['meta']['actual'],c['meta']['actual']]);moves.append(sum(e['kind']=='pointermove'and e['direct']for e in trace));cap=g['cap'];img=Image.open(p/f'{tag}-{str(prot).lower()}-{z}.png').convert('RGBA');arr=np.asarray(img);assert arr.shape==(cap['h'],cap['w'],4)and H(arr[::-1].tobytes())==cap['sha']and cap['err']==0 and len(cap['visible'])==17 and cap['pose']==c['meta']['actual'];hashes.append(cap['sha']);frameSequences.append([f['angle']for f in cap['rows']if f['moving']]);pic=img.convert('RGB');pic.thumbnail((300,305));col=2*int(prot)+z;M.paste(pic,(col*300,j*330+20));dr.text((col*300+3,j*330+4),f'{k} fit={prot} {angles[-1][0]}->{angles[-1][1]}',fill='black')
  assert angles[0][0]==0 and angles[1][0]==angles[0][1]and angles[1][1]>=160;assert r['return']['meta']['actual']==47 and r['return']['meta']['pose']['plane']==53;cancel=r['cancel'];assert not cancel['state']['direct']and not cancel['state']['pointerCount']and any(e['kind']=='pointercancel'and e['trusted']for e in cancel['trace']['events']);clip=r['clip'];assert bool(clip['status'])==bool(clip['tip']['outside']);assert not prot or not clip['tip']['outside']
  if not prot and clip['status']:assert not r['fit']['meta']['tip']['outside']and r['fit']['meta']['actual']==angles[1][1] and not r['fit']['meta']['auto']
  rows.append({'profile':r['profile'],'side':r['side'],'protect':prot,'angles':angles,'trustedDirectMoves':moves,'rawRgbaSHA':hashes,'movingFrameAngles':frameSequences,'return':r['return']['meta']['actual'],'cancelInert':True,'inactiveArmAndNonShoulderExact':True,'cameraExactDuringDrag':True,'offscreen':bool(clip['status']),'manualFitPreservedAngle':bool(r.get('fit'))})
 with (O/f'combined-touch-{k}-receipt1330.json.gz').open('wb')as f:f.write(gzip.compress((p/'receipt.json').read_bytes(),mtime=0))
M.save(O/'combined-touch1330-montage.jpg',quality=92)
out={'scope':__doc__,'run':52902630570,'artifacts':art,'rows':rows,'rawImagesVerified':len(rows)*2,'releaseReady':False};(O/'combined-touch-proof1330.json').write_text(json.dumps(out,indent=2));print([(r['profile'],r['side'],r['protect'],r['angles'],r['movingFrameAngles'],r['offscreen'])for r in rows])
