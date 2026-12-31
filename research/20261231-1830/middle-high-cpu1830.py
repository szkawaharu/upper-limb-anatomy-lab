"""Approximate full 17-muscle/three-shoulder-bone CPU front-layer test
of new exact high middle candidate. Same measured rig and actual
camera, preserve upper candidate. Actual pixel and real-device gates
remain independent."""
from pathlib import Path
import sys
s=Path('research/20261231-1830/high-gap-layer1830.py').read_text().split('locators={')[0]
exec(compile(s,'high-layer-prep','exec'))
rows=[];mi=names.index('v59TrapMiddle');opts=sys.argv[1:];assert opts
M=Image.new('RGB',((len(opts)+2)*310,2*320),'white');dr=ImageDraw.Draw(M)
def decoded(name):
 p=D/(name+'-part');r=json.load(open(p/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 v=np.fromfile(p/'middle-decoded.bin','<f8').reshape(-1,3);f=np.fromfile(p/'middle-faces.bin','<u4').reshape(-1,3);assert H(v.tobytes())==r['decodedSHA']and H(f.tobytes())==r['facesSHA'];return v,f
for ri,a in enumerate([135,171]):
 ix=6+3*ri;frame=rr['frames'][ix+2];c=frame['camera'];rg=frame['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,f) for k,(v,f) in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 Z=np.stack([fast(*geom[k],roi,c)[1]for k in names]);Q=Z.copy();Q[ui]=fast(*payload(a,'local'),roi,c)[1]
 ia=Q.argmax(0);va=np.isfinite(Q.max(0));bc=(ia<3)&va
 x0,y0,x1,y1=roi;im=np.array(Image.open(OUT/f'trap-compare-{ix+2}.png').convert('RGBA'))[y0:y1,x0:x1];mask=beige(im)
 M.paste(Image.fromarray(im[:,:,:3]).resize((310,300)),(0,ri*320+20));dr.text((4,ri*320+3),f'{a} upper actual',fill='black')
 for j,(label,X)in enumerate([('upper only',Q)]+[(t,np.concatenate([Q[:mi],fast(*decoded(t),roi,c)[1][None],Q[mi+1:]],axis=0))for t in opts]):
  idx=X.argmax(0);valid=np.isfinite(X.max(0));B=(idx<3)&valid;new=B&~bc;lost=bc&~B
  row=dict(angle=a,mode=label,bonePixels=int(B.sum()),middleFront=int(((idx==mi)&valid).sum()),newBonePixels=int(new.sum()),removedBonePixels=int(lost.sum()),removedCorroboratedActualBeige=int((lost&mask).sum()),newByBone=dict(collections.Counter(names[v]for v in idx[new])),removedByBone=dict(collections.Counter(names[v]for v in ia[lost])),backgroundMaskChange=int((valid!=va).sum()))
  rows.append(row);print(row,flush=True)
  img=np.full(idx.shape+(3,),[17,25,38],'u1');img[valid]=colors[idx[valid]];M.paste(Image.fromarray(img).resize((310,300)),((j+1)*310,ri*320+20));dr.text(((j+1)*310+4,ri*320+3),f'{label[-24:]} bone {row["bonePixels"]}',fill='black')
M.save(OUT/'middle-high-cpu1830.jpg',quality=94)
(OUT/'middle-high-cpu1830.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
