"""Same-body measured high posterior-deltoid candidate CPU depth preview.
Use exact native trap middle/upper and untouched other stock muscles.
Raw chart preview if exact source-conforming split not yet available
is diagnostic only. Actual WebKit and physical devices remain separate."""
from pathlib import Path
import sys
s=Path('research/20261231-1830/high-gap-layer1830.py').read_text().split('locators={')[0]
exec(compile(s,'cpu-prep','exec'))
OUT=Path('../middle-high4-actual-verified1900');rr=json.load(open(OUT/'receipt.json'));assert rr['complete'];P=Path('../middle-high4-payload-verified1900');manifest=json.load(open(P/'manifest.json'));a=int(sys.argv[1]);tag=sys.argv[2];k0='v60DeltPost';kidx=names.index(k0);mi=names.index('v59TrapMiddle')
def candidate(kind,mode):
 q=next(x for x in manifest['rows']if x['kind']==kind and x['mode']==mode);h=np.fromfile(P/q['hi'],'<f4').reshape(-1,3);l=np.fromfile(P/q['lo'],'<f4').reshape(-1,3);f=np.fromfile(P/q['f'],'<u4').reshape(-1,3);v=h.astype(float)+l.astype(float);assert H(v.tobytes())==q['decodedSHA'];return v,f
U=candidate('v59TrapUpper','upper');M=candidate('v59TrapMiddle','final')
part=D/(tag+'-part')
if (part/'receipt.json').exists():
 q=json.load(open(part/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 v=np.fromfile(part/'deltpost-decoded.bin','<f8').reshape(-1,3);f=np.fromfile(part/'deltpost-faces.bin','<u4').reshape(-1,3);assert H(v.tobytes())==q['decodedSHA']and H(f.tobytes())==q['facesSHA'];delt=(v,f);exact=True
else:
 z=np.load(D/(tag+'.npz'));S0=Path('../grid1500/deltoid-raw');X=np.fromfile(S0/(k0+'-rest64.bin'),'<f8').reshape(-1,3)/S;f=np.fromfile(S0/(k0+'-faces.bin'),'<u4').reshape(-1,3)
 s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);j,w=weights(X,z['lo'],z['n'],float(z['step']));delt=(np.einsum('ij,ijk->ik',w,z['field'][j])*S,f);exact=False
views=[(315,2,(285,55,535,340),(110,265)),(0,11,(250,55,550,340),(90,270)),(45,8,(270,70,570,340),(110,265))]if a==135 else [(315,14,(285,55,535,340),(110,265))]
rows=[];canvas=Image.new('RGB',(3*360,len(views)*300),'white');dr=ImageDraw.Draw(canvas)
for i,(yaw,ix,roi,yrange)in enumerate(views):
 f=rr['frames'][ix];assert(f['angle'],f['yaw'],f['mode'])==(a,yaw,'finalboth');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff)in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 geom['v59TrapUpper']=U;geom['v59TrapMiddle']=M
 Z=np.stack([fast(*geom[k],roi,c)[1]for k in names]);Q=Z.copy();Q[kidx]=fast(*delt,roi,c)[1]
 ia,ib=Z.argmax(0),Q.argmax(0);va=np.isfinite(Z.max(0));vb=np.isfinite(Q.max(0));ba=(ia<3)&va;bb=(ib<3)&vb
 X0,Y0,X1,Y1=roi;A=np.array(Image.open(OUT/f'trap-compare-{ix}.png').convert('RGBA'));assert H(A[::-1].tobytes())==f['capture']['sha'];bg=A[0,-1,:3];B=A[Y0:Y1,X0:X1];realBg=(B[:,:,:3]==bg).all(2);mask=beige(B)
 def edge(valid):
  return [max(np.flatnonzero(valid[i]),default=-1)+X0 for i in range(yrange[0]-Y0,yrange[1]-Y0)]
 ea,eb=edge(va),edge(vb);er=edge(~realBg)
 rows.append(dict(scope='CPU projection proxy',angle=a,yaw=yaw,exactConforming=exact,roi=roi,realTip=int(max(er)),stockTip=int(max(ea)),candidateTip=int(max(eb)),tipChange=int(max(eb)-max(ea)),rightEdgeRmsPixel=float(np.sqrt(np.mean((np.array(ea)-np.array(eb))**2))),frontBoneBase=int(ba.sum()),frontBoneCandidate=int(bb.sum()),newBone=int((bb&~ba).sum()),removedBone=int((ba&~bb).sum()),newBody=int((vb&~va).sum()),removedBody=int((va&~vb).sum()),baseActualForegroundOverlap=int((va&~realBg).sum()),actualForeground=int((~realBg).sum())))
 print(rows[-1],flush=True)
 for j,(idx,valid,lab)in enumerate([(None,None,'actual H4'),(ia,va,'CPU stock posterior'),(ib,vb,'CPU chart posterior')]):
  if idx is None:img=B[:,:,:3]
  else:img=np.full(idx.shape+(3,),[17,25,38],'u1');img[valid]=colors[idx[valid]]
  img=Image.fromarray(img);img.thumbnail((355,280));canvas.paste(img,(j*360,i*300+20));dr.text((j*360+4,i*300+3),f'{a}/{yaw} {lab}',fill='black')
G=Path('../grid1900');canvas.save(G/(tag+'-cpu1900.jpg'),quality=94);(G/(tag+'-cpu1900.json')).write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
