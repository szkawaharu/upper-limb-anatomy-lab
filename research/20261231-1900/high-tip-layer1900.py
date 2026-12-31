"""Actual high H4 same-body shoulder lateral/posterior pointed contour:
match real raw outer silhouette to independently projected 17 muscle
and three shoulder-bone layers. A component label and local source
triangle ratios are evidence about model rendering, not clinical tissue."""
from pathlib import Path
s=Path('research/20261231-1830/high-gap-layer1830.py').read_text().split('locators={')[0]
exec(compile(s,'tip-layer-prep','exec'))
from scipy.ndimage import median_filter
OUT=Path('../middle-high4-actual-verified1900');rr=json.load(open(OUT/'receipt.json'));assert rr['complete'];M0=Path('../middle-high4-payload-verified1900');manifest=json.load(open(M0/'manifest.json'))
def cand(kind,mode):
 r=next(x for x in manifest['rows']if x['kind']==kind and x['mode']==mode);h=np.fromfile(M0/r['hi'],'<f4').reshape(-1,3);l=np.fromfile(M0/r['lo'],'<f4').reshape(-1,3);f=np.fromfile(M0/r['f'],'<u4').reshape(-1,3);v=h.astype(float)+l.astype(float);assert H(v.tobytes())==r['decodedSHA']and H(f.tobytes())==r['facesSHA'];return v,f
U=cand('v59TrapUpper','upper');M=cand('v59TrapMiddle','final');mi=names.index('v59TrapMiddle')
# Known exact source parent maps of the rendered H4 dense2 and H6 upper.
uP=D/'upper135-local-h6-transfer1800-part';mP=D/'middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-part'
par={'v59TrapUpper':np.fromfile(uP/'trap-parents.bin','<u4'),'v59TrapMiddle':np.fromfile(mP/'middle-parents.bin','<u4')}
source={'v59TrapUpper':np.fromfile(uP/'trap-source-mm.bin','<f8').reshape(-1,3)*S,'v59TrapMiddle':np.fromfile(mP/'middle-source-mm.bin','<f8').reshape(-1,3)*S}
rows=[];witness=[];canvas=Image.new('RGB',(3*360,3*280),'white');dr=ImageDraw.Draw(canvas)
# Fixed ROI includes the visible raised shoulder pointed outer border.
for ri,(a,yaw,idx,roi,yrange) in enumerate([(135,315,2,(300,75,525,315),(130,255)),(135,0,11,(260,65,535,320),(100,260)),(171,315,14,(300,75,525,315),(130,255))]):
 fr=rr['frames'][idx];assert(fr['angle'],fr['yaw'],fr['mode'])==(a,yaw,'finalboth');c=fr['camera'];rg=fr['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert pose['meta']['bones']==rg
 A=np.array(Image.open(OUT/f'trap-compare-{idx}.png').convert('RGBA'));assert H(A[::-1].tobytes())==fr['capture']['sha'];bg=A[0,-1,:3];x0,y0,x1,y1=roi;im=A[y0:y1,x0:x1];mask=np.any(im[:,:,:3]!=bg,axis=2)
 geom={k:(trans(v,rg[k])*S,f)for k,(v,f)in bone.items()}
 for x in sr['source']:
  k=x['id'];geom[k]=(rd(R,pose['files'][k],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
  if k not in source:source[k]=rd(R/'reference',x['files']['rest'],'<f4')
 geom['v59TrapUpper']=U;geom['v59TrapMiddle']=M
 ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([x[1]for x in ras]);valid=np.isfinite(Z.max(0));ident=Z.argmax(0)
 row=dict(angle=a,yaw=yaw,roi=roi,actualForeground=int(mask.sum()),cpuForeground=int(valid.sum()),actualCpuOverlap=int((mask&valid).sum()))
 pts=[];edge=np.full(mask.shape[0],-1,int)
 for iy in range(*[z-y0 for z in yrange]):
  ix=np.flatnonzero(mask[iy]);jx=np.flatnonzero(valid[iy]);
  if not len(ix)or not len(jx):continue
  edge[iy]=ix[-1];k0=jx[-1];dist=abs(int(ix[-1])-int(k0))
  if dist>2:continue
  k=names[ident[iy,k0]];fi=int(ras[names.index(k)][0][iy,k0]);bar=ras[names.index(k)][2][iy,k0];V,F0=geom[k];pt=bar@V[F0[fi]]
  q=dict(angle=a,yaw=yaw,actualPixel=[int(iy+y0),int(ix[-1]+x0)],cpuPixel=[int(iy+y0),int(k0+x0)],edgeDeltaPixels=dist,muscle=k,childFace=fi,posedPointMm=(pt/S).tolist())
  if k in source:
   X=source[k];q['originalParent']=int(par[k][fi])if k in par else fi;sp=bar@X[F0[fi]];q['sourcePointMm']=(sp/S).tolist()
   xa=X[F0[fi]];ya=V[F0[fi]];e0=np.linalg.norm(xa-xa[[1,2,0]],axis=1);e1=np.linalg.norm(ya-ya[[1,2,0]],axis=1);area0=np.linalg.norm(np.cross(xa[1]-xa[0],xa[2]-xa[0]));area1=np.linalg.norm(np.cross(ya[1]-ya[0],ya[2]-ya[0]));q['edgeRatios']=(e1/np.maximum(e0,1e-30)).tolist();q['areaRatio']=float(area1/max(area0,1e-30))
  pts.append(q)
 # Attribute edge apex and 12px-wide near-tip region, and local outward spikes
 # relative to 13-row median (not anatomical classification).
 if pts:
  maxx=max(x['actualPixel'][1]for x in pts);peak=[x for x in pts if x['actualPixel'][1]>=maxx-12];actualEdge=edge.copy();filt=median_filter(actualEdge,size=13,mode='nearest');spikes=[x for x in pts if edge[x['actualPixel'][0]-y0]-filt[x['actualPixel'][0]-y0]>=2 and x['actualPixel'][0]>yrange[0]+6 and x['actualPixel'][0]<yrange[1]-6]
  row.update(edgeRows=len(pts),maxTipX=maxx,edgeMuscles=dict(collections.Counter(x['muscle']for x in pts)),nearTipMuscles=dict(collections.Counter(x['muscle']for x in peak)),twoPixelSpikes=dict(collections.Counter(x['muscle']for x in spikes)),tipWitnesses=[x for x in peak if x['actualPixel'][1]>=maxx-2],spikeWitnesses=spikes);witness+=pts
 print({k:v for k,v in row.items()if not k.endswith('Witnesses')},flush=True);rows.append(row)
 labels=np.full(ident.shape+(3,),[17,25,38],'u1');labels[valid]=colors[ident[valid]];overlay=im[:,:,:3].copy()
 for x in pts:
  iy,ix=[p-q for p,q in zip(x['actualPixel'],[y0,x0])];overlay[iy,max(0,ix-2):ix+1]=colors[names.index(x['muscle'])]
 for j,(img,lab)in enumerate([(im[:,:,:3],'actual'),(labels,'CPU IDs'),(overlay,'edge attribution')]):
  ii=Image.fromarray(img);ii.thumbnail((358,258));canvas.paste(ii,(360*j,280*ri+20));dr.text((360*j+5,280*ri+4),f'{a}/{yaw} {lab}',fill='black')
canvas.save(OUT/'high-tip-layer1900.jpg',quality=94);(Path('research/20261231-1900')/'high-tip-layer1900.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,witnesses=witness,palette={n:colors[i].tolist()for i,n in enumerate(names)},releaseReady=False),separators=(',',':')))
