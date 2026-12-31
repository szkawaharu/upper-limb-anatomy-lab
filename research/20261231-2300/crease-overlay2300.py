"""Read-only overlay of diagnosed visible intra-parent seams on the
matching actual renderer frame. CPU visibility is a diagnostic overlay,
not a clinical judgment or proof of physical-device behavior."""
from pathlib import Path
import sys,json,gzip,hashlib,numpy as np
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid2300');A=Path(sys.argv[1]);tag=sys.argv[2];O=Path(sys.argv[3]);O.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(A/'receipt.json'));assert r['complete'] and len(r['frames'])==11
w=json.load(gzip.open(G/'crease-visible-witnesses2300.json.gz'));w=[q for q in w if q['tag']==tag and q['dihedralDeg']>45]
assert w
parts=D/(tag+'-parts');pos={}
for k in ['v60DeltMid','v60DeltPost']:
 p=next(x for x in json.load(open(parts/'receipt.json'))['rows']if x['id']==k);b=(parts/f'{k}-decoded.bin').read_bytes();assert H(b)==p['decodedSHA'];pos[k]=np.frombuffer(b,'<f8').reshape(-1,3)
views=[(315,1,(285,55,535,340)),(270,3,(215,40,580,380)),(45,5,(270,70,570,340)),(0,7,(250,55,550,340))]
def project(V,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom']]
M=Image.new('RGB',(4*365,440),'white');dr=ImageDraw.Draw(M);rows=[]
for i,(yaw,ix,roi) in enumerate(views):
 f=r['frames'][ix];assert(f['angle'],f['yaw'],f['mode'])==(135,yaw,'candidate')and len(f['visible'])==17
 for k in pos:assert any(x['kind']==k for x in f['draws'])
 im=Image.open(A/f'trap-compare-{ix}.png').convert('RGBA');raw=np.array(im);assert H(raw[::-1].tobytes())==f['capture']['sha'];x0,y0,x1,y1=roi;base=im.crop(roi).convert('RGB');big=base.resize((base.width*2,base.height*2));draw=ImageDraw.Draw(big);n=0
 for q in w:
  if yaw not in q['views']:continue
  x=project(pos[q['muscle']][q['edge']],f['camera']);x=(x-np.array([x0,y0]))*2;color=(255,45,45)if q['dihedralDeg']>90 else ((255,145,40)if q['dihedralDeg']>60 else (255,235,50));draw.line([tuple(x[0]),tuple(x[1])],fill=color,width=3);n+=1
 big.thumbnail((350,410));M.paste(big,(i*365,22));dr.text((i*365+5,5),f'{yaw}: {n} seam clues >45 deg',fill='black');rows.append(dict(yaw=yaw,visibleSeamClues=n,rawSHA=f['capture']['sha']))
M.save(O/'crease-actual-overlay2300.jpg',quality=94);(O/'crease-actual-overlay2300.json').write_text(json.dumps(dict(scope=__doc__,candidate=tag,rows=rows,releaseReady=False),indent=2))
