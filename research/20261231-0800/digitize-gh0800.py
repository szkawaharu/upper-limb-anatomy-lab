"""Digitize factual marker values from the author-hosted original paper PDF
Fig 5-D, not republishing figure. Approximate color centroid readings,
low confidence if marker is occluded. Group endpoint means not matched
individual data. Source DOI 10.2106/JBJS.G.01483 p386."""
from PIL import Image
import numpy as np,json,hashlib
from pathlib import Path
P=Path('work0800');a=np.array(Image.open(P/'fig9-09.png').convert('RGB'));r,g,b=a.transpose(2,0,1).astype(int)
M={'abduction':(g>120)&(b>120)&(g-r>45)&(b-r>45),'scapular':(r>150)&(r-g>65)&(r-b>65),'flexion':(g>60)&(g-r>22)&(g-b>22)}
panels={'elevation':{'x0':379.,'x160':975.5,'y0':296.,'yNeg':584.5,'neg':-100.,'crop':[237,585]},'plane':{'x0':376.5,'x160':973.5,'y0':866.,'yNeg':1014.5,'neg':-30.,'crop':[668,1015]},'axial':{'x0':378.5,'x160':975.5,'y0':1091.5,'yNeg':1437.,'neg':-80.,'crop':[1090,1437]}}
out={}
for name,p in panels.items():
 out[name]={}
 for k,m in M.items():
  rows=[];x0,x160,y0,yn,neg=p['x0'],p['x160'],p['y0'],p['yNeg'],p['neg'];lo,hi=p['crop']
  for e in range(15,121,5):
   xx=x0+(x160-x0)*e/160;ll=int(xx-7);rr=int(xx+8);y,x=np.where(m[lo:hi,ll:rr]);y=y+lo;x=x+ll
   if len(y):
    ym=float(np.mean(y));v=neg*(ym-y0)/(yn-y0);rows.append({'elev':e,'valueDeg':round(v,2),'colorPixels':len(y),'centerXY':[float(x.mean()),ym]})
   else:rows.append({'elev':e,'valueDeg':None,'colorPixels':0})
  y,x=np.where(m[lo:hi,855:910]);y=y+lo;x=x+855
  ep={'elev':round((x.mean()-x0)/(x160-x0)*160,2),'valueDeg':round(neg*(y.mean()-y0)/(yn-y0),2),'colorPixels':len(y),'centerXY':[float(x.mean()),float(y.mean())]}
  out[name][k]={'samples':rows,'endpoint':ep};print(name,k,[(r['elev'],r['valueDeg'],r['colorPixels'])for r in rows],ep)
json.dump({'source':'Ludewig et al. 2009 Fig 5-D, p386, author-hosted article PDF; DOI 10.2106/JBJS.G.01483','url':'https://drrobertlaprademd.com/wp-content/uploads/2015/07/motion-of-the-shoulder-complex-during-multiplanar-humeral-elevation-2009.pdf','sourceSHA256':hashlib.sha256((P/'primary-ludewig.pdf').read_bytes()).hexdigest(),'rasterDPI':180,'pixelAxes':panels,'readingMethod':'color marker centroid, pixel calibration; approximate factual readings, not supplemental original data. Sparse marker reads uncertain. Negative elevation and axial in figure denote elevation and external rotation. Group end-ROM not matched individual values.','neutralTableI':{'elevation':-.8,'plane':3.1,'axial':-14.1},'panels':out},open(P/'results/gh-paper-full0800.json','w'),indent=2)
