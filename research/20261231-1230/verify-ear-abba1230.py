"""Verify four isolated same-run ABBA WebKit benchmark receipts, raw images,
actual draw topology, independent normal hash, source splits, pose and stock
controls. Exclude warm-up from each process. Timing is capture completion
and normal computation, not FPS, touch latency or a physical-device test."""
from pathlib import Path
import sys,json,gzip,hashlib,statistics,numpy as np
from PIL import Image
O=Path(sys.argv[1]);base,ear=map(Path,sys.argv[2:4]);H=lambda b:hashlib.sha256(b).hexdigest()
rig=next(a['meta']['bones']for a in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if a['angle']==90)
controls=[];contexts=[];draws=[];rows=[]
def raw(D,filename,x):
 im=np.asarray(Image.open(D/filename).convert('RGBA'));c=x['capture'];assert im.shape==(c['h'],c['w'],4)and H(im[::-1].tobytes())==c['sha']and c['err']==0;return im
for k,P in [('base-a',base),('ear-b',ear),('ear-c',ear),('base-d',base)]:
 D=O/k;r=json.load(open(D/'receipt.json'));p=json.load(open(P/'receipt.json'));n=json.load(open(D/'single-normal-proof.json'))
 assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==4 and len(r['benchmarkStock'])==2 and r['dynamic']['rows']==1 and n['mode']=='fixed' and n['frames']==4
 for i,x in enumerate(r['frames']):
  assert x['mode']=='fixed'and x['angle']==90 and x['normalSHA']==n['sha'] and x['split']
  for a,b in [('highSHA','hi'),('lowSHA','lo'),('decodedSHA','decoded'),('indexSHA','faces')]:assert H((P/f'fixed-{b}.bin').read_bytes())==x[a]==p['facesSHA'if a=='indexSHA'else a]
  y=x['r'];assert y['guard']and y['guardInfo']['boneMatch']and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':p['childFaces']*3}] and y['capture']['pose']==90 and not y['capture']['auto']and not y['capture']['software']and not y['capture']['webgl2']
  raw(D,f'sequence-{i}.png',y);context={z:y[z]for z in ['camera','fullPose','bones','visible']};contexts.append(context);draws.append((k,y['capture']['sha']))
 assert len({x['r']['capture']['sha']for x in r['frames']})==1
 for i,y in enumerate(r['benchmarkStock']):
  assert not y['draws'] and y['bones']==rig and len(y['visible'])==17 and y['capture']['pose']==90 and not y['capture']['webgl2']and not y['capture']['software']
  raw(D,f'benchmark-stock-{i}.png',y);controls.append((y['capture']['sha'],{z:y[z]for z in ['camera','fullPose','bones','visible']}))
 x=r['frames'][1:];capture=[a['r']['capture']['finish']for a in x];normal=[a['normalMs']for a in x];stock=[a['capture']['finish']for a in r['benchmarkStock']]
 row={'run':k,'faces':p['childFaces'],'warmupExcluded':True,'captureMs':capture,'normalMs':normal,'stockCaptureMs':stock,'medianCaptureMs':statistics.median(capture),'medianNormalMs':statistics.median(normal),'medianStockMs':statistics.median(stock)};rows.append(row)
assert all(x==contexts[0]for x in contexts)and all(x==controls[0]for x in controls)
assert len({v for k,v in draws if k.startswith('base')})==1 and len({v for k,v in draws if k.startswith('ear')})==1
assert rows[0]['faces']==rows[3]['faces']and rows[1]['faces']==rows[2]['faces']
def metric(key):
 base=[rows[i][key]for i in [0,3]];ear=[rows[i][key]for i in [1,2]];a=statistics.mean(base);b=statistics.mean(ear)
 return {'baseRunMedians':base,'earRunMedians':ear,'baseMeanMedian':a,'earMeanMedian':b,'relativeChangePct':100*(b-a)/a if a else None,'adjacentOrderPairChangePct':[100*(ear[i]-base[i])/base[i]if base[i] else None for i in range(2)]}
out={'scope':__doc__,'rawFramesVerified':24,'fixedRepeatIdenticalWithinTopology':True,'stockRGBAAndContextExact':True,'sameRunnerABBA':True,'rows':rows,'capture':metric('medianCaptureMs'),'normal':metric('medianNormalMs'),'stockControl':metric('medianStockMs'),'releaseReady':False}
(O/'ear-abba-proof1230.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
