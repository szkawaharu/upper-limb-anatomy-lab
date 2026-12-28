import json,hashlib, numpy as np, vtk, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path as P
from vtk.util.numpy_support import vtk_to_numpy
W=P('recovery1229-0300');D=W/'das-reference';S=P('recovery1228-2330/fresh-source');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
j=json.loads((W/'das-source-comparison.json').read_text());sr={x['id']:x for x in json.loads((S/'receipt.json').read_text())['source']}
def read(id,key,dtype):
 q=sr[id]['files'][key];b=(S/q['name']).read_bytes();assert hashlib.sha256(b).hexdigest()==q['sha'];return np.frombuffer(b,dtype)
def vtp(p):
 r=vtk.vtkXMLPolyDataReader() if p.suffix=='.vtp' else vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();return vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float)
fig,ax=plt.subplots(3,2,figsize=(12,13),constrained_layout=True)
cols={'v60DeltAnt':'#dc583a','v60DeltMid':'#e6af28','v60DeltPost':'#7845b9'}
for row,(bone,z) in enumerate(j['bones'].items()):
 v=vtp(AT/z['targetGeometry']);X=np.c_[-(v[:,0]+14),1.70/s+v[:,2]-1341,v[:,1]+72+.08/s]
 ref=vtp(D/z['sourceGeometry'])*1000;ref=z['scale']*ref@np.array(z['rotationRowConvention'])+np.array(z['translationMm'])
 refs=[q for q in j['mappedEndpoints'] if q['bone']==bone];pin=[]
 for m,c in cols.items():
  V=read(m,'rest','<f4').reshape(-1,3).astype(float)/s;w=read(m,'weights','<f4');idx=w==int(bone=='humerus');pin.append((m,c,V[idx],V))
 # For humerus zoom to attachment region rather than whole long bone, while backdrop shows context.
 for column,axes in enumerate([(0,1),(2,1)]):
  a=ax[row,column];u,v=axes
  a.scatter(X[:,u],X[:,v],s=1.1,c='#818995',alpha=.18,label='BodyParts3D bone')
  a.scatter(ref[:,u],ref[:,v],s=1,c='#387cb0',alpha=.14,label='DAS4 aligned surface')
  for m,c,pts,mesh in pin:
   if len(pts):a.scatter(pts[:,u],pts[:,v],s=7,c=c,alpha=.50,label=m+' fixed')
  for r in refs:
   p=r['mappedMm'];c='#1a1a1a'
   a.scatter(p[u],p[v],s=48,facecolors='none',edgecolors=c,linewidths=1.5,marker='o')
   a.annotate(r['bundle'].replace('delt_',''),(p[u],p[v]),xytext=(4,3),textcoords='offset points',fontsize=6,color=c)
  a.set_aspect('equal');a.set_xlabel(['X','Y','Z'][u]+' (mm)');a.set_ylabel(['X','Y','Z'][v]+' (mm)')
  a.set_title(f"{bone} | independent sampled RMS {z['validation']['rms']:.2f} mm; p95 {z['validation']['p95']:.2f} mm")
  if bone=='humerus':
   Pts=np.array([r['mappedMm']for r in refs]);a.set_xlim(Pts[:,u].min()-32,Pts[:,u].max()+32);a.set_ylim(Pts[:,v].min()-45,Pts[:,v].max()+45)
  if column==0:a.legend(loc='best',fontsize=7)
fig.suptitle('Independent cross-specimen attachment-path registration (diagnostic only)\nOpen circles: mapped reference path endpoints, not patient-specific attachment footprints. Original pins unchanged.',fontsize=14)
fig.savefig(W/'das-source-review.jpg',dpi=130)
