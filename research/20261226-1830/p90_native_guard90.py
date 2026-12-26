"""Exact p90 validated native field derivative bounds and independent existing
source shape/self/contact verification adapter. Stock p90 rig, no AC pivot
adjustment. Bounds are derived from the exact fixed plane's cubic source field,
not fitted to samples. Existing guard thresholds unchanged."""
import json,sys,hashlib,math
from pathlib import Path as P
import numpy as np
from scipy.spatial.transform import Rotation
import transport_common1530 as tc
from transport_common1530 import H,s,N
O=P('recovery1226-1830/work/next90');D=P('user-review-1222/2300/v7-code-fixture/dist');field=D/'anatomy/shoulder-pose-field-v076.js';txt=field.read_text();data=json.JSONDecoder().raw_decode(txt[txt.index('const data=')+len('const data='):])[0];E=np.array(data['elevationKnots'],float);P0=np.array(data['planeKnots'],float);assert P0[-1]==90
values=json.JSONDecoder().raw_decode(txt[txt.index('data.values=new Float32Array(')+len('data.values=new Float32Array('):])[0];raw=np.array(values,dtype='f4').astype(float).reshape(len(E),len(P0),6);V=raw[:,-1,:];h=np.pi/180
rp=O/'1830-rig-plane90-90-dense.json';meta=json.load(open(rp));assert meta['signature']==data['signature']and meta['maxQ']<1e-12 and meta['maxP']<1e-12
R={round(x['elev']*32):x['bones']for x in meta['rows']if x['plane']==90};assert len(R)==2881
def absmax(c,lo,hi):
 a=[abs(np.polynomial.polynomial.polyval(lo,c)),abs(np.polynomial.polynomial.polyval(hi,c))]
 if len(c)>1:
  a.extend(abs(np.polynomial.polynomial.polyval(float(z.real),c))for z in np.polynomial.polynomial.polyroots(np.arange(1,len(c))*c[1:])if abs(z.imag)<1e-12 and lo<z.real<hi)
 return max(a)
def coeff(i,j):
 a=V[max(i-1,0),j];b=V[i,j];c=V[i+1,j];d=V[min(i+2,len(E)-1),j];w=E[i+1]-E[i];m=0 if i==0 else (c-a)*w/(E[i+1]-E[i-1]);n=0 if i==len(E)-2 else (d-b)*w/(E[i+2]-E[i]);return np.array([b,m,3*(c-b)-2*m-n,2*(b-c)+m+n])
rows=[];rate=[]
for k in range(2880):
 a,b=k/32,(k+1)/32;i=min(len(E)-2,int(np.searchsorted(E,(a+b)/2,side='right')-1));assert E[i]<=a and b<=E[i+1];w=E[i+1]-E[i];lo=(a-E[i])/w;hi=(b-E[i])/w;v=[];ac=[]
 for j in range(6):
  c=coeff(i,j);v.append(absmax(np.array([c[1],2*c[2],3*c[3]])*h/w,lo,hi));ac.append(absmax(np.array([2*c[2],6*c[3]])*h/(w*w),lo,hi))
 v=np.array(v);ac=np.array(ac);wC=float(v[:3].sum());wS=float(v.sum());aC=wC*wC+float(ac[:3].sum());aS=wS*wS+float(ac.sum());wH=h;aH=h*h;rate.append([[wC,wS,wH],[aC,aS,aH]]);rows.append(dict(angles=[a,b],rotRatePerDeg=rate[-1][0],rotAccelPerDeg2=rate[-1][1]))
ratesp=O/'1830-p90-rig-rates.json';ratesp.write_text(json.dumps(dict(scope=__doc__,fieldSHA=H(field),fieldSignature=meta['signature'],rigSHA=H(rp),rows=rows),indent=2));rate=np.array(rate);pin=O/'1830-p90-no-pivot-adjustment.json';pin.write_text(json.dumps(dict(mode='stock p90 validated field, correction zero',deltaWorldMm=[0,0,0],rigSHA=H(rp))))
def poses(st,new=True):
 z=R[st];return {n:Rotation.from_quat(x['q'])for n,x in z.items()},{n:np.array(x['p'])/s for n,x in z.items()},{n:np.array(x['rest'])/s for n,x in z.items()},np.zeros(3)
def rates(l,h):return np.max(rate[l:h],axis=0)
# Analytic source Chart implementation uses module globals for native
# anchor and curvature; substitute only rigorously derived target.
tc.poses=poses;tc.rates=rates;tc.delta=np.zeros(3);tc.rigp=rp;tc.ratesp=ratesp;tc.pin=pin
tc.SC=np.array(R[0]['clavicle']['rest'])/s;tc.AC=np.array(R[0]['scapula']['rest'])/s;tc.GH=np.array(R[0]['humerus']['rest'])/s;tc.rc=N(tc.AC-tc.SC);tc.rs=N(tc.GH-tc.AC)
if __name__=='__main__':
 script=P(sys.argv[1]);sys.argv=[str(script),*sys.argv[2:]]
 # Exact same guard source except result directory and explicit p90 scope
 # recorded separately; no thresholds or geometry checker changes.
 code=script.read_text();exec(compile(code,str(script),'exec'),{'__name__':'__main__'})
