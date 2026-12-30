/* Research-only shoulder orientation model. The paper group 3-angle
 * orientation is transported to the existing source shaft; the original
 * source neutral is retained with a constant neutral twist calibration.
 * All source rest positions and source joint points unchanged; manual axial
 * remains an explicit independent additive input. No clinical validation. */
(function(root){
'use strict';
const M=root.AnatomyMath,F=root.JointFrames,{add,sub,mul,dot,cross,norm,qrot,qmul,qaxis}=M;
const rad=x=>x*Math.PI/180,Y=[0,1,0],X=[1,0,0],qc=F.conjugate,unit=q=>q.map(v=>v/Math.hypot(...q));
const keys=['abduction','scapular','flexion'];
function evalCurve(c,e){const x=c.x;e=M.clamp(e,x[0],x.at(-1));let i=0;while(i<x.length-2&&e>x[i+1])i++;const t=e-x[i],a=c.c[i];return ((a[0]*t+a[1])*t+a[2])*t+a[3]}
function groupCurves(curves,e,p){
 const i=p<=40?0:1,w=M.smooth(p<=40?p/40:(p-40)/50),a=['plane','elevation','axial'].map(n=>evalCurve(curves[n][keys[i]],e)*(1-w)+evalCurve(curves[n][keys[i+1]],e)*w);
 return qmul(qmul(qaxis(Y,rad(a[0])),qaxis(X,rad(a[1]))),qaxis(Y,rad(a[2])));
}
function make(landmarks,neutral,source,scapLandmark='AC'){
 const L=landmarks,Scap=F.scapula(L.TS,L[scapLandmark],L.AI),hy=norm(sub(L.GH,L.EL)),raw=sub(L.EL_LAT,L.EL_MED),hz=norm(sub(raw,mul(hy,dot(raw,hy)))),hx=norm(cross(hy,hz)),Hum=F.basis(hx,hy,hz),shaft=mul(hy,-1),curves=source.curves;
 const relative=(qS,qH)=>qmul(qc(qmul(qS,Scap)),qmul(qH,Hum));
 function target(qS,qH,e,p){
  const rel=relative(qS,qH),g=groupCurves(curves,e,p),u=qrot(g,Y),v=qrot(rel,Y);
  const T=qmul(F.swing(u,v),g);
  return {rel,T,shaftMismatchDeg:Math.acos(M.clamp(dot(u,v),-1,1))*180/Math.PI};
 }
 const n=target(neutral.qS,neutral.qH,0,0),cal=unit(qmul(qc(n.T),n.rel));
 // Calibration must be an axial-only rotation, not a hidden anatomical frame tilt.
 if(!cal.every(Number.isFinite)||M.len(sub(qrot(cal,Y),Y))>1e-10)throw Error('neutral calibration not an axial twist');
 return {shaft,Scap,Hum,cal,
  apply(p,e,plane,axial){
   // Original qH already includes manual axial. Remove exactly, compute
   // the anatomical baseline independent of manual, then add it back.
   const q0=qmul(p.qH,qaxis(shaft,-rad(axial))),t=target(p.qS,q0,e,plane);
   let base=unit(qmul(qmul(qmul(qmul(p.qS,Scap),t.T),cal),qc(Hum)));
   if(e===0)base=q0;
   const qH=e===0?p.qH:unit(qmul(base,qaxis(shaft,rad(axial))));
   const err=M.len(sub(qrot(qH,shaft),qrot(p.qH,shaft)));
   if(!qH.every(Number.isFinite)||!Number.isFinite(err)||err>1e-9)throw Error('shaft changed');
   return {qH,base,shaftError:err,groupShaftMismatchDeg:t.shaftMismatchDeg,manualAxial:axial};
  }
 };
}
root.GHTransport0800=Object.freeze({make,groupCurves});
})(globalThis);
