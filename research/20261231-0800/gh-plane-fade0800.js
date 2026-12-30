/* Research-only smooth fade of transported GH axial correction in planes
 * where source stock geometry is already clear at default axial. This is
 * a separate numerical geometry compromise, not the published group mean.
 * No control is clamped and manual input remains independent. */
(function(root){
'use strict';
const M=root.AnatomyMath,F=root.JointFrames,{sub,mul,dot,norm,qrot,qmul,qaxis}=M,rad=x=>x*Math.PI/180;
function make(L,neutral,source,T=60,lo=40,hi=65){
 const arc=root.GHRestArc0800.make(L,neutral,source,T),thor=F.thorax(L.IJ,L.C7,L.PX,L.T8),shaft=arc.shaft;
 return {apply(p,e,plane,manual){
  const w=M.smooth(e/T),theta=e+arc.theta0*(1-w),phi=arc.phi0+(plane-arc.phi0)*w,t=rad(theta),f=rad(phi);
  const desired=qrot(thor,[Math.sin(t)*Math.sin(f),-Math.cos(t),Math.sin(t)*Math.cos(f)]);
  const q0=qmul(p.qH,qaxis(shaft,-rad(manual))),base=e===0?[0,0,0,1]:e>=T?q0:qmul(F.swing(qrot(q0,shaft),desired),q0);
  const qManual=qmul(base,qaxis(shaft,rad(manual))),full=arc.apply(p,e,plane,manual).qH;
  let dq=qmul(F.conjugate(qManual),full);if(dq[3]<0)dq=dq.map(v=>-v);
  const a=2*Math.atan2(dot(dq.slice(0,3),shaft),dq[3]),weight=1-M.smooth((plane-lo)/(hi-lo));
  const qH=weight===0?qManual:weight===1?full:qmul(qManual,qaxis(shaft,weight*a));
  if(!qH.every(Number.isFinite)||M.len(sub(qrot(qH,shaft),desired))>1e-9)throw Error('plane fade shaft mismatch');
  return {qH,weight,offsetDeg:weight*a*180/Math.PI};
 }};
}
root.GHPlaneFade0800=Object.freeze({make});
})(globalThis);
