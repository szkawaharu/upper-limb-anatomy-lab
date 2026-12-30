/* Separate research source-rest option. Nominal zero is the immutable atlas
 * source shaft rather than the original forced vertical shaft. Actual
 * inclination increases continuously to the original user requested
 * direction by the transition end; low-angle plane gradually changes.
 * No current UI or production model modified. */
(function(root){
'use strict';
const M=root.AnatomyMath,F=root.JointFrames,{sub,mul,dot,norm,qrot,qmul,qaxis}=M,rad=x=>x*Math.PI/180,deg=x=>x*180/Math.PI;
function make(L,originalNeutral,source,T=60){
 const thor=F.thorax(L.IJ,L.C7,L.PX,L.T8),shaft=norm(sub(L.EL,L.GH)),d=qrot(F.conjugate(thor),shaft);
 const theta0=deg(Math.acos(M.clamp(-d[1],-1,1))),phi0=deg(Math.atan2(d[0],d[2]));
 const neutral={...originalNeutral,qH:[0,0,0,1]},model=root.GHTransport0800.make(L,neutral,source);
 return {theta0,phi0,T,shaft,
 apply(p,e,plane,axial){
  const w=M.smooth(e/T),theta=e+theta0*(1-w),phi=phi0+(plane-phi0)*w,t=rad(theta),f=rad(phi),desired=qrot(thor,[Math.sin(t)*Math.sin(f),-Math.cos(t),Math.sin(t)*Math.cos(f)]);
  const q0=qmul(p.qH,qaxis(shaft,-rad(axial)));
  let qBase=e===0?[0,0,0,1]:e>=T?q0:qmul(F.swing(qrot(q0,shaft),desired),q0);
  const adjusted={...p,qH:qmul(qBase,qaxis(shaft,rad(axial)))};
  const z=model.apply(adjusted,e,plane,axial);
  const err=M.len(sub(qrot(z.qH,shaft),desired));
  if(!Number.isFinite(err)||err>1e-9)throw Error('source-rest shaft target mismatch');
  return {...z,actualInclinationDeg:theta,actualPlaneDeg:phi,sourceRestShaftError:err};
 }
 };
}
root.GHRestArc0800=Object.freeze({make});
})(globalThis);
