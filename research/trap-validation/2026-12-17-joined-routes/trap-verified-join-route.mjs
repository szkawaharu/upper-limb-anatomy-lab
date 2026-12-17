/** Diagnostic route selector for exactly the two verified exterior lanes and one verified wedge.
 * This is deliberately not wired into the shipped application.
 * Absolute scope: right upper trapezius, matched current calibrated pose and skeleton,
 * neutral axial and neck. Outside returns no substitute, no clipping and no extrapolation.
 */
export function verifiedTrapRoute({elevation,plane,axial,neck,side,sync,matchingBones,calibrationSignature,atlasScale,includePinnedIntegerPoints=false}) {
  if(side!=="right"||sync!==true||matchingBones!==true||
     calibrationSignature!=="fnv1a32-6fa804f7"||atlasScale!==0.00555||
     axial!==0||neck!==0||!Number.isFinite(elevation)||!Number.isFinite(plane)) return null;
  const downE=25-elevation,downP=65-plane;
  if(downE>=0&&downP>=0&&downE+downP<=.5) return "closed";
  if(plane===65&&elevation>=24&&elevation<24.5) return "elev";
  if(elevation===25&&plane>=64&&plane<64.5) return "plane";
  if(includePinnedIntegerPoints &&
      ((elevation===23&&plane===66)||(elevation===24&&(plane===64||plane===66)))) return "integer-proof-only";
  return null;
}
