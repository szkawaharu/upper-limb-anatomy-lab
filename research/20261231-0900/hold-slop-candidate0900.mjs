/* Research-only extension of the deterministic shoulder/no-op candidate:
 * touch long-press slop does not move the camera; an intentional camera
 * swipe receives all buffered movement, then continues normal controls.
 * No ordinary index/rig/mesh edits or public adoption. */
import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import {buildNoopCandidate} from '../20261230-1000/drag-noop-candidate1000.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
export function buildHoldSlopCandidate(){
 const previous=buildNoopCandidate(),base=previous.html;assert.equal(H(base),previous.manifest.candidateSha256);
 let h=base;
 const patch=(a,b)=>{assert.equal(h.split(a).length,2,a);h=h.replace(a,()=>b)};
 patch("holdCandidate={pointerId:e.pointerId,field,side:hit.side,start:[e.clientX,e.clientY]};",
       "holdCandidate={pointerId:e.pointerId,field,side:hit.side,start:[e.clientX,e.clientY],touch:e.pointerType==='touch'};");
 patch(" beginJointDrag(pointerId,holdCandidate.field,holdCandidate.start,holdCandidate.side);",
       " const h=holdCandidate,current=h.touch?pointers.get(pointerId):null;beginJointDrag(pointerId,h.field,current||h.start,h.side);");
 patch(" v572Activity(!directDrag);const old=pointers.get(e.pointerId),before=touchPair();",
       " v572Activity(!directDrag&&!holdCandidate?.touch);const old=pointers.get(e.pointerId),before=touchPair();");
 patch(" if(holdCandidate&&holdCandidate.pointerId===e.pointerId&&Math.hypot(e.clientX-holdCandidate.start[0],e.clientY-holdCandidate.start[1])>9)clearHold();",
       " let v77OrbitFrom=old;\n if(holdCandidate&&holdCandidate.pointerId===e.pointerId){\n  const distance=Math.hypot(e.clientX-holdCandidate.start[0],e.clientY-holdCandidate.start[1]);\n  if(holdCandidate.touch){\n   if(distance<=9)return; // stationary long-press slop is not a camera gesture\n   v77OrbitFrom=holdCandidate.start; // replay intentional full swipe displacement\n  }\n  if(distance>9)clearHold();\n }");
 const oldCam="  const dx=e.clientX-old[0],dy=e.clientY-old[1];\n  if(cameraGesture==='pan')panCamera(dx,dy);\n  else {const swipeSign=$('invertRotationSwipe').checked?-1:1;state.yaw+=dx*.008*swipeSign;state.pitch=clamp(state.pitch+dy*.008*swipeSign,-1.46,1.46);\n   if($('cameraAuto').checked){autoFit=true;fitPose()}else {autoFit=false;if(!v572ManualFraming)v572OrbitNeedsFit=true;}}";
 const newCam="  const dx=e.clientX-v77OrbitFrom[0],dy=e.clientY-v77OrbitFrom[1];\n  v77CameraTouchDelta(dx,dy);";
 patch(oldCam,newCam);
 // Share ordinary camera movement verbatim between delivered moves and a
 // trusted release tail. Never move on cancel/lostcapture.
 const helper="function v77CameraTouchDelta(dx,dy){\n  if(cameraGesture==='pan')panCamera(dx,dy);\n  else {const swipeSign=$('invertRotationSwipe').checked?-1:1;state.yaw+=dx*.008*swipeSign;state.pitch=clamp(state.pitch+dy*.008*swipeSign,-1.46,1.46);\n   if($('cameraAuto').checked){autoFit=true;fitPose()}else {autoFit=false;if(!v572ManualFraming)v572OrbitNeedsFit=true;}}\n}\n";
 const before="canvas.addEventListener('pointermove',e=>{\n if(!pointers.has(e.pointerId))return;";
 patch(before,helper+before);
 const release="function releasePointer(e){const v77ShoulderRelease=directDrag?.pointerId===e.pointerId&&directDrag.field==='elev'&&!twistMode&&e.type==='pointerup'&&e.isTrusted&&pointers.size===1;";
 patch(release,release+"\n // A pending touch hold has not articulated anything. A trusted quick\n // release past slop is instead the complete camera swipe; cancellation is inert.\n if(!directDrag&&!twistMode&&e.type==='pointerup'&&e.isTrusted&&pointers.size===1&&holdCandidate?.touch&&holdCandidate.pointerId===e.pointerId&&Number.isFinite(e.clientX)&&Number.isFinite(e.clientY)){\n  const dx=e.clientX-holdCandidate.start[0],dy=e.clientY-holdCandidate.start[1];\n  if(Math.hypot(dx,dy)>9){v572Activity();v77CameraTouchDelta(dx,dy);request();}\n }");
 return {base,html:h,engine:previous.engine,manifest:{scope:'Research-only touch long-press slop, exact full camera swipe after crossing and trusted pending release tail; normal grab and other joints unchanged. No source mesh or rig change.',baseSHA:H(base),candidateSHA:H(h),engineSHA:H(previous.engine),releaseReady:false}};
}
