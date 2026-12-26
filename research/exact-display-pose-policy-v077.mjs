/**
 * Research-only exact-pose display selection policy. This does not compose
 * muscle geometry, certify a frame, alter slider input, or perform rendering.
 * The caller supplies cached, independently checked complete native poses
 * for the exact same rig/side/elevation plane/axial/neck configuration.
 * Display an intermediate only during a live gesture, never instead of a
 * ready final target. Requested and displayed angles remain distinct.
 */
function selectExactDisplayPose({requested, displayed, available, moving, nowMs, lastCommitMs, minimumIntervalMs=100}) {
  const wait = reason => ({action:"wait",reason,requestedAngle:requested?.angle,displayedAngle:displayed?.angle});
  const validAngle = x => Number.isFinite(x)&&x>=0&&x<=180;
  if (!requested || !displayed || !validAngle(requested.angle)||!validAngle(displayed.angle) ||
      typeof requested.sceneKey!=="string"||!requested.sceneKey || !Number.isSafeInteger(requested.generation) ||
      requested.generation<0 || typeof displayed.sceneKey!=="string" || !Array.isArray(available)) return wait("invalid state");
  const eligible=available.filter(p=>p && validAngle(p.angle) && p.sceneKey===requested.sceneKey &&
    p.completeExact===true && p.allRequiredChartsVerified===true);
  const exact=eligible.find(p=>p.angle===requested.angle);
  const choose=(action,p,reason)=>({action,reason,requestedAngle:requested.angle,
    displayedAngle:p.angle,sceneKey:requested.sceneKey,generation:requested.generation});
  if(exact){
    if(displayed.sceneKey===requested.sceneKey&&displayed.angle===requested.angle)return wait("already displayed");
    return choose("final",exact,"exact target ready");
  }
  if(!moving)return wait("release: final target only");
  if(displayed.sceneKey!==requested.sceneKey)return wait("scene transition: final target only");
  if(!Number.isFinite(nowMs)||!Number.isFinite(lastCommitMs)||!Number.isFinite(minimumIntervalMs)||
    minimumIntervalMs<0||nowMs<lastCommitMs||nowMs-lastCommitMs<minimumIntervalMs)return wait("intermediate cadence limit");
  const direction=Math.sign(requested.angle-displayed.angle);
  if(!direction)return wait("already at requested angle");
  const inPath=eligible.filter(p=>direction*(p.angle-displayed.angle)>0&&direction*(requested.angle-p.angle)>0);
  if(!inPath.length)return wait("no complete exact intermediate");
  const best=inPath.reduce((a,b)=>direction*(b.angle-a.angle)>0?b:a);
  return choose("intermediate",best,"cached exact pose toward requested target");
}
/**
 * Revalidate a planned commit immediately before applying it. A canceled,
 * replaced, or changed-scene request must not commit an obsolete pose.
 * A live intermediate is disallowed after pointer release.
 */
function isCurrentPoseSelection(selection, request, moving) {
  return !!selection && !!request && (selection.action==="final"||selection.action==="intermediate") &&
    selection.generation===request.generation && selection.sceneKey===request.sceneKey &&
    selection.requestedAngle===request.angle &&
    (selection.action==="intermediate"?moving===true:selection.displayedAngle===request.angle);
}
export { selectExactDisplayPose, isCurrentPoseSelection };
