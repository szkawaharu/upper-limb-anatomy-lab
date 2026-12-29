/* Research product candidate: defer only auto-mode high-DPI redraw until
 * a short quiet interval. Pose application remains immediate, intermediate
 * render cadence unchanged, explicit high/light quality unchanged, final
 * high-resolution pixels must match the previous candidate exactly.
 */
import fs from 'node:fs';
import crypto from 'node:crypto';
import assert from 'node:assert/strict';
import {buildShoulderCandidate} from './shoulder-control-candidate-1500.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
export function buildQualityCandidate(){
 const base=buildShoulderCandidate();let h=base.html;
 const patch=(a,b)=>{assert.equal(h.split(a).length,2,a);h=h.replace(a,()=>b)};
 patch('let v572Moving=false,v572Pending=false,v572NeedsFit=false,v572IdleTimer=null,v572ManualFraming=false,v572OrbitNeedsFit=false;',
 `let v572Moving=false,v572Pending=false,v572NeedsFit=false,v572IdleTimer=null,v572ManualFraming=false,v572OrbitNeedsFit=false;
 let v77QualityHold=false,v77QualityTimer=null;
 function v77CancelQualityHold(){if(v77QualityTimer!==null){clearTimeout(v77QualityTimer);v77QualityTimer=null}v77QualityHold=false;}
 function v77SetQualityHold(){
  v77CancelQualityHold();v77QualityHold=true;
  v77QualityTimer=setTimeout(()=>{v77QualityTimer=null;v77QualityHold=false;if(!v572Moving)request()},350);
 }`);
 patch("const mode=$('v572Quality').value||'auto',scale=v572Scale(mode,v572Moving,window.devicePixelRatio||1);",
 "const mode=$('v572Quality').value||'auto',scale=v572Scale(mode,v572Moving||(mode==='auto'&&v77QualityHold),window.devicePixelRatio||1);");
 patch("v572Moving?'操作中・軽量':'停止中・高精細'","v572Moving?'操作中・軽量':v77QualityHold?'停止中・高精細準備':'停止中・高精細'");
 patch("const wasMoving=v572Moving;v572Moving=true;if(redraw||!wasMoving)request();","const wasMoving=v572Moving;v77CancelQualityHold();v572Moving=true;if(redraw||!wasMoving)request();");
 patch("v572FlushPose();v572Moving=false;","const v77WasMoving=v572Moving;v572FlushPose();v572Moving=false;if(v77WasMoving&&$('v572Quality').value==='auto')v77SetQualityHold();");
 patch("$('v572Quality').addEventListener('change',()=>{v572FinishInteraction();request()});","$('v572Quality').addEventListener('change',()=>{v77CancelQualityHold();v572FinishInteraction();v77CancelQualityHold();request()});");
 return {html:h,engine:base.engine,manifest:{...base.manifest,scope:'research auto quality handoff 350ms, no final quality reduction or pose changes',baseCandidateIndexSHA256:H(base.html),candidateIndexSha256:H(h),releaseReady:false}};
}
