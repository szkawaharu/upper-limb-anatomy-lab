// Research comparison: flush only queued low-resolution automatic-mode draw
// commands before the high-resolution handoff. No geometry, quality or pose change.
import crypto from 'node:crypto';
import assert from 'node:assert/strict';
import {buildQualityCandidate} from './shoulder-quality-handoff-0130.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
export function buildFlushCandidate(){
 const b=buildQualityCandidate();let h=b.html;
 const from="drawScene();highlightStatus();labels();v77ShoulderPersistent();renderRadialAudit();";
 const to="drawScene();if(!SOFTWARE&&$('v572Quality').value==='auto'&&(v572Moving||v77QualityHold))gl.flush();highlightStatus();labels();v77ShoulderPersistent();renderRadialAudit();";
 assert.equal(h.split(from).length,2);h=h.replace(from,()=>to);
 return {html:h,engine:b.engine,manifest:{...b.manifest,scope:'research low-frame gl.flush only, no final quality reduction',baseCandidateIndexSHA256:H(b.html),candidateIndexSha256:H(h),releaseReady:false}};
}
