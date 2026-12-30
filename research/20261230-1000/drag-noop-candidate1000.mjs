/* Research-only isolated pointermove render deduplication. No ordinary
 * index/engine edits, no geometry change. Keep transition-to-light render
 * and every effective joint update; suppress redraw requests only for
 * an already active direct manipulation whose input does not change pose. */
import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import {buildShoulderCandidate} from '../shoulder-control-candidate-1500.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
export function buildNoopCandidate(){
 const base=buildShoulderCandidate();
 const a=" v572Activity();const old=pointers.get(e.pointerId),before=touchPair();";
 const b=" v572Activity(!directDrag);const old=pointers.get(e.pointerId),before=touchPair();";
 assert.equal(base.html.split(a).length,2);const html=base.html.replace(a,b);
 assert.equal(html.replace(b,a),base.html);
 return {base:base.html,html,engine:base.engine,manifest:{scope:"Research-only direct no-op pointermove render suppression; all effective poses, high-quality release and non-direct modes preserved.",baseSha256:H(base.html),candidateSha256:H(html),engineSha256:H(base.engine),releaseReady:false}};
}
