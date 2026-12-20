// Development-only native range adapter. The app owns the canonical pose and
// commits it synchronously after prepare has verified that pose's assets.
// Install before stock handlers. apply's optional synchronous synthetic
// input/change dispatch is allowed through to the stock renderer.
import {makePoseGate} from './pose_gate.mjs';

export function bindPoseRange({range,readAngle,allowed,prepare,apply}){
  let publishing=false;
  const supported=a=>Number.isFinite(a)&&allowed(a);
  const gate=makePoseGate({allowed:supported,prepare,apply(angle){
    publishing=true;
    try {
      range.value=String(angle);
      return apply(angle)===true && readAngle()===angle;
    } finally {
      // Reset the control even if the app refused the commit.
      range.value=String(readAngle());
      publishing=false;
    }
  }});
  function hold(e,committed){
    range.value=String(committed);
    e.stopImmediatePropagation();
  }
  function onRange(e){
    if(publishing)return;
    // Programmatic changes and all out-of-scope gestures keep stock
    // behavior, but must invalidate an older in-flight in-scope request.
    const next=Number(range.value), committed=readAngle();
    if(!e.isTrusted || !supported(committed) || !supported(next)){
      gate.cancel();return;
    }
    const state=gate.read();
    if(e.type==='change' && next===committed && state.busy){
      // A native change may report the thumb value restored by input.
      hold(e,committed);return;
    }
    if(next===committed){
      gate.cancel();return;
    }
    hold(e,committed);
    gate.propose(next);
  }
  function onKey(e){
    if(!e.isTrusted || e.defaultPrevented || e.shiftKey || e.altKey || e.metaKey || e.ctrlKey)return;
    const direction={ArrowRight:1,ArrowUp:1,ArrowLeft:-1,ArrowDown:-1}[e.key];
    if(!direction)return;
    const committed=readAngle(), state=gate.read();
    if(!supported(committed))return;
    const base=state.busy&&state.requested!==null?state.requested:committed;
    const step=Number(range.step);
    if(!Number.isFinite(step)||step<=0)return;
    // Snap based on the native grid, rather than accumulating float error.
    const min=Number(range.min);
    const next=Number((min+(Math.round((base-min)/step)+direction)*step).toPrecision(14));
    if(!supported(next)){
      // Let native keyboard behavior proceed using the last committed thumb.
      gate.cancel();return;
    }
    e.preventDefault();
    if(next===committed)gate.cancel();
    else gate.propose(next);
  }
  range.addEventListener('input',onRange,true);
  range.addEventListener('change',onRange,true);
  range.addEventListener('keydown',onKey,true);
  return Object.freeze({read:gate.read,cancel:gate.cancel,dispose(){
    gate.cancel();
    range.removeEventListener('input',onRange,true);
    range.removeEventListener('change',onRange,true);
    range.removeEventListener('keydown',onKey,true);
  }});
}
