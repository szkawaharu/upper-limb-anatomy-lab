/* Deterministic state-machine probe of exact extracted event callbacks.
 * Mock DOM/camera only; event isTrusted flag is simulated, not a browser proof. */
import assert from 'node:assert/strict';import {buildHoldSlopCandidate} from './hold-slop-candidate0900.mjs';
const x=buildHoldSlopCandidate();
function extract(s,token){let i=s.indexOf(token);assert(i>=0,token);let j=s.indexOf('{',i),n=1;for(let k=j+1;k<s.length;k++){if(s[k]==='{')n++;else if(s[k]==='}')n--;if(n===0)return s.slice(i,k+1)}throw Error('braces '+token)}
function handler(s,t){const p=s.indexOf("let pointers=new Map()");assert(p>=0);return extract(s.slice(p),"canvas.addEventListener('"+t+"',e=>")+" );"}
function make(html){
 const funcs=['clearHold','beginJointDrag','activateHold','touchPair','releasePointer'].map(n=>extract(html,'function '+n+'('));if(html.includes('function v77CameraTouchDelta'))funcs.push(extract(html,'function v77CameraTouchDelta('));
 const code=[...funcs,handler(html,'pointerdown'),handler(html,'pointermove')].join('\n');
 // Exact inputs and exact state changes in extracted callbacks, mocked camera.
 const src=`
 let pointers=new Map(),prevDistance=0,prevCenter=null,holdCandidate=null,holdTimer=null,directDrag=null,twistMode=false,twistPair=null,twistTouchField=null,tripleSwipe=null,tripleGestureLock=false,v572ManualFraming=false,v572OrbitNeedsFit=false,autoFit=false,grabMode=false,cameraGesture='rotate',v56Side='right',v71DragEngine=null,v77ShoulderLastSide=null;
 let state={yaw:0,pitch:0,zoom:5,target:[0,0,0]},activeTimer=null,requests=0,finishes=0,feedback=[],activity=[],dragCalls=[],pan=[0,0],cbs={};
 const settings={elev:0,plane:0,axial:0,elbow:0},els=new Map(),clamp=(v,a,b)=>Math.max(a,Math.min(b,v)),jointLabels={elev:'肩'},jointPercent=new Set;
 const $=id=>{if(!els.has(id))els.set(id,{id,value:id==='directJointChoice'?'auto':'0',checked:id==='v58Drag2D',classList:{add(){},remove(){} }});return els.get(id)};
 const canvas={setPointerCapture(){},addEventListener(k,fn){cbs[k]=fn}};
 const document={querySelector(){return {classList:{add(){},remove(){}}}}};
 const setTimeout=fn=>{activeTimer=fn;return 1},clearTimeout=()=>{activeTimer=null};
 const v621Pick=()=>({field:'elev',side:'right'}),v56ChooseSide=s=>{v56Side=s},v622Pose=()=>({...settings}),disableCameraAuto=()=>{$('cameraAuto').checked=false},feedbackJoint=(...a)=>feedback.push(a),v77ShoulderFinalFeedback=()=>{},v572Activity=(redraw=true)=>activity.push(redraw),request=()=>requests++,panCamera=(dx,dy)=>{pan[0]+=dx;pan[1]+=dy},fitPose=()=>{},v572FinishInteraction=()=>finishes++,v572QueuePose=()=>{},v622Drag=()=>false;
 const touchTripleCenter=()=>null,updateTripleSwipe=()=>true,updateTwistPair=()=>true;
 const applyDirectDrag=e=>{if(directDrag?.pointerId!==e.pointerId)return false;dragCalls.push({origin:directDrag.origin.slice(),from:directDrag.last.slice(),to:[e.clientX,e.clientY]});directDrag.last=[e.clientX,e.clientY];return true};
 const stopDirectDrag=()=>{directDrag=null;clearHold()};
 ${code}
 function snap(){return {yaw:state.yaw,pitch:state.pitch,pan:pan.slice(),hold:!!holdCandidate,direct:directDrag?{origin:directDrag.origin.slice(),last:directDrag.last.slice()}:null,pointers:pointers.size,requests,finishes,dragCalls:dragCalls.slice(),timer:!!activeTimer,activity:activity.slice()}}
 return {snap,config(panMode=false,invert=false,grab=false){cameraGesture=panMode?'pan':'rotate';$('invertRotationSwipe').checked=invert;grabMode=grab},fire(kind,x,y,{id=1,type='touch',trusted=true}={}){const e={clientX:x,clientY:y,pointerId:id,pointerType:type,type:kind,isTrusted:trusted};if(kind==='pointerdown'||kind==='pointermove')cbs[kind](e);else releasePointer(e);return snap()},hold(){const f=activeTimer;activeTimer=null;f?.();return snap()}}
 `;
 return new Function(src)();
}
const near=(a,b)=>Math.abs(a-b)<1e-10;
let n=0,seed=0x3a12bfa1,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32};
for(let z=0;z<1000;z++){
 const pan=z%2===0,invert=z%3===0,a=make(x.base),b=make(x.html);a.config(pan,invert);b.config(pan,invert);
 const sx=100+rand()*20,sy=200+rand()*20;
 for(const m of[a,b])m.fire('pointerdown',sx,sy);
 const jitter=[];for(let i=0;i<1+z%5;i++){const theta=rand()*Math.PI*2,r=rand()*8;const q=[sx+r*Math.cos(theta),sy+r*Math.sin(theta)];jitter.push(q);for(const m of[a,b])m.fire('pointermove',...q)}
 const before=b.snap();assert(before.hold&&!before.direct&&before.yaw===0&&before.pitch===0&&before.pan.every(v=>v===0));
 if(z%4===0){
  const end=jitter.at(-1);b.hold();assert.deepEqual(b.snap().direct.origin,end);b.fire('pointermove',end[0],end[1]-40);assert.deepEqual(b.snap().dragCalls[0].origin,end);
  b.fire('pointerup',end[0],end[1]-40);assert(!b.snap().hold&&!b.snap().direct&&!b.snap().pointers);
 }else if(z%4===1){
  // Intentional camera swipe, cumulative end delta equals baseline in the
  // unclamped camera range, despite many pre-threshold jitter samples.
  const end=[sx+22,sy-25];for(const m of[a,b]){m.fire('pointermove',...end);m.fire('pointerup',...end)}
  const A=a.snap(),B=b.snap();assert(!B.hold&&!B.direct&&!B.pointers);assert(near(A.yaw,B.yaw)&&near(A.pitch,B.pitch)&&A.pan.every((v,i)=>near(v,B.pan[i])));
 }else if(z%4===2){
  const end=jitter.at(-1);b.fire('pointercancel',...end);const q=b.snap();assert(!q.direct&&!q.hold&&!q.timer&&!q.pointers&&q.yaw===0&&q.pitch===0&&q.pan.every(v=>v===0));
 }else{
  const end=[sx+22,sy-25];b.fire('pointerup',...end);const q=b.snap();assert(!q.direct&&!q.hold&&!q.pointers);
  if(pan)assert(near(q.pan[0],22)&&near(q.pan[1],-25));else assert(near(q.yaw,22*.008*(invert?-1:1))&&near(q.pitch,-25*.008*(invert?-1:1)));
  b.fire('lostpointercapture',...end);const after=b.snap();assert(near(q.yaw,after.yaw)&&near(q.pitch,after.pitch)&&q.pan.every((v,i)=>near(v,after.pan[i])));
 }
 n++;
}
for(const kind of ['pointerup','pointercancel','lostpointercapture']){
 const a=make(x.html);a.fire('pointerdown',100,100);a.fire(kind,120,125,{trusted:false});const q=a.snap();assert(q.yaw===0&&q.pitch===0&&q.pan.every(v=>v===0)&&q.pointers===0&&!q.hold)
}
for(const type of ['mouse','pen']){
 const a=make(x.base),b=make(x.html);for(const m of[a,b]){m.fire('pointerdown',100,100,{type});m.fire('pointermove',105,103,{type});m.hold();m.fire('pointermove',110,80,{type});m.fire('pointerup',110,80,{type});}
 assert.deepEqual(a.snap(),b.snap());
}
console.log(JSON.stringify({scope:'Exact extracted source callback state simulation; trusted flag synthetic here, no DOM/device claim.',cases:n,untrustedReleaseGuards:3,nonTouchExact:2,releaseReady:false}));
