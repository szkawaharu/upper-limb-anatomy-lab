/* Exact extracted callback test. Synthetic isTrusted flag is intentional;
 * actual browser regressions separately. */
import assert from 'node:assert/strict';import {buildReleaseTailCandidate} from './release-tail-candidate0900.mjs';
const x=buildReleaseTailCandidate();
function extract(s,t){let i=s.indexOf(t);assert(i>=0,t);let j=s.indexOf('{',i),n=1;for(let k=j+1;k<s.length;k++){if(s[k]==='{')n++;else if(s[k]==='}')n--;if(!n)return s.slice(i,k+1)}throw Error(t)}
function handler(s,t){const i=s.indexOf("let pointers=new Map()");return extract(s.slice(i),"canvas.addEventListener('"+t+"',e=>")+" );"}
function make(html){
 const names=['clearHold','beginJointDrag','activateHold','touchPair','touchTripleCenter','updateTripleSwipe','updateTwistPair','twistSwipeSign','releasePointer','v77CameraTouchDelta','v73BeginHead','v73ReleaseHead'];if(html.includes('function v77CameraPairDelta'))names.push('v77CameraPairDelta');
 const funcs=names.map(n=>extract(html,'function '+n+'(')),headmove=extract(html,"canvas.addEventListener('pointermove',e=>{\n if(v73HeadOverlap?.pointerId")+",true);";
 const code=[...funcs,handler(html,'pointerdown'),handler(html,'pointermove'),headmove].join('\n');
 const src=`
 let pointers=new Map(),prevDistance=0,prevCenter=null,holdCandidate=null,holdTimer=null,directDrag=null,twistMode=false,twistPair=null,twistTouchField=null,tripleSwipe=null,tripleGestureLock=false,v572ManualFraming=false,v572OrbitNeedsFit=false,autoFit=false,grabMode=false,cameraGesture='rotate',v56Side='right',v71DragEngine=null,v77ShoulderLastSide=null,v73NeckDrag=null,v73HeadOverlap=null,v73NeckAngle=0;
 let state={yaw:0,pitch:0,zoom:5,target:[0,0,0]},activeTimer=null,requests=0,finishes=0,feedback=[],activity=[],dragCalls=[],pan=[0,0],cbs={},capture={};
 const settings={elev:0,plane:0,axial:0,elbow:0,pronation:0},els=new Map(),clamp=(v,a,b)=>Math.max(a,Math.min(b,v)),jointLabels={elev:'肩',pronation:'前腕',axial:'肩回旋'},jointPercent=new Set;
 const $=id=>{if(!els.has(id))els.set(id,{id,value:id==='directJointChoice'?'auto':'0',min:-90,max:90,checked:id==='v58Drag2D',classList:{add(){},remove(){}}});return els.get(id)};
 const canvas={setPointerCapture(){},addEventListener(k,fn,cap){(cap?capture:cbs)[k]=fn}};
 const document={querySelector(){return {classList:{add(){},remove(){}}}},querySelectorAll(){return []}};
 const setTimeout=fn=>{activeTimer=fn;return 1},clearTimeout=()=>{activeTimer=null};
 let hitMode='none';const v621Pick=(x,y,twist=false)=>hitMode==='none'?null:{field:twist?'pronation':'elev',side:'right'},v56ChooseSide=s=>{v56Side=s},v622Pose=()=>({...settings}),disableCameraAuto=()=>{$('cameraAuto').checked=false},feedbackJoint=(...a)=>feedback.push(a),v77ShoulderFinalFeedback=()=>{},v572Activity=(redraw=true)=>activity.push(redraw),request=()=>requests++,panCamera=(dx,dy)=>{pan[0]+=dx;pan[1]+=dy},fitPose=()=>{},v572FinishInteraction=()=>finishes++,v572QueuePose=()=>{},v622Drag=()=>false;
 const CervicalKinematics={beginDrag(x,y,n,yaw){return {x,y,n,yaw}},drag(s,x,y){return s.n+(x-s.x)*.5}},v73SetNeck=v=>{v73NeckAngle=v};
 const applyDirectDrag=e=>{if(directDrag?.pointerId!==e.pointerId)return false;dragCalls.push({origin:directDrag.origin.slice(),from:directDrag.last.slice(),to:[e.clientX,e.clientY]});directDrag.last=[e.clientX,e.clientY];return true};
 const stopDirectDrag=()=>{directDrag=null;clearHold()};
 ${code}
 function snap(){return {yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,pan:pan.slice(),pron:+$('pronation').value,axial:+$('axial').value,neck:v73NeckAngle,hold:!!holdCandidate,direct:directDrag?{id:directDrag.pointerId,origin:directDrag.origin.slice(),last:directDrag.last.slice()}:null,pointers:pointers.size,requests,finishes,tripleLock:tripleGestureLock,twistPair:!!twistPair,neckDrag:!!v73NeckDrag}}
 return {snap,config(mode,manual='auto'){twistMode=mode==='twist';cameraGesture=mode==='pan'?'pan':'rotate';hitMode=mode==='twist'||mode==='overlap'?'arm':'none';$('directJointChoice').value=manual},
 fire(kind,x,y,{id=1,type='touch',trusted=true}={}){let stop=false;const e={clientX:x,clientY:y,pointerId:id,pointerType:type,type:kind,isTrusted:trusted,preventDefault(){},stopImmediatePropagation(){stop=true}};if(kind==='pointermove')capture.pointermove?.(e);if(['pointerup','pointercancel','lostpointercapture'].includes(kind))v73ReleaseHead(e);if(!stop){if(kind==='pointerdown'||kind==='pointermove')cbs[kind](e);else releasePointer(e)}return snap()},
 head(x,y){v73BeginHead({pointerId:1,pointerType:'touch',clientX:x,clientY:y})},overlap(x,y){hitMode='arm';cbs.pointerdown({pointerId:1,pointerType:'touch',clientX:x,clientY:y});v73HeadOverlap={pointerId:1,x,y,neck:0,yaw:0}},
 hold(){activeTimer?.();return snap()}}
 `;return new Function(src)();
}
const same=(a,b)=>{for(const f of ['yaw','pitch','zoom','pron','axial','neck'])assert(Math.abs(a[f]-b[f])<1e-9,f+':'+a[f]+' vs '+b[f]);for(let i=0;i<2;i++)assert(Math.abs(a.pan[i]-b.pan[i])<1e-9);for(const f of ['pointers','hold','direct','tripleLock','twistPair','neckDrag'])assert.deepEqual(a[f],b[f],f)};
let total=0,seed=1234,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32};
for(let i=0;i<500;i++){
 const mode=['orbit','pan','pinch','twist','triple','head','overlap'][i%7],a=make(x.base),b=make(x.html);a.config(mode,i%2?'axial':'pronation');b.config(mode,i%2?'axial':'pronation');
 let id=1,pt=[100,100],final=[100+8+rand()*35,100+rand()*20];if(mode==='head'){a.head(...pt);b.head(...pt)}
 else if(mode==='overlap'){a.overlap(...pt);b.overlap(...pt);final=[130,102]}
 else {
  for(const w of[a,b])w.fire('pointerdown',...pt,{id:1});
  if(['pinch','twist','triple'].includes(mode)){id=2;pt=[140,130];final=[155+rand()*15,135+rand()*15];for(const w of[a,b])w.fire('pointerdown',...pt,{id:2})}
  if(mode==='triple'){id=3;pt=[180,120];final=[190+rand()*30,125+rand()*12];for(const w of[a,b])w.fire('pointerdown',...pt,{id:3})}
 }
 a.fire('pointermove',...final,{id});a.fire('pointerup',...final,{id});b.fire('pointerup',...final,{id});same(a.snap(),b.snap());
 if(id>1)for(let j=id-1;j>=1;j--){a.fire('pointerup',j===1?100:140,j===1?100:130,{id:j});b.fire('pointerup',j===1?100:140,j===1?100:130,{id:j});same(a.snap(),b.snap())}
 const before=b.snap();b.fire('lostpointercapture',...final,{id});const after=b.snap();same(before,after);assert.equal(after.finishes,before.finishes,'duplicate finish');total++;
}
for(const kind of ['pointercancel','lostpointercapture','pointerup'])for(const trusted of [false,true]){
 if(kind==='pointerup'&&trusted)continue;
 for(const mode of ['orbit','pinch','twist','triple','head']){
  const a=make(x.html);a.config(mode,'axial');let id=1;if(mode==='head')a.head(100,100);else{
  a.fire('pointerdown',100,100,{id});if(mode==='pinch'||mode==='twist'||mode==='triple'){id=2;a.fire('pointerdown',140,130,{id})}if(mode==='triple'){id=3;a.fire('pointerdown',180,120,{id})}}
  const before=a.snap();a.fire(kind,220,190,{id,trusted});const after=a.snap();
  for(const f of ['yaw','pitch','zoom','pron','axial','neck'])assert.equal(before[f],after[f],mode+'/'+kind+'/'+f);
 }
}
console.log(JSON.stringify({scope:'Mocked state, exact extracted source callbacks, simulated trusted flag; no physical-device proof.',completeReleaseCases:total,cancelUntrustedCases:25,releaseReady:false}));
