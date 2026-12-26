// Research-only short-edge pilot. Keep existing long-stroke mapping exactly.
import { makeBaseline,makePilot } from './drag-pole-edge-20261226.mjs';
import { pathToFileURL } from 'node:url';
import { mkdirSync,writeFileSync } from 'node:fs';
import assert from 'node:assert/strict';
const B=makeBaseline(),P=makePilot();
export function makeShort(){const needle="clamp((150-strokePixels)/120,.25,.75)";assert.equal(P.helper.split(needle).length,2);return {...P,helper:P.helper.replace(needle,"clamp((140-strokePixels)/100,0,.75)")}}
const L=B.index.split('\n'),math=L.filter(x=>x.startsWith("const V=(x=0")||x.startsWith("const Q=(x=0")||x.startsWith("function transform(")).join('\n');
const a=L.findIndex(x=>x.startsWith('function v622Point(')),b=L.findIndex(x=>x.startsWith('function v622Pose('));assert(a>=0&&b>a);
const F=new Function("state","canvas","v56Mid",math+"\nconst realReady=false,v56Reflect=p=>[2*v56Mid()-p[0],p[1],p[2]];"+L.slice(a,b).join('\n')+`\nfunction projector(){const z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)];const x=norm(cross([0,1,0],z)),y=cross(z,x),s=Math.max(1,canvas.clientHeight)/Math.max(.01,state.zoom);return (p,side)=>{if(side==='left')p=v56Reflect(p);return [dot(p,x)*s,-dot(p,y)*s]}};return {v622Point,v622Project,projector};`);
const engine=s=>new Function(s+";return globalThis.JointDragEngineV071")(),O=engine(B.helper),N=engine(makeShort().helper);
const R={elev:[0,180],plane:[0,90],elbow:[0,150]},cv={clientWidth:390,clientHeight:844,getBoundingClientRect:()=>({left:0,right:390,top:0,bottom:844})};
const makeStroke=s=>new Function('canvas','innerWidth','innerHeight',s+';return v73ViewportStroke')(cv,390,844),v0=makeStroke(B.viewport),v1=makeStroke(P.viewport);
export function runShortMath(){
 let cases=0,returned=0,coalesced=0,exactMid=0,wideCases=0,wideExact=0,poleOld=0,poleNew=0,steps=0;const groups={};
 for(const yaw of [0,Math.PI/4,Math.PI/2,Math.PI,5*Math.PI/4])for(const pitch of [-.7,.12,.7])for(const side of ["left","right"])for(const sync of [false,true])for(const elev of [0,5,10,30,60,90,120,170,175,180])for(const plane of [0,45,90])for(const av of [40,60,80,100,160,240,360]){
  const {v622Point,projector}=F({yaw,pitch,zoom:6},cv,()=>.1),anchor={elev,plane,elbow:41,axial:12,pronation:27,sync,reverseElbow:false},sign=elev<=90?-1:1,d={origin:[195,sign<0?av:844-av],anchorPose:anchor},a=v0(d,0,sign*7),b=v1(d,0,sign*7),opts={anchor,side,field:"elev",point:v622Point,project:projector(),ranges:R},make=(E,x)=>E.lockDirection({...opts,dx:0,dy:sign*7,strokePixels:x.stroke,minStrokePixels:x.min});
  let l0=make(O,a),l1=make(N,b),p0=anchor,p1=anchor,m0=0,m1=0,mismatch=false;const pole=l1.mode==="pole-plane-lock";
  for(let t=1;t<=av;t++){const q0=O.solve({...opts,lock:l0,current:p0,dx:0,dy:sign*t}),q1=N.solve({...opts,lock:l1,current:p1,dx:0,dy:sign*t});if(JSON.stringify(q0)!==JSON.stringify(q1))mismatch=true;for(const k of ['elbow','axial','pronation','sync','reverseElbow'])assert.equal(q1[k],anchor[k]);m0=Math.max(m0,Math.abs(q0.elev-p0.elev));m1=Math.max(m1,Math.abs(q1.elev-p1.elev));p0=q0;p1=q1;steps++}
  if(!pole){assert(!mismatch,'nonpole changes');exactMid++}if(av>=160){wideCases++;assert(!mismatch,'wide changes');wideExact++}
  const sparse=N.lockDirection({...opts,dx:0,dy:sign*av,strokePixels:b.stroke,minStrokePixels:b.min});assert.deepEqual(N.solve({...opts,lock:sparse,current:anchor,dx:0,dy:sign*av}),p1);coalesced++;assert.deepEqual(N.solve({...opts,lock:l1,current:p1,dx:0,dy:0}),anchor);returned++;
  if(pole&&(elev===0||elev===180)){const end=elev===0?180:0,g=groups[av]??{cases:0,baselineFull:0,pilotFull:0,baselineMax:0,pilotMax:0};g.cases++;g.baselineFull+=Number(p0.elev===end);g.pilotFull+=Number(p1.elev===end);g.baselineMax=Math.max(g.baselineMax,m0);g.pilotMax=Math.max(g.pilotMax,m1);poleOld+=Number(p0.elev===end);poleNew+=Number(p1.elev===end)}
  cases++;
 }
 assert.deepEqual([cases,steps,returned,coalesced,exactMid,wideCases,wideExact,poleOld,poleNew],[12600,1872000,12600,12600,5040,5400,5400,1800,2520]);
 return {scope:'Exact procedural fallback, not live atlas/touch',cases,steps,returned,coalesced,exactMid,wideCases,wideExact,poleOld,poleNew,groups,releaseEligible:false}
}
if(process.argv[1]&&import.meta.url===pathToFileURL(process.argv[1]).href){const r=runShortMath();mkdirSync('test-results/pole-edge-short-20261226',{recursive:true});writeFileSync('test-results/pole-edge-short-20261226/math.json',JSON.stringify(r,null,2)+'\n');console.log(JSON.stringify(r))}
