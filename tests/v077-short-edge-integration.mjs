// Tracked dev integration guard. Old helper remains available for stale-script fallback.
// Actual atlas short/wide checks are recorded separately; no device/release claims.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import '../joint-drag-v073.js';
import '../joint-drag-v077-edge.js';
const E0=globalThis.JointDragEngineV071,E1=globalThis.JointDragEngineV077Edge;assert.equal(E0.version,'0.73.0-viewport-stroke');assert.equal(E1.version,'0.77.0-short-edge');
const html=readFileSync(new URL('../index.html',import.meta.url),'utf8');
assert(html.indexOf('joint-drag-v073.js?v=0730')<html.indexOf('joint-drag-v077-edge.js?v=0771'));assert.match(html,/v71DragEngine=globalThis\.JointDragEngineV077Edge\|\|globalThis\.JointDragEngineV071\|\|null/);
const L=html.split('\n'),a=L.findIndex(x=>x.startsWith('function v73ViewportStroke(')),b=L.findIndex(x=>x.startsWith('function v622Drag('));assert(a>=0&&b>a);
const canvas={clientWidth:390,clientHeight:844,getBoundingClientRect:()=>({left:0,right:390,top:0,bottom:844})};
const make=e=>new Function('canvas','innerWidth','innerHeight','v71DragEngine',L.slice(a,b).join('\n')+';return v73ViewportStroke')(canvas,390,844,e);
const g0=make(E0),g1=make(E1),fall=make(undefined);const d={origin:[195,40],anchorPose:{elev:0}};assert.equal(fall(d,0,-7).stroke,80);assert.equal(g0(d,0,-7).stroke,80);assert.equal(g1(d,0,-7).stroke,38);assert.equal(g1({...d,anchorPose:{elev:60}},0,-7).stroke,80);
let count=0,wide=0,short=0;const ranges={elev:[0,180],plane:[0,90],elbow:[0,150]},rad=x=>x*Math.PI/180,point=p=>p;
for(const yaw of [0,45,90,180])for(const elev of [0,5,30,60,90,120,175,180])for(const angle of [0,45,90])for(const avail of [40,60,80,160,240]){
 const anchor={elev,plane:angle,elbow:41,axial:12,pronation:27},sign=elev<90?-1:1,d={origin:[195,sign<0?avail:844-avail],anchorPose:anchor},q0=g0(d,0,sign*7),q1=g1(d,0,sign*7),project=p=>[150*Math.sin(rad(p.elev))*Math.cos(rad(p.plane-yaw)),150*Math.cos(rad(p.elev))],opts={anchor,side:'right',field:'elev',point,project,ranges};
 const lock=(E,g)=>E.lockDirection({...opts,dx:0,dy:sign*7,strokePixels:g.stroke,minStrokePixels:g.min});let l0=lock(E0,q0),l1=lock(E1,q1),p0=anchor,p1=anchor,equal=true;
 for(let t=1;t<=avail;t++){const z0=E0.solve({...opts,lock:l0,current:p0,dx:0,dy:sign*t}),z1=E1.solve({...opts,lock:l1,current:p1,dx:0,dy:sign*t});if(JSON.stringify(z0)!==JSON.stringify(z1))equal=false;for(const k of ['elbow','axial','pronation'])assert.equal(z1[k],anchor[k]);p0=z0;p1=z1}
 if(avail>=160||l1.mode==='ray'){assert(equal,'long or middle stroke changed');if(avail>=160)wide++}
 if((elev===0||elev===180)&&l1.mode==='pole-plane-lock'&&avail<=80){assert.equal(p1.elev,elev===0?180:0);short++}
 assert.deepEqual(E1.solve({...opts,lock:l1,current:p1,dx:0,dy:0}),anchor);count++;
}
assert.deepEqual([count,wide,short],[480,192,72]);console.log(JSON.stringify({version:E1.version,cases:count,wideExact:wide,shortEndpoints:short,fallbackStroke:80,newStroke:38,releaseEligible:false}));

let extreme=0;
for(const yaw of [0,45,90,180])for(const elev of [0,180])for(const plane of [0,45,90])for(const avail of [18,24,32,40]){
 const anchor={elev,plane,elbow:41,axial:12,pronation:27},sign=elev===0?-1:1,d={origin:[195,sign<0?avail:844-avail],anchorPose:anchor},q=g1(d,0,sign*7),project=p=>[150*Math.sin(rad(p.elev))*Math.cos(rad(p.plane-yaw)),150*Math.cos(rad(p.elev))],opts={anchor,side:'right',field:'elev',point,project,ranges};
 assert.equal(q.stroke,avail-2);const a=E1.lockDirection({...opts,dx:0,dy:sign*7,strokePixels:q.stroke,minStrokePixels:q.min});assert.equal(a.mode,'pole-plane-lock');
 let cur=anchor,arr=[];for(let k=1;k<=avail-2;k++){cur=E1.solve({...opts,lock:a,current:cur,dx:0,dy:sign*k});arr.push(cur.elev);for(const key of ['elbow','axial','pronation'])assert.equal(cur[key],anchor[key]);}
 const sparse=E1.lockDirection({...opts,dx:0,dy:sign*(avail-2),strokePixels:q.stroke,minStrokePixels:q.min});const end=E1.solve({...opts,lock:sparse,current:anchor,dx:0,dy:sign*(avail-2)});
 assert.equal(cur.elev,elev===0?180:0);assert.deepEqual(cur,end);assert(arr.every((v,i)=>i===0||(sign<0?v>=arr[i-1]:v<=arr[i-1])));assert.equal(arr[6],elev);assert(arr[7]!== (elev===0?180:0));assert.deepEqual(E1.solve({...opts,lock:a,current:cur,dx:0,dy:0}),anchor);extreme++;
}
assert.equal(extreme,96);console.log(JSON.stringify({extremeNearEdgeCases:extreme,minReachableStroke:16,shortDeadzonePreserved:true,releaseEligible:false}));
