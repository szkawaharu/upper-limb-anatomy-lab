import assert from "node:assert/strict";
import {selectExactDisplayPose as fn,isCurrentPoseSelection as current} from "./exact-display-pose-policy-v077.mjs";
const scene="right:p90:ax0:neck0";
const pose=(angle,o={})=>({angle,sceneKey:scene,completeExact:true,allRequiredChartsVerified:true,...o});
const mk=()=>({requested:{angle:44,sceneKey:scene,generation:12},displayed:{angle:0,sceneKey:scene},available:[pose(0),pose(11),pose(22),pose(34)],moving:true,nowMs:1000,lastCommitMs:800});
const cases=[
["cached progress without approximation",x=>{}, "intermediate",34],
["final target priority",x=>x.available.push(pose(44)), "final",44],
["release waits exact",x=>x.moving=false,"wait",0],
["release with exact commits",x=>{x.moving=false;x.available.push(pose(44))},"final",44],
["wrong scene not selected",x=>x.available=[pose(35,{sceneKey:"left:p90"})],"wait",0],
["unverified chart not selected",x=>x.available.push(pose(43,{allRequiredChartsVerified:false})),"intermediate",34],
["incomplete frame not selected",x=>x.available.push(pose(43,{completeExact:false})),"intermediate",34],
["no overshoot",x=>x.available.push(pose(45)),"intermediate",34],
["reverse moves toward target",x=>{x.displayed.angle=44;x.requested.angle=5;x.available.push(pose(8),pose(46));},"intermediate",8],
["reverse no undershoot",x=>{x.displayed.angle=34;x.requested.angle=25;x.available=[pose(24),pose(35)]},"wait",34],
["scene switch waits exact",x=>x.displayed.sceneKey="other","wait",0],
["scene switch exact okay",x=>{x.displayed.sceneKey="other";x.available.push(pose(44))},"final",44],
["cadence limit",x=>x.lastCommitMs=950,"wait",0],
["clock goes backwards",x=>x.lastCommitMs=1100,"wait",0],
["exact ignores cadence wait",x=>{x.lastCommitMs=950;x.available.push(pose(44))},"final",44],
["bad requested angle",x=>x.requested.angle=NaN,"wait",0],
["same exact pose not redrawn",x=>{x.displayed.angle=44;x.available.push(pose(44))},"wait",44],
["already requested with no exact cache",x=>x.displayed.angle=44,"wait",44],
["empty cache",x=>x.available=[],"wait",0],
["invalid generation",x=>x.requested.generation=-1,"wait",0]
];
let rows=cases.map(([name,mutate,action,angle])=>{let x=mk();mutate(x);const r=fn(x);assert.equal(r.action,action,name);assert.equal(r.displayedAngle,angle,name);return{name,action:r.action,angle:r.displayedAngle,reason:r.reason}});
for(let i=0;i<128;i++){
 const x=mk();x.displayed.angle=(i*7)%181;x.requested.angle=(i*19+3)%181;x.requested.generation=i;
 x.moving=i%5!==0;x.available=Array.from({length:12},(_,k)=>pose((i*11+k*13)%181,{allRequiredChartsVerified:k%4!==0,sceneKey:k%7===0?"other":scene}));
 if(i%3===0)x.available.push(pose(x.requested.angle));
 const r=fn(x),ready=x.available.filter(p=>p.completeExact&&p.allRequiredChartsVerified&&p.sceneKey===scene);
 if(r.action!=="wait"){
  assert.equal(ready.some(p=>p.angle===r.displayedAngle),true);
  assert.equal(r.requestedAngle,x.requested.angle);assert.equal(r.generation,i);
  if(r.action==="intermediate")assert.equal(x.moving&&(r.displayedAngle>Math.min(x.displayed.angle,x.requested.angle)&&r.displayedAngle<Math.max(x.displayed.angle,x.requested.angle)),true);
  if(r.action==="final")assert.equal(r.displayedAngle,x.requested.angle);
 }
 if(ready.some(p=>p.angle===x.requested.angle)&&x.displayed.angle!==x.requested.angle)assert.equal(r.action,"final");
 rows.push({name:"deterministic path "+i,action:r.action,angle:r.displayedAngle,reason:r.reason})
}
for(let i=0;i<24;i++){
 const x=mk();if(i%2)x.available.push(pose(44));const r=fn(x),later={...x.requested};
 const action=i%6;let moving=true,want=true;
 if(action===1){later.generation++;want=false}
 if(action===2){later.sceneKey="other";want=false}
 if(action===3){later.angle=43;want=false}
 if(action===4){moving=false;want=r.action==="final"}
 if(action===5){later.generation++;later.angle=22;want=false}
 assert.equal(current(r,later,moving),want);
 rows.push({name:"commit revalidation "+i,action:r.action,accepted:want})
}
console.log(JSON.stringify({scope:"Synthetic selection policy only; actual rendering and gate integration not performed.",passed:rows.length,rows},null,2));