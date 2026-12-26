// Research only; not imported by the application, no release gate.
// Run from repository root: node research/drag-pole-edge-20261226.mjs
import { readFileSync, mkdirSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { pathToFileURL } from 'node:url';
const index=readFileSync('index.html','utf8'),helper=readFileSync('joint-drag-v073.js','utf8');
const blob=s=>{const b=Buffer.from(s);return createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')};
const baseline={index:'3361fef138b8406f5eecf24c18453115a85fcec5',helper:'93ea0fd54b8bd08251ac1bff82fa2b03838e41ea'};
if(blob(index)!==baseline.index||blob(helper)!==baseline.helper)throw Error('Exact tracked sources changed; re-evaluate prototype before using it');
const lines=index.split('\n');
const between=(a,b)=>{const i=lines.findIndex(l=>l.startsWith(a)),j=lines.findIndex(l=>l.startsWith(b));if(i<0||j<=i)throw Error('source markers');return lines.slice(i,j).join('\n')};
const viewport=between('function v73ViewportStroke(','function v622Drag(');
function once(s,a,b){if(s.split(a).length!==2)throw Error('unexpected source marker: '+a);return s.replace(a,b)}
export function makePilot(){
 const h=once(once(helper,"for(const table of parts)for(const row of table)row[1]*=scale;","// Pilot: ease angle progress only at elevation poles, where projected travel degenerates.\n const angleBlend=lock.mode==='pole-plane-lock'?clamp((150-strokePixels)/120,.25,.75):0;\n for(const table of parts){\n  const last=table[table.length-1],distance=last[1]*scale,endLambda=last[0];\n  for(const row of table){\n   const angular=endLambda===0?0:distance*(row[0]/endLambda);\n   row[1]=(row[1]*scale)*(1-angleBlend)+angular*angleBlend;\n  }\n }"),"Math.max(80,Math.min(120,minStrokePixels))","Math.max(mode==='pole-plane-lock'?40:80,Math.min(120,minStrokePixels))");
 const v=once(viewport,"const available=Math.max(0,Math.min(...limits)),stroke=Math.min(normal,Math.max(80,available-12));","const floor=d?.anchorPose&&(d.anchorPose.elev<=10||d.anchorPose.elev>=170)?40:80;\n const available=Math.max(0,Math.min(...limits)),stroke=Math.min(normal,Math.max(floor,available-12));");
 return {index:once(index,viewport,v),helper:h,viewport:v};
}
export function makeBaseline(){return {index,helper,viewport}}
const math=lines.filter(x=>x.startsWith("const V=(x=0")||x.startsWith("const Q=(x=0")||x.startsWith("function transform(")).join('\n');
const pointProject=between("function v622Point(","function v622Pose(");
const factory=new Function("state","canvas","v56Mid",math+"\nconst realReady=false,v56Reflect=p=>[2*v56Mid()-p[0],p[1],p[2]];"+pointProject+`\nfunction projector(){const z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)];const x=norm(cross([0,1,0],z)),y=cross(z,x),s=Math.max(1,canvas.clientHeight)/Math.max(.01,state.zoom);return (p,side)=>{if(side==='left')p=v56Reflect(p);return [dot(p,x)*s,-dot(p,y)*s]}};return {v622Point,v622Project,projector};`);
const engine=s=>new Function(s+";return globalThis.JointDragEngineV071")();
const eq=(a,b,msg)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(msg)};
export function runMath(){
 const orig=engine(helper),pilot=makePilot(),P=engine(pilot.helper),R={elev:[0,180],plane:[0,90],elbow:[0,150]},cv={clientWidth:390,clientHeight:844,getBoundingClientRect:()=>({left:0,right:390,top:0,bottom:844})};
 const stroke=(src)=>new Function("canvas","innerWidth","innerHeight",src+";return v73ViewportStroke")(cv,390,844),stroke0=stroke(viewport),stroke1=stroke(pilot.viewport);
 let cases=0,equalMid=0,poleFull=0,oldFull=0,steps=0,returnPass=0,sp=0,oldMax=0,newMax=0;const edgeSummary={};
 for(const yaw of [0,Math.PI/4,Math.PI/2,Math.PI,5*Math.PI/4])for(const pitch of [-.7,.12,.7])for(const side of ["left","right"])for(const sync of [false,true])for(const elev of [0,5,10,30,60,90,120,170,175,180])for(const plane of [0,45,90])for(const avail of [40,60,80,100,240]){
  const {v622Point,projector}=factory({yaw,pitch,zoom:6},cv,()=>.1),anchor={elev,plane,elbow:41,axial:12,pronation:27,sync,reverseElbow:false};
  const sign=elev<=90?-1:1,direction={origin:[195,sign<0?avail:844-avail],anchorPose:anchor},A=stroke0(direction,0,sign*7),B=stroke1(direction,0,sign*7);
  const opts={anchor,side,field:"elev",point:v622Point,project:projector(),ranges:R},make=(e,s)=>e.lockDirection({...opts,dx:0,dy:sign*7,strokePixels:s.stroke,minStrokePixels:s.min});
  let lo=make(orig,A),ln=make(P,B),p0=anchor,p1=anchor,m0=0,m1=0;const pole=ln.mode==='pole-plane-lock';
  for(let t=1;t<=avail;t++){
   const n0=orig.solve({...opts,lock:lo,current:p0,dx:0,dy:sign*t}),n1=P.solve({...opts,lock:ln,current:p1,dx:0,dy:sign*t});
   for(const q of [n0,n1])for(const k of ["elbow","axial","pronation","sync","reverseElbow"])eq(q[k],anchor[k],"other joint changed");
   if(!pole)eq(n0,n1,"nonpole difference");
   m0=Math.max(m0,Math.abs(n0.elev-p0.elev));m1=Math.max(m1,Math.abs(n1.elev-p1.elev));p0=n0;p1=n1;steps++;
  }
  const sparseLock=P.lockDirection({...opts,dx:0,dy:sign*avail,strokePixels:B.stroke,minStrokePixels:B.min});
  eq(P.solve({...opts,lock:sparseLock,current:anchor,dx:0,dy:sign*avail}),p1,"sparse endpoint");sp++;
  eq(P.solve({...opts,lock:ln,current:p1,dx:0,dy:0}),anchor,"return");returnPass++;
  if(pole&&(elev===0||elev===180)){
   const end=elev===0?180:0;poleFull+=Number(p1.elev===end);oldFull+=Number(p0.elev===end);oldMax=Math.max(oldMax,m0);newMax=Math.max(newMax,m1);
   const k=String(avail),q=edgeSummary[k]??{cases:0,oldFull:0,newFull:0,oldMax:0,newMax:0};q.cases++;q.oldFull+=Number(p0.elev===end);q.newFull+=Number(p1.elev===end);q.oldMax=Math.max(q.oldMax,m0);q.newMax=Math.max(q.newMax,m1);edgeSummary[k]=q;
  }
  if(!pole)equalMid++;cases++;
 }
 const motion={cases,steps,returnPass,sparseEndpointPass:sp,nonpoleExactCases:equalMid,poleFull,oldFull,oldMax,newMax,edgeSummary};
 eq([cases,steps,returnPass,sp,equalMid,poleFull,oldFull,oldMax,newMax],[9000,936000,9000,9000,3600,1800,1080,16,7],"pilot replay");
 // Separate exact projection-factorization experiment. Do not integrate it with gain changes.
 let projCases=0,equalSteps=0,projectionCalls=0,maxCalls=0;const by={};
 for(const yaw of [0,Math.PI/4,Math.PI/2,Math.PI,5*Math.PI/4])for(const pitch of [-.7,.12,.7])for(const side of ["right","left"])for(const elev of [0,5,10,30,60,90,120,170,175,180])for(const plane of [0,45,90])for(const sync of [false,true])for(const [dx,dy] of [[0,-120],[100,-65],[-100,65],[0,120]]){
  const {v622Point,v622Project,projector}=factory({yaw,pitch,zoom:6},cv,()=>.1),anchor={elev,plane,elbow:41,axial:12,pronation:27,sync,reverseElbow:false};let count=0,c2=0;
  const cached=projector(),old=(p,s)=>{count++;return v622Project(p,s)},newer=(p,s)=>{c2++;return cached(p,s)},opts={anchor,side,field:"elev",point:v622Point,ranges:R,strokePixels:120,minStrokePixels:120};
  let a=orig.lockDirection({...opts,project:old,dx:dx/12,dy:dy/12}),b=orig.lockDirection({...opts,project:newer,dx:dx/12,dy:dy/12});eq(a,b,"lock");let p1=anchor,p2=anchor;const mode=a.mode;
  for(let k=1;k<=12;k++){const x=dx*k/12,y=dy*k/12,l={...opts,dx:x,dy:y,finalize:k===12};a=orig.refineDirection({...l,lock:a,current:p1,project:old});b=orig.refineDirection({...l,lock:b,current:p2,project:newer});p1=orig.solve({...l,lock:a,current:p1,project:old});p2=orig.solve({...l,lock:b,current:p2,project:newer});eq(p1,p2,"pose");eq(a,b,"lock");equalSteps++}
  eq(orig.solve({...opts,lock:a,current:p1,dx:0,dy:0,project:old}),anchor,"projection return");eq(count,c2,"counts");projCases++;projectionCalls+=count;maxCalls=Math.max(maxCalls,count);const q=by[mode]??{cases:0,projections:0,max:0};q.cases++;q.projections+=count;q.max=Math.max(q.max,count);by[mode]=q;
 }
 eq([projCases,equalSteps,projectionCalls,maxCalls],[7200,86400,1329520,277],"projection replay");
 return {scope:"Tracked source's actual JS helper and procedural-fallback kinematics, not real-geometry, browser, touch, FPS, clinical or release evidence",baseline,pilotBlob:{index:blob(pilot.index),helper:blob(pilot.helper)},motion,projection:{cases:projCases,equalSteps,projectionCalls,maxCalls,by},releaseEligible:false}
}
if(process.argv[1]&&import.meta.url===pathToFileURL(process.argv[1]).href){
 const r=runMath();mkdirSync('test-results/drag-pole-edge-20261226',{recursive:true});writeFileSync('test-results/drag-pole-edge-20261226/math.json',JSON.stringify(r,null,2)+'\n');console.log(JSON.stringify(r,null,2));
}
