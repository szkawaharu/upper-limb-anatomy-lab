// Supplemental 8-direction mathematical audit of pole-edge prototype.
// Research only, no actual model/render/device claim. Run from repository root.
import { makePilot,makeBaseline } from './drag-pole-edge-20261226.mjs';
import { mkdirSync,writeFileSync } from 'node:fs';
const B=makeBaseline(),C=makePilot(),lines=B.index.split('\n');
const getEngine=s=>new Function(s+';return globalThis.JointDragEngineV071')();
const orig=getEngine(B.helper),P=getEngine(C.helper);
const math=lines.filter(x=>x.startsWith('const V=(x=0')||x.startsWith('const Q=(x=0')||x.startsWith('function transform(')).join('\n');
const a=lines.findIndex(x=>x.startsWith('function v622Point(')),b=lines.findIndex(x=>x.startsWith('function v622Pose('));
if(a<0||b<=a)throw Error('source markers');
const F=new Function('state','canvas','v56Mid',math+'\nconst realReady=false,v56Reflect=p=>[2*v56Mid()-p[0],p[1],p[2]];'+lines.slice(a,b).join('\n')+`\nfunction projector(){const z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)];const x=norm(cross([0,1,0],z)),y=cross(z,x),s=Math.max(1,canvas.clientHeight)/Math.max(.01,state.zoom);return (p,side)=>{if(side==='left')p=v56Reflect(p);return [dot(p,x)*s,-dot(p,y)*s]}};return {v622Point,v622Project,projector};`);
const R={elev:[0,180],plane:[0,90],elbow:[0,150]},cv={clientWidth:390,clientHeight:844,getBoundingClientRect:()=>({left:0,right:390,top:0,bottom:844})};
const makeStroke=s=>new Function('canvas','innerWidth','innerHeight',s+';return v73ViewportStroke')(cv,390,844),v0=makeStroke(B.viewport),v1=makeStroke(C.viewport);
let cases=0,exactMid=0,returned=0,coalesced=0,pole=0,reach0=0,reach1=0,max0=0,max1=0;const failure=[];
for(const yaw of [0,Math.PI/2,Math.PI,5*Math.PI/4])for(const pitch of [-.7,.12,.7])for(const side of ['left','right'])for(const e of [0,5,10,30,90,170,175,180])for(const a of [0,45,90])for(const angle of [0,45,90,135,180,225,270,315])for(const dist of [40,80,160]){
 const r=angle*Math.PI/180,ux=Math.cos(r),uy=Math.sin(r);const origin=[ux>1e-6?390-dist*ux:ux<-1e-6?-dist*ux:195,uy>1e-6?844-dist*uy:uy<-1e-6?-dist*uy:422];
 const anchor={elev:e,plane:a,elbow:41,axial:12,pronation:27,sync:true,reverseElbow:false};
 const {v622Point,projector}=F({yaw,pitch,zoom:6},cv,()=>.1),opt={anchor,side,field:'elev',point:v622Point,project:projector(),ranges:R};
 const d={origin,anchorPose:anchor},s0=v0(d,ux*10,uy*10),s1=v1(d,ux*10,uy*10),m=(E,s)=>E.lockDirection({...opt,dx:ux*10,dy:uy*10,strokePixels:s.stroke,minStrokePixels:s.min});
 let l0=m(orig,s0),l1=m(P,s1),p0=anchor,p1=anchor;const nonpole=l1.mode==='ray';if(nonpole)exactMid++;else pole++;
 for(let t=1;t<=dist;t++){
  const q0=orig.solve({...opt,lock:l0,current:p0,dx:ux*t,dy:uy*t}),q1=P.solve({...opt,lock:l1,current:p1,dx:ux*t,dy:uy*t});
  if(nonpole&&JSON.stringify(q0)!==JSON.stringify(q1))throw Error('midrange delta');
  for(const k of ['elbow','axial','pronation'])if(q1[k]!==anchor[k])throw Error('joint drift');
  if(!nonpole){max0=Math.max(max0,Math.abs(q0.elev-p0.elev));max1=Math.max(max1,Math.abs(q1.elev-p1.elev));}p0=q0;p1=q1;
 }
 if(!nonpole&&(e===0||e===180)){const target=e===0?180:0;reach0+=Number(p0.elev===target);reach1+=Number(p1.elev===target);if(p1.elev!==target)failure.push({yaw,pitch,side,e,a,angle,dist,p:p1.elev})}
 const sparse=P.lockDirection({...opt,dx:ux*dist,dy:uy*dist,strokePixels:s1.stroke,minStrokePixels:s1.min}),q=P.solve({...opt,lock:sparse,current:anchor,dx:ux*dist,dy:uy*dist});
 if(JSON.stringify(q)!==JSON.stringify(p1))throw Error('coalesced mismatch');coalesced++;
 if(JSON.stringify(P.solve({...opt,lock:l1,current:p1,dx:0,dy:0}))!==JSON.stringify(anchor))throw Error('return');returned++;cases++;
}
const result={scope:'procedural fallback, eight directions; no device, UI timing or anatomical acceptance',cases,exactMid,returned,coalescedExact:coalesced,pole,oldPoleFull:reach0,newPoleFull:reach1,max0,max1,failures:failure};
if(JSON.stringify([cases,exactMid,returned,coalesced,pole,reach0,reach1,max0,max1,failure.length])!==JSON.stringify([13824,3456,13824,13824,10368,2304,3456,18,10,0]))throw Error('oblique replay mismatch');
mkdirSync('test-results/drag-pole-edge-20261226',{recursive:true});writeFileSync('test-results/drag-pole-edge-20261226/oblique.json',JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify(result));
