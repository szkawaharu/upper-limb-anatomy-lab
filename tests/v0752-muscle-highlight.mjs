import assert from 'node:assert/strict';
import '../engine/muscle-highlight.js';
const {color,makeSelection}=globalThis.MuscleHighlight,base=[.67,.26,.30];
const empty=makeSelection([]);assert.equal(color(base,'a','right',empty),base);
const right=makeSelection(['a','b'],'right',true);
assert.deepEqual(color(base,'a','right',right),[1,.79,.20]);
assert.deepEqual(color(base,'a','left',right),[.34,.38,.42]);
assert.deepEqual(color(base,'c','right',right),[.34,.38,.42]);
assert.equal(color(base,'c','left',makeSelection(['a'],'both',false)),base);
assert.deepEqual(color(base,'a','left',makeSelection(['a'],'both',false)),[1,.79,.20]);
assert.throws(()=>makeSelection(['a'],'unknown'));
const {readFileSync}=await import('node:fs');
const html=readFileSync('index.html','utf8');
// The loading overlay can intentionally defer a redundant full frame while
// preserving dirty state. Verify the actual frame scheduling behavior rather
// than rejecting harmless formatting/loading-guard changes in an old string.
const frameStart=html.indexOf('function frame(){');
assert.ok(frameStart>=0);
let frameEnd=html.indexOf('{',frameStart)+1,depth=1;
for(;depth&&frameEnd<html.length;frameEnd++){
 if(html[frameEnd]==='{')depth++;else if(html[frameEnd]==='}')depth--;
}
assert.equal(depth,0);
const frameSource=html.slice(frameStart,frameEnd);
const makeFrame=new Function('input',`
 let dirty=input.dirty,initialDrawDone=input.initialDrawDone,SOFTWARE=input.software,
 pending=input.pending,actual=input.actual,requested=input.requested,hidden=input.hidden;
 let trace=[],frames=[],scheduled=0;
 const $=id=>{if(id!=='v63Loading')throw Error(id);return {hidden}};
 function v572FlushPose(){trace.push('flush');if(pending){pending=false;actual=requested;dirty=true}}
 function render(){trace.push('render');frames.push(actual)}
 function requestAnimationFrame(cb){if(cb!==frame)throw Error('unexpected animation callback');trace.push('schedule');scheduled++}
 ${frameSource}
 return {step(){frame();return {dirty,initialDrawDone,pending,actual,frames:frames.slice(),scheduled,trace:trace.slice()}},uncover(){hidden=true},cover(){hidden=false},queue(v){requested=v;pending=true}}
`);
let frameCases=0;
for(const initialDrawDone of [false,true])for(const software of [false,true])
 for(const hidden of [false,true])for(const dirty of [false,true])for(const pending of [false,true]){
  const f=makeFrame({initialDrawDone,software,hidden,dirty,pending,actual:5,requested:19});
  const r=f.step(),draw=(dirty||pending)&&!(initialDrawDone&&!software&&!hidden);
  assert.deepEqual(r.trace,draw?['flush','render','schedule']:['flush','schedule']);
  assert.deepEqual(r.frames,draw?[pending?19:5]:[]);
  assert.equal(r.actual,pending?19:5);assert.equal(r.pending,false);
  assert.equal(r.dirty,(dirty||pending)&&!draw);assert.equal(r.initialDrawDone,initialDrawDone||draw);
  assert.equal(r.scheduled,1);frameCases++;
 }
const covered=makeFrame({initialDrawDone:true,software:false,hidden:false,dirty:false,pending:true,actual:5,requested:19});
let r=covered.step();assert.deepEqual(r.frames,[]);assert.equal(r.dirty,true);
covered.queue(27);covered.uncover();r=covered.step();assert.deepEqual(r.frames,[27]);
r=covered.step();assert.deepEqual(r.frames,[27]);assert.equal(r.scheduled,3);
assert.equal(frameCases,32);
assert.ok(!html.includes('requestAnimationFrame(()=>v572FlushPose())'));
assert.ok(html.includes('if(!v572Moving)fitPose();else v572NeedsFit=true'));
console.log('PASS highlight color and pose scheduling contract');
