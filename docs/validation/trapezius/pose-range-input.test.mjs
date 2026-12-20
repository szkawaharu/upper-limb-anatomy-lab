import {test} from 'node:test';
import assert from 'node:assert/strict';
import {bindPoseRange} from './pose-range-input.mjs';
const tick=()=>new Promise(r=>setImmediate(r));
function fixture(){
 const range={value:'37',min:'0',step:'1',listeners:{},addEventListener(k,h){this.listeners[k]=h},
   removeEventListener(k,h){assert.equal(this.listeners[k],h);delete this.listeners[k]}};
 let visible=37, scope=true;
 const work=[],stock=[],draw=[];
 function fire(type,{value,key,trusted=true}={}){
   if(value!==undefined)range.value=String(value);
   let prevented=false,stopped=false;
   range.listeners[type]?.({type,key,isTrusted:trusted,get defaultPrevented(){return prevented},
     preventDefault(){prevented=true},stopImmediatePropagation(){stopped=true}});
   if(!stopped && type!=='keydown'){visible=Number(range.value);stock.push(visible)}
   return {prevented,stopped};
 }
 const gate=bindPoseRange({range,readAngle:()=>visible,allowed:a=>scope&&Number.isInteger(a)&&a>=37&&a<=50,
   prepare:a=>new Promise((yes,no)=>work.push({a,yes,no})),apply:a=>{
    assert.equal(Number(range.value),a);fire('input',{trusted:false}); draw.push(a);return true;
   }});
 return {range,gate,fire,work,stock,draw,visible:()=>visible,scope(v){scope=v}};
}
test('drag and native change do not paint pending poses; only last exact pose is drawn',async()=>{
 const f=fixture();
 for(const a of [38,41,40])assert.equal(f.fire('input',{value:a}).stopped,true);
 assert.equal(f.fire('change').stopped,true);
 assert.equal(f.visible(),37);assert.equal(f.range.value,'37');assert.deepEqual(f.stock,[]);
 f.work[0].yes(true);await tick();assert.deepEqual(f.work.map(w=>w.a),[38,40]);
 f.work[1].yes(true);await tick();assert.deepEqual(f.stock,[40]);assert.deepEqual(f.draw,[40]);assert.equal(f.range.value,'40');
});
test('leaving the repair region returns to native operation and stale load cannot overwrite',async()=>{
 const f=fixture();
 f.fire('input',{value:38});f.fire('input',{value:36});
 assert.deepEqual(f.stock,[36]);f.work[0].yes(true);await tick();assert.deepEqual(f.draw,[]);assert.equal(f.range.value,'36');
});
test('network error keeps existing pose and returning input can recover',async()=>{
 const f=fixture();
 f.fire('input',{value:38});f.work[0].no(new Error('offline'));await tick();
 assert.equal(f.gate.read().error,'offline');assert.equal(f.visible(),37);
 f.fire('input',{value:39});f.work[1].yes(true);await tick();assert.deepEqual(f.draw,[39]);
});
test('native arrow repeats accumulate; reversal to current angle cancels pending pose',async()=>{
 const f=fixture();
 const key=k=>assert.equal(f.fire('keydown',{key:k}).prevented,true);
 key('ArrowRight');key('ArrowUp');key('ArrowLeft');key('ArrowDown');
 f.work[0].yes(true);await tick();assert.deepEqual(f.draw,[]);assert.deepEqual(f.work.map(w=>w.a),[38]);
 assert.equal(f.fire('keydown',{key:'Home'}).prevented,false);
 assert.equal(f.fire('keydown',{key:'ArrowLeft'}).prevented,false);
});
test('reset or teardown takes precedence over an outstanding verified result',async()=>{
 for(const how of ['reset','scope','dispose']){
  const f=fixture();f.fire('input',{value:38});
  if(how==='reset')f.fire('input',{value:39,trusted:false});
  if(how==='scope'){f.scope(false);f.gate.cancel()}
  if(how==='dispose')f.gate.dispose();
  f.work[0].yes(true);await tick();assert.deepEqual(f.draw,[]);
 }
});
