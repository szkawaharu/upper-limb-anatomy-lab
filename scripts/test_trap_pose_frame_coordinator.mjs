import assert from 'node:assert/strict';
import {createVerifiedPoseFrameCoordinator} from './trap_pose_frame_coordinator.mjs';
const loaded=new Map(),pending=[],commits=[],busy=[],errors=[];let flights=0,maxFlights=0;
const provider={supportsPose:q=>q?.supported===true,peekPose:q=>loaded.get(q.elevation)??null,loadPose:q=>{flights++;maxFlights=Math.max(maxFlights,flights);return new Promise((resolve,reject)=>pending.push({q,resolve:g=>{flights--;if(g)loaded.set(q.elevation,g);resolve(g)},reject:e=>{flights--;reject(e)}}))}};
const c=createVerifiedPoseFrameCoordinator({provider,commit:f=>commits.push(f),onBusy:v=>busy.push(v),onError:e=>errors.push(e)});
const req=(e,supported=true)=>c.request({query:{elevation:e,supported},skeletonState:{elevation:e}});
const tick=()=>new Promise(r=>setTimeout(r,0));
loaded.set(58,{elevation:58});
assert.equal(req(58).status,'committed');assert.equal(commits.at(-1).geometry.elevation,58);
const a=req(58.1);assert.equal(a.status,'waiting-for-verified-geometry');assert.equal(commits.at(-1).skeletonState.elevation,58);
const query={elevation:58.2,supported:true},state={elevation:58.2};
const b=c.request({query,skeletonState:state});query.elevation=99;state.elevation=99;
assert.equal(pending.length,1);pending.shift().resolve({elevation:58.1});await tick();
assert.equal(commits.length,1);assert.equal(pending[0].q.elevation,58.2);
pending.shift().resolve({elevation:58.2});await tick();
assert.equal(commits.length,2);assert.equal(commits.at(-1).geometry.elevation,58.2);assert.equal(commits.at(-1).skeletonState.elevation,58.2);
req(58.3);req(61,false);assert.equal(commits.at(-1).mode,'ordinary-unsupported');assert.equal(commits.at(-1).geometry,null);
pending.shift().resolve({elevation:58.3});await tick();assert.equal(commits.at(-1).skeletonState.elevation,61);
req(58.4);pending.shift().reject(Error('hash mismatch'));await tick();assert.equal(errors.length,1);assert.equal(commits.at(-1).skeletonState.elevation,61);assert.equal(c.state().busy,false);
req(58.5);c.dispose();pending.shift().resolve({elevation:58.5});await tick();assert.equal(commits.at(-1).skeletonState.elevation,61);
assert.equal(maxFlights,1);assert.equal(c.state().disposed,true);
// A synchronous commit callback may request another pose; the older commit
// must not clear the newer busy state.
let reentrant,queued2,release2;
const p2={supportsPose:()=>true,peekPose:q=>q.elevation===1?{elevation:1}:null,loadPose:q=>new Promise(r=>{release2=()=>r({elevation:q.elevation})})};
reentrant=createVerifiedPoseFrameCoordinator({provider:p2,commit:f=>{if(f.query.elevation===1)queued2=reentrant.request({query:{elevation:2},skeletonState:{elevation:2}});}});
reentrant.request({query:{elevation:1},skeletonState:{elevation:1}});assert.equal(queued2.status,'waiting-for-verified-geometry');assert(reentrant.state().busy);
release2();await tick();assert.equal(reentrant.state().busy,false);reentrant.dispose();
console.log(JSON.stringify({mockCases:'cache-hit, hold-full-frame, coalesce, snapshot-mutation, outside-support, hash-error, dispose, reentrant commit',maxConcurrentProviderLoads:maxFlights,atomicCommits:commits.length,noStaleGeometry:true,releaseEligible:false}));
