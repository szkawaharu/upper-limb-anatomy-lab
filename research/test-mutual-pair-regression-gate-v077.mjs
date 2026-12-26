import assert from "node:assert/strict";
import { mutualPairRegressionGate as gate } from "./mutual-pair-regression-gate-v077.mjs";
const H = x => x.repeat(64);
const topo = Object.fromEntries([["ant","a"],["lev","b"],["trap","c"]].map(([name,c]) => [name,{sha:H(c),restSHA:H("d"),classesSHA:H("e"),faces:8}]));
const names = Object.keys(topo).sort(), signature = JSON.stringify(names.map(id => [id,topo[id].sha,topo[id].restSHA,topo[id].classesSHA,topo[id].faces]));
const pair = (a,b,hits,unresolved=0) => ({muscles:[a,b],hits,unresolved});
const key = JSON.stringify(["lev","trap"]);
const proof = {auditSHA:H("d"),poseSignature:"p90:e45:ax0",positionSHA:H("6"),rigSHA:H("9"),fixedPins:true,shape:true,globalVolume:true,self:true,bone:true};
const mk = () => ({topology:topo,changed:["lev"],targetedPairs:[key],
source:{topologySignature:signature,auditSHA:H("e"),pairs:[pair("ant","lev",[[0,0]]),pair("lev","trap",[[0,0],[4,4]])]},
prior:{topologySignature:signature,auditSHA:H("f"),sourceAuditSHA:H("e"),rigSHA:H("9"),positionSHA:{ant:H("2"),lev:H("3"),trap:H("4")},poseSignature:proof.poseSignature,pairs:[pair("ant","lev",[[0,0],[1,1]]),pair("lev","trap",[[0,0],[1,1],[2,2]])]},
candidate:{topologySignature:signature,auditSHA:H("1"),sourceAuditSHA:H("e"),rigSHA:H("9"),positionSHA:{ant:H("2"),lev:H("6"),trap:H("4")},poseSignature:proof.poseSignature,individualProof:{lev:{...proof}},pairs:[pair("ant","lev",[[0,0],[1,1]]),pair("lev","trap",[[0,0],[1,1]])]}});
const cases = [
["valid targeted strict reduction",true,x=>{}],
["pair count drops but another pair introduced",false,x=>x.candidate.pairs[1].hits=[[0,0],[3,3]]],
["neighbor contact introduced",false,x=>x.candidate.pairs[0].hits.push([2,2])],
["previously absent neutral pair reintroduced",false,x=>x.candidate.pairs[1].hits=[[0,0],[4,4]]],
["missing neighbor audit",false,x=>x.candidate.pairs.shift()],
["missing source pair audit",false,x=>x.source.pairs.shift()],
["unresolved candidate",false,x=>x.candidate.pairs[0].unresolved=1],
["unresolved previous",false,x=>x.prior.pairs[0].unresolved=1],
["mismatched pose",false,x=>x.candidate.poseSignature="p90:e46:ax0"],
["mismatched topology",false,x=>x.candidate.topologySignature="different"],
["bad proof",false,x=>x.candidate.individualProof.lev.bone=false],
["missing proof",false,x=>delete x.candidate.individualProof],
["duplicate intersection",false,x=>x.candidate.pairs[1].hits.push([1,1])],
["invalid index",false,x=>x.candidate.pairs[1].hits.push([99,1])],
["duplicate audit",false,x=>x.candidate.pairs=[x.candidate.pairs[1],x.candidate.pairs[1]]],
["noncanonical pair",false,x=>x.candidate.pairs[1].muscles=["trap","lev"]],
["unchanged target",false,x=>x.candidate.pairs[1].hits=x.prior.pairs[1].hits],
["unknown targeted pair",false,x=>x.targetedPairs=[JSON.stringify(["ant","trap"])]],
["only neighbor reduction",false,x=>{x.candidate.pairs[0].hits=[[0,0]];x.candidate.pairs[1].hits=x.prior.pairs[1].hits}],
["unrelated neutral audit",false,x=>x.candidate.sourceAuditSHA=H("7")],
["different rig",false,x=>x.candidate.rigSHA=H("8")],
["unchanged opponent drift",false,x=>x.candidate.positionSHA.trap=H("7")],
["individual proof belongs to different geometry",false,x=>x.candidate.individualProof.lev.positionSHA=H("7")],
["unchanged candidate geometry",false,x=>{x.candidate.positionSHA.lev=x.prior.positionSHA.lev;x.candidate.individualProof.lev.positionSHA=x.prior.positionSHA.lev}],
["metadata source rest changed",false,x=>x.topology={...x.topology,lev:{...x.topology.lev,restSHA:H("8")}}],
["metadata ownership changed",false,x=>x.topology={...x.topology,lev:{...x.topology.lev,classesSHA:H("8")}}]];
const rows=cases.map(([name,want,mutate])=>{const x=mk();mutate(x);const z=gate(x);assert.equal(z.accepted,want,name);return {name,expected:want,actual:z.accepted,reason:z.reason};});

// Seventeen muscles; three changed meshes imply 3*14 + 3 = 45 audits.
// Deterministic permutations and injected regressions exercise full coverage.
for(let caseId=0;caseId<96;caseId++){
 const ids=Array.from({length:17},(_,i)=>"m"+String(i).padStart(2,"0"));
 const changed=[ids[caseId%17],ids[(caseId+5)%17],ids[(caseId+11)%17]];
 const tp=Object.fromEntries(ids.map((id,i)=>[id,{sha:H("a"),restSHA:H("b"),classesSHA:H("c"),faces:10+i}]));
 const sig=JSON.stringify(ids.map(id=>[id,tp[id].sha,tp[id].restSHA,tp[id].classesSHA,tp[id].faces]));
 const audits=[];
 for(let a=0;a<ids.length;a++)for(let b=a+1;b<ids.length;b++)if(changed.includes(ids[a])||changed.includes(ids[b]))audits.push([ids[a],ids[b]]);
 assert.equal(audits.length,45);
 const target=caseId%45, priorPosition=Object.fromEntries(ids.map(id=>[id,H("4")])),candidatePosition={...priorPosition};
 for(const id of changed)candidatePosition[id]=H("5");
 const mkRow=(x,hits)=>({muscles:x,hits,unresolved:0});
 const records={topology:tp,changed,targetedPairs:[JSON.stringify(audits[target])],
  source:{topologySignature:sig,auditSHA:H("3"),pairs:audits.map(x=>mkRow(x,[[0,0]]))},
  prior:{topologySignature:sig,auditSHA:H("1"),sourceAuditSHA:H("3"),rigSHA:H("9"),poseSignature:"same",positionSHA:priorPosition,pairs:audits.map(x=>mkRow(x,[[0,0],[1,1],[2,2]]))},
  candidate:{topologySignature:sig,auditSHA:H("2"),sourceAuditSHA:H("3"),rigSHA:H("9"),poseSignature:"same",positionSHA:candidatePosition,individualProof:Object.fromEntries(changed.map(id=>[id,{auditSHA:H("6"),poseSignature:"same",positionSHA:H("5"),rigSHA:H("9"),fixedPins:true,shape:true,globalVolume:true,self:true,bone:true}])),pairs:audits.map((x,i)=>mkRow(x,i===target?[[0,0],[1,1]]:[[0,0],[1,1],[2,2]]))}};
 const mode=caseId%4;
 if(mode===1)records.candidate.pairs[(target+1)%45].hits.push([3,3]);
 if(mode===2)records.candidate.pairs.splice((target+1)%45,1);
 if(mode===3)records.candidate.pairs[target].hits.push([2,2]);
 // Input audit order is irrelevant.
 if(caseId%2)records.candidate.pairs.reverse();
 const z=gate(records),want=mode===0;
 assert.equal(z.accepted,want,"full-body synthetic case "+caseId);
 rows.push({name:"17-muscle case "+caseId,expected:want,actual:z.accepted,reason:z.reason});
}
console.log(JSON.stringify({scope:"Synthetic tests only; no actual model integration.",passed:rows.length,rows},null,2));