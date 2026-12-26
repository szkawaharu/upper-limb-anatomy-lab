import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {auditP90Extension} from './audit-p90-20261227-0300-checkpoint.mjs';
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),'utf8'));
const p=read('./v077-20261227-0200-cloud-result.json'),c=read('./v077-20261227-0300-cloud-result.json');
const baseline=auditP90Extension(p,c);
assert.equal(baseline.allPassed,true);
const mid=q=>q.coverage.find(x=>x.name.includes('mid-65')).result;
const post=q=>q.coverage.find(x=>x.name.includes('post-59')).result;
const ant=q=>q.coverage.find(x=>x.name.includes('ant-3.125')).result;
const cases=[
 ['wrong public baseline',q=>q.publicMain='x'],
 ['missing coverage',q=>q.coverage.pop()],
 ['duplicate coverage',q=>q.coverage[3]=q.coverage[2]],
 ['invalid interval',q=>mid(q).intervals--],
 ['failed coverage flag',q=>post(q).allPassed=false],
 ['short bone coverage',q=>mid(q).counts.bone--],
 ['valid-format wrong candidate hash',q=>mid(q).chartSHA='1'.repeat(64)],
 ['wrong trap hash',q=>q.pairProofs.find(x=>x.name.includes('mid-trap')).result.rows[0].otherSHA='a'.repeat(64)],
 ['pair unresolved',q=>q.pairProofs.find(x=>x.name.includes('mid-trap')).result.rows[0].unresolved=[1]],
 ['pair missing',q=>q.pairProofs=q.pairProofs.filter(x=>!x.name.includes('post-margin'))],
 ['prior prefix false',q=>post(q).priorPrefixExact=false],
 ['anterior parent hash mismatch',q=>ant(q).priorCoverageSHA='2'.repeat(64)],
 ['previous chart wrong range',(q,p)=>p.charts['0200-p90-mid-14290-margin.npz'].angles[1]=59],
 ['invalid proof SHA',q=>mid(q).proofs[0].proofSHA='invalid'],
 ['indexed receipt mismatch',q=>mid(q).proofs.find(x=>x.proofName.startsWith('0230')).proofSHA='3'.repeat(64)],
 ['insufficient referenced counts',q=>mid(q).proofs.filter(x=>x.kind==='shape').forEach(x=>x.covered=0)],
 ['accepted angle differs',q=>q.accepted.mid=66]
];
for(const [name,mutate] of cases){
 const q=JSON.parse(JSON.stringify(c)),r=JSON.parse(JSON.stringify(p));mutate(q,r);
 assert.throws(()=>auditP90Extension(r,q),undefined,name);
}
console.log(JSON.stringify({baseline:baseline.allPassed,negativeTests:cases.length,allRejected:true,scope:baseline.scope},null,2));
