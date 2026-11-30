import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const base='_site/',root=base+'research-assets/levator-reference/';
const mode=process.env.QA_REFERENCE_MODE;
assert.ok(['extended','full'].includes(mode));
const full=mode==='full',m=JSON.parse(readFileSync(root+'manifest.json','utf8'));
const [start,end,count]=full?[0,60,161]:[33,57,65];
assert.equal(m.frameIndices.length,count);assert.equal(m.frameIndices[0]*.375,start);assert.equal(m.frameIndices.at(-1)*.375,end);
assert.equal(m.productAccepted,false);assert.equal(m.experimental,true);
if(full)assert.ok(m.segmentProvenance?.some(x=>x.reversedForPlayback));
const path=base+'levator-reference.html';let html=readFileSync(path,'utf8');
if(full){
 html=html.replace('data-reference="extended"','data-reference="full"').replace('33〜57°参照経路（研究版）','0〜60°参照経路（研究版）').replace('33.000°','0.000°').replace('min="33" max="57" step="0.375" value="33"','min="0" max="60" step="0.375" value="0"').replace('65姿勢・15,613筋表面頂点・31,230筋三角形。33〜57°の検証済み順方向参照です。全域と任意操作は未検証です。','161姿勢・15,613筋表面頂点・31,230筋三角形。0〜33°は検証済み復路の逆順、33〜60°は延長計算の順方向です。独立した往復の物理検証ではありません。');
 assert.ok(html.includes('data-reference="full"')&&html.includes('min="0" max="60"')&&html.includes('161姿勢')&&html.includes('復路の逆順'));
}
writeFileSync(path,html);
const info=JSON.parse(readFileSync(base+'build-info.json','utf8'));
assert.equal(info.version,'0.76.0');
const status={kind:'research-reference-only',mode,rangeDegrees:[start,end],frames:count,sourceRunId:m.sourceRunId,sourceValidationRuns:full?[46285819372,46286183439,46286274487,46286541876]:[46283710995,46283734074,46286183439],pointDepthIncreaseGuardMm:.1,fullTriangleDepthIncreaseGuardMm:full?.1:null,localJGuard:[.95,1.05],absolutePenetrationFree:false,arbitraryPoseValidated:false,allMusclesValidated:false,clinicalValidation:false,realMobileDeviceValidated:false,productAccepted:false};
writeFileSync(root+'validation-status.json',JSON.stringify(status,null,2)+'\n');
writeFileSync(base+'build-info.json',JSON.stringify({...info,validationStatus:'research-release-with-known-issues',levatorReference:status},null,2)+'\n');
console.log('V076_STAGED_REFERENCE '+JSON.stringify(status));
