/* Research-only deterministic production-candidate extraction.
 * Never edits the ordinary repository index.html or ordinary engine.
 * The resulting HTML has only product logic, not QA hooks or debug globals.
 */
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),H=b=>crypto.createHash('sha256').update(b).digest('hex');
export function buildShoulderCandidate(){
 const b=fs.readFileSync('index.html'),oldEngine=fs.readFileSync('joint-drag-v077-edge.js'),engine=fs.readFileSync('research/joint-drag-gain-guard-0930-v077.js');
 assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');assert.equal(G(oldEngine),'44ab2e2bc2fe3647b300d36c547249f6393bb882');assert.equal(G(engine),'22346eca49f51865ec1340166dbd5f4a7378f7fc');
 let h=b.toString();const patch=(a,c)=>{assert.equal(h.split(a).length,2,a);h=h.replace(a,()=>c)};
 patch('const normal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),mag=Math.hypot(dx,dy);','const fullNormal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),normal=Math.min(160,fullNormal),mag=Math.hypot(dx,dy);');
 patch('return {stroke:normal,min:120};','return {stroke:normal,min:120,gainLimited:fullNormal>160};');
 patch('return {stroke,min:Math.min(120,stroke)};','return {stroke,min:Math.min(120,stroke),gainLimited:Math.min(fullNormal,Math.max(floor,available-12))>160+1e-9};');
 patch('strokePixels:g.stroke,minStrokePixels:g.min});','strokePixels:g.stroke,minStrokePixels:g.min,gainLimited:g.gainLimited});');
 patch(" disableCameraAuto();\n document.querySelector('.viewer-wrap').classList.add('joint-active');"," const keepExplicitProtect=field==='elev'&&!twistMode&&$('v572Fit').checked&&!v572ManualFraming;if(field!=='elev'||twistMode){v77ShoulderLastSide=null}disableCameraAuto();if(keepExplicitProtect){$('v572Fit').checked=true;v572ManualFraming=false;}\n document.querySelector('.viewer-wrap').classList.add('joint-active');");
 patch('function releasePointer(e){',"function releasePointer(e){const v77ShoulderRelease=directDrag?.pointerId===e.pointerId&&directDrag.field==='elev'&&!twistMode&&e.type==='pointerup'&&e.isTrusted&&pointers.size===1;");
 patch('if(!pointers.size)v572FinishInteraction();}',"if(!pointers.size){v572FinishInteraction();if(v77ShoulderRelease)v77ShoulderFinalFeedback()} }");
 patch('highlightStatus();labels();renderRadialAudit();','highlightStatus();labels();v77ShoulderPersistent();renderRadialAudit();');
 assert(h.includes('</style>'));h=h.replace('</style>',"body.edge-ui #edgeQuickFit[data-clip-status]{border-color:#ffcc76;background:#664918;color:#fff8df;position:relative}body.edge-ui #edgeQuickFit[data-clip-status]::after{content:attr(data-clip-status);position:absolute;right:calc(100% + 7px);top:50%;transform:translateY(-50%);font-size:12px;line-height:1.25;font-weight:650;white-space:nowrap;padding:6px 7px;border-radius:8px;border:1px solid #ffcc76;background:#302817;color:#fff2cb;pointer-events:none} </style>");
 const logic=`
function v77ShoulderTip(){
 const b=handReady&&settings.hand?boneCenter('iDist'):poseCheck?.radialWristNow||poseCheck?.EL;
 if(!b)return null;
 const point=v56Side==='left'?v56Reflect(b):b,z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)],x=norm(cross([0,1,0],z)),y=cross(z,x),d=sub(point,state.target),r=canvas.getBoundingClientRect(),s=Math.max(1,r.height)/Math.max(.01,state.zoom),px=r.left+r.width/2+dot(d,x)*s,py=r.top+r.height/2-dot(d,y)*s;
 return {px,py,outside:px<Math.max(0,r.left)||px>Math.min(innerWidth,r.right)||py<Math.max(0,r.top)||py>Math.min(innerHeight,r.bottom),hand:handReady&&settings.hand};
}
var v77ShoulderLastSide=null;
function v77ShoulderPersistent(){
 const btn=$('edgeQuickFit'),tip=v77ShoulderLastSide===v56Side?v77ShoulderTip():null;
 const status=tip?.outside?(v56Side==='right'?'右':'左')+'肩 '+settings.elev+'°・'+(tip.hand?'手先':'腕先')+'が画面外':'';
 // An absent data attribute and empty status both represent no notice.
 if((btn.dataset.clipStatus||'')!==status){if(status)btn.dataset.clipStatus=status;else delete btn.dataset.clipStatus;
 btn.setAttribute('aria-label',status?status+'。モデル全体を画面に収める':'モデル全体を画面に収める');
 btn.title=status?'全体を表示：'+status:'全体を表示';}
}
function v77ShoulderFinalFeedback(){
 v77ShoulderLastSide=v56Side;v77ShoulderPersistent();
 const tip=v77ShoulderTip(),label=tip?.hand?'手':'腕';
 feedbackJoint('肩：挙上 '+$('elev').value+'° ／前方 '+$('plane').value+'°'+(tip?.outside?'（'+label+'が画面外）':''),false)
}
`;
 const at=h.lastIndexOf('})();');assert(at>0);h=h.slice(0,at)+logic+h.slice(at);
 // The ordinary version label is not changed or represented as published.
 return {html:h,engine,manifest:{scope:'research-only candidate without test logic',originalIndex:G(b),originalEngine:G(oldEngine),candidateIndexSha256:H(h),candidateEngineSha256:H(engine),candidateEngineBlob:G(engine),releaseReady:false}}
}
export function materializeShoulderCandidate(out){
 const x=buildShoulderCandidate();fs.mkdirSync(out,{recursive:true});fs.writeFileSync(path.join(out,'index-candidate.html'),x.html);fs.writeFileSync(path.join(out,'joint-drag-v077-edge.js'),x.engine);fs.writeFileSync(path.join(out,'candidate-manifest.json'),JSON.stringify(x.manifest,null,2));return x
}
