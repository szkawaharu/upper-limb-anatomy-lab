/* Exact source-derived generators: original calls/order, yields only. Research. */
function* qaFineArm(){let a=motion();gl.enable(gl.DEPTH_TEST);gl.disable(gl.CULL_FACE);gl.disable(gl.BLEND);gl.depthMask(true);
let bone=(name,g,q,p,color=cBone)=>{if(boneShown[name]&&(name!=='scapula'||settings.scapulaDisplay==='opaque'))drawPart(g,q,p,color,1,0)};
if(realReady){for(const id of ids){if(!boneShown[id])continue;
 if(id==='scapula'&&settings.scapulaDisplay!=='opaque')continue;
 const p=realPose[id];if(p){drawPart(realMesh[id],p[0],p[1],id==='clavicle'?[.91,.82,.68]:cBone,1,0);yield;}}}else{
bone('scapula',shape.scapula,a.qS,a.AC);bone('scapula',shape.scapSpine,a.qS,a.AC,cBone2);bone('scapula',shape.acromion,a.qS,a.AC);bone('scapula',shape.coracoid,a.qS,a.AC,cBone2);bone('clavicle',geomDynamic.clavicle,ID,OR,[.91,.77,.60]);
bone('humerus',shape.humerus,a.qHum,a.joint);bone('humerus',shape.neck,a.qHum,a.joint);bone('humerus',shape.head,a.qHum,a.joint,[.95,.83,.69]);bone('humerus',shape.gt,a.qHum,a.joint,cBone2);bone('humerus',shape.lt,a.qHum,a.joint,cBone2);bone('humerus',shape.deltoidBump,a.qHum,a.joint,cBone2);bone('humerus',shape.condyleL,a.qHum,a.joint);bone('humerus',shape.condyleR,a.qHum,a.joint);bone('humerus',shape.trochlea,a.qHum,a.joint,[.95,.82,.66]);
bone('ulna',shape.ulna,a.qFore,a.elbow,[.90,.75,.61]);bone('ulna',shape.olecranon,a.qFore,a.elbow);bone('ulna',shape.ulnaDistal,a.qFore,a.elbow);bone('radius',geomDynamic.radius,a.qFore,a.elbow,[.96,.83,.65]);bone('radius',shape.radialHead,a.qFore,a.elbow,[.91,.80,.69]);
if(boneShown.scapula&&settings.scapulaDisplay==='opaque')drawPart(shape.glenoid,a.qS,a.AC,cCart,1,3);
}
if(settings.hand){const hg=handMeshSet();for(const name of HAND_NAMES){const p=handPose[name];if(p&&hg[name]){drawPart(hg[name],p[0],p[1],name.startsWith('mc')?cBone2:cBone,1,0);yield;}}}
if(settings.scapularMuscles||settings.muscles||settings.deltoid||settings.brachioradialis||settings.pronatorTeres||settings.supinator||settings.flexorCarpiRadialis||settings.flexorCarpiUlnaris||settings.palmarisLongus||settings.flexorDigitorumSuperficialis||settings.flexorDigitorumProfundus||V43_CONFIG.some(c=>settings[c.id])){
 // v0.29: Muscles and tendons are opaque. Proximal purple supinator
 // fibers are slightly narrower to reduce approximate overlap with red
 // pronator fibers while preserving the bone-linked anchor paths. They WRITE depth so their actual
 // per-pixel distance from the camera decides front/back, not loop order.
 // The transparent draw with depthMask(false) in v0.29 caused angle-dependent
 // purple/red overlap artifacts as muscles were drawn over one another.
 gl.disable(gl.BLEND);gl.enable(gl.DEPTH_TEST);gl.depthMask(true);
 for(const name of MUSCLE_PARTS){
  if(!muscleVisible(name)||!geomDynamic[name]||!highlightAllows(name))continue;
  drawPart(geomDynamic[name],ID,OR,highlightColor(name,V43_LOOKUP[name]?(V43_LOOKUP[name].layer==='deep'?[.53,.24,.35]:[.80,.33,.34]):SCAPULAR_MUSCLES.includes(name)?[.73,.29,.34]:name==='brachialis'?cMuscleDeep:name==='brachioradialis'?[.81,.36,.32]:name.startsWith('pronatorTeres')?[.86,.32,.40]:name.startsWith('supinator')?[.55,.40,.76]:name==='flexorCarpiRadialis'?[.76,.27,.45]:name.startsWith('flexorCarpiUlnaris')?[.77,.37,.29]:name==='palmarisLongus'?[.82,.43,.33]:name==='flexorDigitorumSuperficialis'?[.68,.28,.34]:name==='flexorDigitorumProfundus'?[.51,.21,.33]:cMuscle),1,1);yield;
 }
 for(const name of TENDON_PARTS)if(muscleVisible(name)&&geomDynamic[name]&&highlightAllows(name)){drawPart(geomDynamic[name],ID,OR,highlightColor(name,['tendonFCR','tendonFCU','pisohamateBand','pisometacarpalBand','tendonPL','palmarAponeurosisPL2','palmarAponeurosisPL3','palmarAponeurosisPL4'].includes(name)||name.startsWith('fds')?cTendonFCR:name.startsWith('fdp')?[.79,.90,.94]:cTendon),1,2);yield;}
}
yield* qaFineBack();yield* qaFineDeep();v571DrawJointCenters();yield;
// Translucent scapula is drawn AFTER opaque muscles without writing depth,
 // to reveal their posterior surface and the rim of the bone.
 if(boneShown.scapula&&settings.scapulaDisplay==='translucent'){
  gl.enable(gl.BLEND);gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);gl.depthMask(false);
  if(realReady){
   const p=realPose.scapula;if(p)drawPart(realMesh.scapula,p[0],p[1],cBone,.22,0);
  }else{
   for(const g of [shape.scapula,shape.scapSpine,shape.acromion,shape.coracoid])drawPart(g,a.qS,a.AC,cBone,.22,0);
  }
  gl.depthMask(true);gl.disable(gl.BLEND);
 }
 
}
function* qaFineBack(){
 if(!v56BackVisible())return;v56BuildBack();
 for(const id of v56BackIds)if(geomDynamic[id]&&highlightAllows(id)){drawPart(geomDynamic[id],ID,OR,highlightColor(id,id.includes('Trap')?[.70,.28,.32]:[.65,.27,.30]),1,1);yield;}
}
function* qaFineDeep(){
 if(SOFTWARE)return;
 // Cache the at-most-four rigid transforms per side, per draw.
 const anchors=new Map(),anchor=name=>{if(!anchors.has(name)){const a=v58Anchor(name);anchors.set(name,{a,m:v58AnchorMatrix(a),dq:v62DQ(a)})}return anchors.get(name)};
 let chest=null;
 for(const spec of V60_ALL){
  const m=v58Meshes.get(spec.id);
  if(!m||!v58Visible(spec)||!highlightAllows(spec.id))continue;
  if(v73Enabled()){if(!v73DrawMuscle(spec,m)){v73System.fallback(spec.id,'missing-binding');drawPart(m.g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1,[v58AnchorMatrix(v58Anchor(spec.a)),v58AnchorMatrix(v58Anchor(spec.b))])}yield;continue}
  const a=anchor(spec.a),b=anchor(spec.b),mode=v62Mode(spec,m),route=v62RouteFor(spec,b.a,mode.route,false,mode.guided);
  const wrap=spec.id==='v58Serratus'&&$('v59Guard').checked?(chest??=v59ChestCenter()):null,z=v65SerratusField(spec,m,a.a,b.a,mode,route,wrap),f=z&&z.alpha>0?null:v64Field(spec,m,a.a,b.a,mode,route,wrap);
  drawPart(m.g,ID,OR,highlightColor(spec.id,spec.id==='v58Subscap'?[.73,.30,.32]:[.62,.23,.28]),1,1,[a.m,b.m,wrap,mode.dual?[a.dq,b.dq]:null,route,f,z,v69PectoralUniform(spec)]);yield;
 }
}
function* qaFineHead(){
 if(!v73NeckPose)return;
 if(!$('v73HeadVisible').checked)return;
 for(const {g} of v73HeadParts.values()){const a=v73NeckPose.transforms.C0;drawPart(g,a.q,sub(a.p,qr(a.q,a.rest)),cBone,1,0);yield;}
 if(!$('v73NeckMusclesVisible').checked)return;
 for(const m of v73NeckMuscles.values()){
  if(!highlightAllows(m.spec.id,m.spec.side))continue;
  const f=v73NeckMuscleState(m),a=f.a,b=f.b,clav=f.originMix;
  if(!v73Renderer)v73Renderer=new MuscleRenderer(gl,shaderFS,(v,f)=>gpu(mesh(v,f)));
  const model=mat4(ID,OR),matrices={model:Float32Array.from(model),mvp:Float32Array.from(mm(pv,model)),anchorA:Float32Array.from(v58AnchorMatrix(a)),anchorB:Float32Array.from(v58AnchorMatrix(b)),originAnchor:Float32Array.from(v58AnchorMatrix(clav||a))};
  const color=highlightColor(m.spec.id,[.66,.27,.32],m.spec.side);
   if($('v73Backend').value!=='cpu'&&v73Renderer.draw(f,m.g,matrices,color))gl.useProgram(program);else {gl.useProgram(program);drawPart(v73Renderer.cpuGeometry(f,f.key),ID,OR,color,1,1)}yield;
 }
}
