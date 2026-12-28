/* Native research draw subdivision. Preserve triangle order, geometry,
   same exact scene and repeated original uniform/attribute setup. */
let qa0200ChunkOn=false;
window.__qaChunkMode=on=>{if(typeof qaFineLive!=='undefined'&&qaFineLive?.running)throw Error('cannot change live stage');qa0200ChunkOn=!!on};
function* qa0200Chunk(name,draw){
 if(!qa0200ChunkOn){draw();yield {name,heavy:false};return}
 let offset=0,expected=null,chunked=false;
 do{
  let calls=0,used=0,old=gl.drawElements,previousHighlight=highlightDrawn;
  gl.drawElements=function(mode,count,type,base){
   if(++calls!==1)throw Error('non-single draw '+name);
   const width=type===gl.UNSIGNED_INT?4:type===gl.UNSIGNED_SHORT?2:type===gl.UNSIGNED_BYTE?1:0;
   if(!width||mode!==gl.TRIANGLES||count%3){if(offset)throw Error('draw changed');expected={mode,count,type,base};used=count;return old.call(this,mode,count,type,base)}
   if(expected&&(expected.count!==count||expected.mode!==mode||expected.type!==type||expected.base!==base))throw Error('draw state changed '+name);
   expected={mode,count,type,base};used=Math.min(count-offset,48000);chunked=count>48000;
   return old.call(this,mode,used,type,base+offset*width);
  };
  try{draw()}finally{gl.drawElements=old;if(offset)highlightDrawn=previousHighlight}
  if(!calls){if(offset)throw Error('missing repeated draw '+name);yield {name,heavy:false};return}
  if(used<=0&&expected.count>0)throw Error('empty chunk '+name);offset+=used;
  yield {name,heavy:chunked,indices:used,total:expected.count};
 }while(offset<expected.count)
}
/* Exact source-derived generators: original calls/order, yields only. Research. */
function* qaFineArm(){let a=motion();gl.enable(gl.DEPTH_TEST);gl.disable(gl.CULL_FACE);gl.disable(gl.BLEND);gl.depthMask(true);
let bone=(name,g,q,p,color=cBone)=>{if(boneShown[name]&&(name!=='scapula'||settings.scapulaDisplay==='opaque'))drawPart(g,q,p,color,1,0)};
if(realReady){for(const id of ids){if(!boneShown[id])continue;
 if(id==='scapula'&&settings.scapulaDisplay!=='opaque')continue;
 const p=realPose[id];if(p){yield* qa0200Chunk('bone:'+id,()=>drawPart(realMesh[id],p[0],p[1],id==='clavicle'?[.91,.82,.68]:cBone,1,0));}}}else{
bone('scapula',shape.scapula,a.qS,a.AC);bone('scapula',shape.scapSpine,a.qS,a.AC,cBone2);bone('scapula',shape.acromion,a.qS,a.AC);bone('scapula',shape.coracoid,a.qS,a.AC,cBone2);bone('clavicle',geomDynamic.clavicle,ID,OR,[.91,.77,.60]);
bone('humerus',shape.humerus,a.qHum,a.joint);bone('humerus',shape.neck,a.qHum,a.joint);bone('humerus',shape.head,a.qHum,a.joint,[.95,.83,.69]);bone('humerus',shape.gt,a.qHum,a.joint,cBone2);bone('humerus',shape.lt,a.qHum,a.joint,cBone2);bone('humerus',shape.deltoidBump,a.qHum,a.joint,cBone2);bone('humerus',shape.condyleL,a.qHum,a.joint);bone('humerus',shape.condyleR,a.qHum,a.joint);bone('humerus',shape.trochlea,a.qHum,a.joint,[.95,.82,.66]);
bone('ulna',shape.ulna,a.qFore,a.elbow,[.90,.75,.61]);bone('ulna',shape.olecranon,a.qFore,a.elbow);bone('ulna',shape.ulnaDistal,a.qFore,a.elbow);bone('radius',geomDynamic.radius,a.qFore,a.elbow,[.96,.83,.65]);bone('radius',shape.radialHead,a.qFore,a.elbow,[.91,.80,.69]);
if(boneShown.scapula&&settings.scapulaDisplay==='opaque')drawPart(shape.glenoid,a.qS,a.AC,cCart,1,3);
}
if(settings.hand){const hg=handMeshSet();for(const name of HAND_NAMES){const p=handPose[name];if(p&&hg[name]){yield* qa0200Chunk('hand:'+name,()=>drawPart(hg[name],p[0],p[1],name.startsWith('mc')?cBone2:cBone,1,0));}}}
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
  if(v73Enabled()){yield* qa0200Chunk('deep:'+spec.id,()=>{if(!v73DrawMuscle(spec,m)){v73System.fallback(spec.id,'missing-binding');drawPart(m.g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1,[v58AnchorMatrix(v58Anchor(spec.a)),v58AnchorMatrix(v58Anchor(spec.b))])}});continue}
  const a=anchor(spec.a),b=anchor(spec.b),mode=v62Mode(spec,m),route=v62RouteFor(spec,b.a,mode.route,false,mode.guided);
  const wrap=spec.id==='v58Serratus'&&$('v59Guard').checked?(chest??=v59ChestCenter()):null,z=v65SerratusField(spec,m,a.a,b.a,mode,route,wrap),f=z&&z.alpha>0?null:v64Field(spec,m,a.a,b.a,mode,route,wrap);
  drawPart(m.g,ID,OR,highlightColor(spec.id,spec.id==='v58Subscap'?[.73,.30,.32]:[.62,.23,.28]),1,1,[a.m,b.m,wrap,mode.dual?[a.dq,b.dq]:null,route,f,z,v69PectoralUniform(spec)]);yield;
 }
}
function* qaFineHead(){
 if(!v73NeckPose)return;
 if(!$('v73HeadVisible').checked)return;
 for(const [id,{g}] of v73HeadParts){const a=v73NeckPose.transforms.C0;yield* qa0200Chunk('head:'+id,()=>drawPart(g,a.q,sub(a.p,qr(a.q,a.rest)),cBone,1,0));}
 if(!$('v73NeckMusclesVisible').checked)return;
 for(const m of v73NeckMuscles.values()){
  if(!highlightAllows(m.spec.id,m.spec.side))continue;
  const f=v73NeckMuscleState(m),a=f.a,b=f.b,clav=f.originMix;
  if(!v73Renderer)v73Renderer=new MuscleRenderer(gl,shaderFS,(v,f)=>gpu(mesh(v,f)));
  const model=mat4(ID,OR),matrices={model:Float32Array.from(model),mvp:Float32Array.from(mm(pv,model)),anchorA:Float32Array.from(v58AnchorMatrix(a)),anchorB:Float32Array.from(v58AnchorMatrix(b)),originAnchor:Float32Array.from(v58AnchorMatrix(clav||a))};
  const color=highlightColor(m.spec.id,[.66,.27,.32],m.spec.side);
   yield* qa0200Chunk('neck:'+m.spec.id,()=>{if($('v73Backend').value!=='cpu'&&v73Renderer.draw(f,m.g,matrices,color))gl.useProgram(program);else {gl.useProgram(program);drawPart(v73Renderer.cpuGeometry(f,f.key),ID,OR,color,1,1)}});
 }
}
