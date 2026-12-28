
/* Same-body static visible attribution. Diagnostic colors only; no geometry or
   source rig changes. The two palettes avoid confusing neighboring muscles. */
let qa0200Palette='shoulder';
const qa0200Palettes={
 shoulder:{v60DeltAnt:[.04,.95,1],v60DeltMid:[.05,1,.05],v60DeltPost:[1,.04,1],v59TrapUpper:[1,.85,.06],v58Levator:[1,.34,.03],v59Lat:[.05,.24,1]},
 chest:{v60PecClav:[.04,.95,1],v60PecStern:[.05,1,.05],v60PecAbd:[1,.04,1],v60PecMinor:[1,.85,.06],v60Subclavius:[1,.34,.03],v58Serratus:[.05,.24,1]}
};
window.__qa2330.palette=function(n){if(!qa0200Palettes[n])throw Error('unknown palette');qa0200Palette=n};
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(!qa2330Tint||side!=='right')return qa2330Color0(id,base,side);
 if(qa0200Palettes[qa0200Palette][id])return qa0200Palettes[qa0200Palette][id];
 if(V60_ALL.some(x=>x.id===id))return [.50,.49,.48];
 return qa2330Color0(id,base,side)
};
const qa0200BaseSetup=__qa2330.setup;
__qa2330.setup=function(angle,view){
 const q=qa0200BaseSetup.call(this,angle,view);
 if(view==='front-close'){state.yaw=Math.PI;state.pitch=.075;state.target=[.78,1.79,.02];state.zoom=1.00}
 if(view==='posterior-neck'){state.yaw=0;state.pitch=.075;state.target=[.58,1.94,.12];state.zoom=1.12}
 if(view==='front-oblique'){state.yaw=225*Math.PI/180;state.pitch=.075;state.target=[.67,1.70,.10];state.zoom=1.25}
 return q
};
