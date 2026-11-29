/* Educational color coding only; never a muscle activation/force display. */
(function(root){
'use strict';
const gold=Object.freeze([1,.79,.20]),muted=Object.freeze([.34,.38,.42]);
function color(base,id,side,state){
 if(!state?.ids?.size)return base;
 const selected=state.ids.has(id)&&(state.side==='both'||state.side===side);
 return selected?gold:state.dim?muted:base;
}
function makeSelection(ids,side='both',dim=true){
 if(!['both','right','left'].includes(side))throw Error('Invalid highlight side');
 return {ids:new Set(ids),side,dim:Boolean(dim)};
}
root.MuscleHighlight=Object.freeze({color,makeSelection});
})(globalThis);
