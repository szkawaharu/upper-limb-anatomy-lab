'use strict';
const assert=require('node:assert/strict'),{test}=require('node:test'),{outside}=require('./rigid-frustum-cull.js');
const I=[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1],B=[[-.4,-.4,-.4],[.4,.4,.4]];
test('all six clip planes and retained partial intersections',()=>{assert.equal(outside(B,I),false);for(let k=0;k<3;k++)for(const s of [-1,1]){let M=I.slice();M[12+k]=s*2;assert.equal(outside(B,M),true);M[12+k]=s*.8;assert.equal(outside(B,M),false)}});
test('exact and numerical near boundary are retained',()=>{let M=I.slice();M[12]=1.4;assert.equal(outside(B,M),false);M[12]=1.40001;assert.equal(outside(B,M),false);M[12]=1.41;assert.equal(outside(B,M),true)});
test('mirrored and rotated local boxes retain correct placement',()=>{let M=[0,1,0,0,-1,0,0,0,0,0,-1,0,0,2,0,1];assert.equal(outside(B,M),true);M[13]=.3;assert.equal(outside(B,M),false)});
test('skinned/missing/nonfinite/invalid geometry fails open',()=>{let M=I.slice();M[12]=2;assert.equal(outside(B,M,{skinned:true}),false);assert.equal(outside(null,M),false);assert.equal(outside([[3,0,0],[2,1,1]],M),false);M[0]=NaN;assert.equal(outside(B,M),false)});
test('perspective clip inequalities use w not a projected AABB',()=>{let M=I.slice();M[15]=2;M[12]=1.5;assert.equal(outside(B,M),false);M[12]=3;assert.equal(outside(B,M),true)});
