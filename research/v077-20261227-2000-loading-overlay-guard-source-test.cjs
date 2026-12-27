/* Exact tracked-index startup guard regression. Run:
   node research/v077-20261227-2000-loading-overlay-guard-source-test.cjs index.html
   No browser or loading data required. Actual browser checks are separate. */
const fs=require('fs'),assert=require('assert'),crypto=require('crypto'),vm=require('vm');
const file=process.argv[2]||'index.html',buf=fs.readFileSync(file),code=buf.toString('utf8');
const begin=code.indexOf('let dirty=true,initialDrawDone=false;'),end=code.indexOf('// The front/back check',begin);
assert(begin>=0&&end>begin&&end-begin<2000,'tracked guard not found');
const guard=code.slice(begin,end);const tests=[];
function setup({software=false,missing=false,fail=false,redirty=false}={}){
 let overlay=missing?null:{hidden:false},count={draws:0,flush:0,scheduled:0};let api;
 const context={SOFTWARE:software,$:id=>{assert.equal(id,'v63Loading');return overlay},v572FlushPose:()=>count.flush++,requestAnimationFrame:()=>count.scheduled++,render:()=>{count.draws++;if(fail)throw Error('injected initial validation error');if(redirty&&count.draws===1)api.request()}};
 api=vm.runInNewContext(guard+';({request,frame,status:()=>({dirty,initialDrawDone})})',context);
 return{api,overlay,count};
}
function test(name,f){f();tests.push(name)}
test('initial hidden render stays synchronous',()=>{let x=setup();x.api.frame();assert.deepEqual(x.count,{draws:1,flush:1,scheduled:1});assert(x.api.status().initialDrawDone)});
test('covered GL work remains pending, first reveal draws without another request',()=>{let x=setup();x.api.frame();x.api.request();x.api.frame();x.api.request();x.api.frame();assert.equal(x.count.draws,1);assert.equal(x.count.flush,3);assert(x.api.status().dirty);x.overlay.hidden=true;x.api.frame();assert.equal(x.count.draws,2);assert(!x.api.status().dirty);x.api.frame();assert.equal(x.count.draws,2);x.api.request();x.api.frame();assert.equal(x.count.draws,3)});
test('software fallback draws despite overlay',()=>{let x=setup({software:true});x.api.frame();x.api.request();x.api.frame();assert.equal(x.count.draws,2)});
test('missing loading overlay keeps old draw behavior',()=>{let x=setup({missing:true});x.api.frame();x.api.request();x.api.frame();assert.equal(x.count.draws,2)});
test('first render failure not swallowed by frame guard',()=>{let x=setup({fail:true});assert.throws(()=>x.api.frame(),/injected initial validation error/);assert(!x.api.status().initialDrawDone);assert.equal(x.count.scheduled,0)});
test('render-scheduled work remains dirty',()=>{let x=setup({redirty:true});x.api.frame();assert(x.api.status().dirty);x.api.frame();assert.equal(x.count.draws,1);x.overlay.hidden=true;x.api.frame();assert.equal(x.count.draws,2);assert(!x.api.status().dirty)});
console.log(JSON.stringify({sourceGitSHA:crypto.createHash('sha1').update('blob '+buf.length+'\0').update(buf).digest('hex'),guardSHA:crypto.createHash('sha256').update(guard).digest('hex'),tests,allPassed:true},null,2));
