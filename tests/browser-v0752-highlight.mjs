import assert from 'node:assert/strict';
import {chromium} from 'playwright';
import {staticServer} from './helpers/static-server.mjs';
const server=await staticServer();
let browser;
try{
 browser=await chromium.launch({headless:true,args:['--enable-unsafe-swiftshader']});
 const page=await browser.newPage({viewport:{width:390,height:844}});
 const errors=[];page.on('pageerror',e=>errors.push(String(e)));
 // Deterministic fallback startup; the real-atlas mesh paths share the
 // independently unit-tested color function. No external download required.
 await page.route('**/*.stl',route=>route.abort());
 await page.goto(server.url,{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>typeof window.__labMuscleHighlight==='function',null,{timeout:60000});
 await page.waitForFunction(()=>typeof window.__labCamera==='function'&&window.__labCamera().canvas.every(n=>n>0));
 await page.waitForTimeout(250);
 const camera=()=>page.evaluate(()=>window.__labCamera());
 let initial=await camera();
 assert.equal(initial.cameraAuto,false);assert.equal(initial.protectOnJointEnd,false);
 // Change a joint without fitting even if the raised arm exits the viewport.
 await page.locator('#elev').evaluate(el=>{el.value='180';el.dispatchEvent(new Event('input',{bubbles:true}));el.dispatchEvent(new Event('change',{bubbles:true}));});
 await page.waitForTimeout(300);
 let raised=await camera();
 assert.equal(raised.cameraAuto,false);assert.equal(raised.protectOnJointEnd,false);
 assert.equal(raised.zoom,initial.zoom);assert.deepEqual(raised.target,initial.target);
 // Explicit reset still works but does not turn either auto mode back on.
 await page.locator('#resetCam').evaluate(el=>el.click());
 const reset=await camera();assert.equal(reset.cameraAuto,false);assert.equal(reset.protectOnJointEnd,false);
 const select=page.locator('#muscleHighlightSelect');
 const options=await select.locator('option').count();assert.ok(options>=30);
 async function set(id,value){await page.locator('#'+id).evaluate((el,v)=>{el.value=v;el.dispatchEvent(new Event('change',{bubbles:true}));},value);}
 await set('muscleHighlightSelect','atlas:v58Levator');await set('muscleHighlightSide','left');
 let a=await page.evaluate(()=>window.__labMuscleHighlight());
 assert.equal(a.side,'left');assert.deepEqual(a.parts,['v58Levator']);assert.equal(a.activation,false);
 await set('muscleHighlightSelect','medical:deltoid');
 a=await page.evaluate(()=>window.__labMuscleHighlight());assert.ok(a.parts.includes('v60DeltMid')&&a.parts.includes('deltoidMiddle'));
 await page.locator('#muscleHighlightClear').evaluate(el=>el.click());
 assert.equal((await page.evaluate(()=>window.__labMuscleHighlight())).parts.length,0);
 // Actual fallback biceps geometry must be submitted with the highlight color.
 await page.locator('#muscles').evaluate(el=>{el.checked=false;el.dispatchEvent(new Event('input',{bubbles:true}));});
 await set('muscleHighlightSelect','medical:bicepsLong');
 await page.waitForFunction(()=>window.__labMuscleHighlight().drawn>0,null,{timeout:15000});
 assert.equal(await page.locator('#muscles').evaluate(el=>el.checked),true);
 await page.locator('#muscleHighlightOnly').evaluate(el=>{el.checked=true;el.dispatchEvent(new Event('change',{bubbles:true}));});
 await page.waitForFunction(()=>window.__labMuscleHighlight().only&&window.__labMuscleHighlight().drawn>0);
 await page.locator('#muscleHighlightClear').evaluate(el=>el.click());
 await page.waitForFunction(()=>!window.__labMuscleHighlight().only&&!window.__labMuscleHighlight().parts.length);
 const first=await page.locator('#labTools > details').first().locator('summary').first().textContent();assert.equal(first,'筋肉ハイライト');
 const hidden=await page.locator('#labTools [data-dev]').evaluateAll(els=>els.every(el=>getComputedStyle(el).display==='none'));assert.ok(hidden);
 assert.deepEqual(errors,[]);
 console.log('HIGHLIGHT_BROWSER_REPORT '+JSON.stringify({options,selection:true,side:true,clear:true,deltoidMapping:true,actualFallbackDraw:true,autoEnable:true,isolated:true,developerHidden:true,autoFitDefaultOff:true,posePreservesCamera:true,manualResetKeepsAutoOff:true,errors,atlasLoaded:false,realDeviceTested:false}));
}finally{await browser?.close();await server.close();}
