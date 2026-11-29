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
 assert.deepEqual(errors,[]);
 console.log('HIGHLIGHT_BROWSER_REPORT '+JSON.stringify({options,selection:true,side:true,clear:true,deltoidMapping:true,errors,atlasLoaded:false,realDeviceTested:false}));
}finally{await browser?.close();await server.close();}
