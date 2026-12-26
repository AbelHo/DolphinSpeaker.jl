// Check the offline browser through DOM and audio state only. No panel images are read.
const { chromium } = require('playwright');
const { pathToFileURL } = require('node:url');
const path = require('node:path');
const fs = require('node:fs');
const assert = require('node:assert/strict');

(async () => {
 const browser = await chromium.launch({ executablePath:process.env.CHROMIUM_PATH || undefined });
 try {
   const page = await browser.newPage({viewport:{width:1250,height:900}});
   const errors=[],outside=[];
   page.on('pageerror',e=>errors.push(e.message));
   page.on('request',r=>{if(!r.url().startsWith('file:'))outside.push(r.url())});
   await page.goto(pathToFileURL(path.resolve(__dirname,'results/index.html')).href+'#ref=35');
   assert.equal(await page.locator('#ref').innerText(),'Chirp 35');
   assert.equal(await page.locator('#refs button').count(),28);
   for(const [pool,expected] of [['0',[15,5,6,14,10,3]],['1',[12,4,6,12,8,5]]]){
      await page.selectOption('#ear',pool);
      for(const [index,number] of expected.entries()){
         await page.selectOption('#queue',{index});
         assert.equal(await page.locator('#total').innerText(),number+' of 28 with compatible evidence');
      }
   }
   await page.selectOption('#queue','short__all');
   await page.locator('#box').uncheck();
   await page.click('#next');
   assert.equal(await page.locator('#ref').innerText(),'Chirp 36');
   assert.equal(await page.locator('#player').getAttribute('src'),null);
   if(fs.existsSync('artifacts/sound/36_target.wav')){
     await page.locator('h1').click();
     await page.keyboard.press('Space');
     await page.waitForFunction(()=>document.querySelector('audio').duration>0);
     const a=await page.locator('audio').evaluate(el=>[el.currentSrc,el.duration]);
     assert.match(a[0],/36_target.wav$/);
     await page.click('#context');
     await page.waitForFunction(()=>document.querySelector('audio').duration>2);
     const b=await page.locator('audio').evaluate(el=>[el.currentSrc,el.duration]);
     assert.match(b[0],/36_context.wav$/);
     assert.ok(Math.abs(b[1]-a[1]-2)<.0001);
     await page.click('#back');
     assert.equal(await page.locator('#player').getAttribute('src'),null);
   }
   for(const width of [375,768,1240]){
      await page.setViewportSize({width,height:820});
      assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
   }
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log('PASS · reference deep link, 12 availability counts, navigation, audio state, widths, no network');
 } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
