// Optional offline integration test. Set PLAYWRIGHT_CORE to a local installation.
const {chromium}=require(process.env.PLAYWRIGHT_CORE||'playwright-core')
const {pathToFileURL}=require('node:url')
const {resolve}=require('node:path')
const assert=require('node:assert/strict')
async function run(){
  const browser=await chromium.launch({channel:'chrome',headless:true})
  try{
    const page=await browser.newPage({viewport:{width:1280,height:1000}})
    const errors=[]
    page.on('pageerror',e=>errors.push(e))
    await page.goto(pathToFileURL(resolve('out/index.html')).href)
    await page.waitForSelector('#choices button',{timeout:7000})
    const shot=async name=>page.screenshot({path:'out/'+name+'.png',fullPage:true})
    const metrics=async()=>page.evaluate(()=>[document.querySelector('#totals').textContent,document.querySelector('#mass').textContent,document.querySelector('#one').toDataURL(),document.querySelector('#two').toDataURL()])
    for(const [idx,seed] of [20,57,17].entries()){
      await page.locator('#choices button').nth(idx).click()
      await shot('seed-'+seed)
      const initial=await metrics()
      await page.click('#start')
      assert.equal((await metrics())[0],'16 of 16 lanes open')
      await page.click('#first')
      assert.equal((await metrics())[0],[12,10,14][idx]+' of 16 lanes open')
      await page.click('#last')
      assert.equal((await metrics())[0],'0 of 16 lanes open')
      assert.equal((await metrics())[1],['43.95','30.40','57.65'][idx]+' µm³')
      await page.evaluate(()=>jump(500))
      assert.deepEqual(await metrics(),initial)
    }
    await page.locator('#choices button').first().click()
    await page.setViewportSize({width:390,height:844})
    await shot('mobile')
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth))
    assert.deepEqual(errors,[])
    console.log('3 seed selections, 9 event jumps, rewind pixels, volume labels, mobile overflow and script errors passed')
  }finally{await browser.close()}
}
run().catch(e=>{console.error(e);process.exitCode=1})
