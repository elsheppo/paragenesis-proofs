// Extract registered XZ sections for a binary pulse marker. In each target
// quarter traverse +y, then -z and +x. Each byte is 8*arrivalA + arrivalB.
import assert from 'node:assert/strict'
import {writeFileSync} from 'node:fs'
import {study,stones} from './bands.mjs'

function encode(data){
  const bytes=[]
  for(let i=0;i<data.length;){
    let n=1
    while(n<255&&data[i+n]===data[i])n++
    bytes.push(n,data[i])
    i+=n
  }
  const raw=Buffer.from(bytes).toString('base64')
  const test=Buffer.alloc(data.length)
  const buf=Buffer.from(raw,'base64')
  let p=0
  for(let i=0;i<buf.length;i+=2){
    test.fill(buf[i+1],p,p+buf[i])
    p+=buf[i]
  }
  assert.equal(p,test.length)
  assert(test.equals(data))
  return raw
}

const sections={}
for(const seed of stones){
  const {pairs,peak,y0,target,scores}=study(seed)
  assert.equal(target.recross,0)
  assert.equal(pairs.length,60*48*72)
  assert(peak>=0&&peak<72)
  sections[seed]={peak,y0,scores,shifts:target.shift,flips:target.geometry,data:encode(pairs)}
}
const path=process.env.PORE_INFLUENCE_DATA?new URL(`file://${process.env.PORE_INFLUENCE_DATA}/time/sections.json`):new URL('./data/time/sections.json',import.meta.url)
writeFileSync(path,JSON.stringify(sections))
console.log('Wrote all 576 matched sections at 0.15 mm in',JSON.stringify(sections).length,'bytes')
