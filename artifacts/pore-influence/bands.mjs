// A passive binary label on first occupation. Exclude a host, an open pore and
// a reversed crossing from the label comparison. No mineral simulation here.
import assert from 'node:assert/strict'
import {arrival,compare,snapshot} from './chronology.mjs'
import {pathToFileURL} from 'node:url'

export const stones=[401,503,607,709,811,907,1009,1103]
export function cutScore(edges,mask){
  return edges.reduce((n,{i,j,count})=>n+(((mask>>(i-1))^(mask>>(j-1)))&1)*count,0)
}
export function study(seed,threshold=128,scale=2){
  const q=stones.indexOf(seed)%4
  assert(q>=0)
  const a=snapshot(seed,'1000',scale),b=snapshot(seed,'0100',scale)
  const {target,ys,peak}=compare(seed,scale,threshold)
  const w=30*scale,d=36*scale,h=24*scale
  const x0=(q&1)?0:w,y0=(q&2)?0:d
  const edges=[]
  for(let i=1;i<=4;i++)for(let j=i+1;j<=4;j++)edges.push({i,j,count:0})
  const pairs=Buffer.alloc(w*d*h)
  let k=0
  for(let y=y0;y<y0+d;y++){
    let changed=0,geo=0
    for(let z=h-1;z>=0;z--)for(let x=x0;x<x0+w;x++){
      const idx=x+2*w*(y+2*d*z)
      const ta=arrival(a,idx,threshold),tb=arrival(b,idx,threshold)
      if(ta<0 || tb<0){pairs[k++]=63;continue}
      pairs[k++]=ta*8+tb
      if(ta===tb || ta===0 || tb===0)continue
      if(ta===5 || tb===5){geo++;continue}
      changed++
      edges.find(e=>e.i===Math.min(ta,tb) && e.j===Math.max(ta,tb)).count++
    }
    assert.equal(changed,ys[y].shift)
    assert.equal(geo,ys[y].geometry)
  }
  assert.equal(k,pairs.length)
  assert.equal(edges.reduce((s,e)=>s+e.count,0),target.shift)
  const scores=Array.from({length:16},(_,mask)=>cutScore(edges,mask))
  for(let i=0;i<8;i++)assert.equal(scores[i],scores[15-i])
  const best=Math.max(...scores)
  return {seed,q,y0,peak:peak-y0,pairs,edges,target,scores,best}
}

if(import.meta.url===pathToFileURL(process.argv[1]).href){
  console.log('threshold, scale, seed, pairs 12 13 14 23 24 34, pulse 1, alternating, best, shifts, final flips, common')
  for(const [threshold,scale] of [[128,2],[128,1],[96,2],[160,2]]){
    for(const cohort of [stones.slice(0,4),stones.slice(4)]){
      if(scale===1&&cohort[0]===811)continue
      const rows=cohort.map(s=>study(s,threshold,scale))
      const counts=rows.map(({edges,scores,best,target})=>
        [...edges.map(e=>e.count),scores[1],scores[5],best,target.shift,target.geometry,target.common])
      const totals=counts[0].map((_,j)=>counts.reduce((s,c)=>s+c[j],0))
      if(scale===2&&threshold===128)counts.forEach((c,j)=>console.log(threshold,scale,cohort[j],...c))
      console.log(threshold,scale,'all from',cohort[0],...totals)
    }
  }
}
