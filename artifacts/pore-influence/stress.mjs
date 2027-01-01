// Check for aliasing over the complete measured four-pulse design.
import assert from 'node:assert/strict'
import {arrival,snapshot} from './chronology.mjs'
import {stones} from './bands.mjs'

const empty=()=>Array(6).fill(0)
const totals=empty(),controls=empty(),combos=empty()
const edges=[[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]]
let failures=0
for(const [q,s] of stones.slice(0,4).entries()){
  const schedules=Array.from({length:16},(_,i)=>i.toString(2).padStart(4,'0'))
  const groups=schedules.map(c=>snapshot(s,c,1))
  const basis=schedules.map(c=>c.split('1').length<=2)
  for(const g of groups)assert(g[0].equals(groups[0][0]))
  const shifts=[0,0,0,0]
  let excluded=0,open=0,pairCount=0
  const oddMiss=new Set()
  for(let z=0;z<24;z++)for(let y=0;y<36;y++)for(let x=0;x<30;x++){
    const i=x+(q&1?0:30)+60*(y+(q&2?0:36)+72*z)
    const ages=groups.map(g=>arrival(g,i))
    if(ages[0]===0)continue
    for(let a=0;a<15;a++)for(let b=a+1;b<16;b++){
      const p=ages[a],r=ages[b]
      pairCount++
      if(p<0||r<0){excluded++;continue}
      if(p===5||r===5){open++;continue}
      const lag=Math.abs(p-r)
      shifts[lag]++
      if(lag){
        const k=edges.findIndex(([l,h])=>Math.min(p,r)===l&&Math.max(p,r)===h)
        assert(k>=0)
        totals[k]++
        if(basis[a]&&basis[b])controls[k]++
        if(!basis[a]&&!basis[b])combos[k]++
      }
      if(lag===2)oddMiss.add(schedules[a]+'-'+schedules[b])
    }
  }
  assert.equal(shifts.reduce((a,b)=>a+b,0)+excluded+open,pairCount)
  failures+=oddMiss.size
  console.log(s,'lags 0 to 3',...shifts,'schedule pairs with at least one missed shift',oddMiss.size,'of 120','excluded',excluded)
}
const sum=a=>a.reduce((x,y)=>x+y,0)
const score=(code,hist)=>sum(edges.map(([l,h],i)=>code[l-1]===code[h-1]?0:hist[i]))
console.log('Pairs 12 13 14 23 24 34', {totals,controls,combos,failures})
for(let k=1;k<=4;k++){
  // Enumerate only distinct partitions, with labels first used in order.
  const codes=[]
  function generate(code,used){
    if(code.length===4){codes.push(code);return}
    for(let j=0;j<Math.min(k,used+1);j++)generate(code+'ABCD'[j],Math.max(used,j+1))
  }
  generate('A',1)
  const best=d=>Math.max(...codes.map(c=>score(c,d)))
  // Break ties with a periodic code. The controls alone contain no jumps
  // longer than one pulse, so they cannot resolve the three-color tie.
  const periodic=Array.from({length:4},(_,j)=>'ABCD'[j%k]).join('')
  const tied=codes.filter(c=>score(c,controls)===best(controls))
  const learned=tied.includes(periodic)?periodic:tied[0]
  console.log(k,learned,'tied',tied.length,...[controls,combos,totals].map(d=>[score(learned,d),sum(d),'best',best(d)]))
}
