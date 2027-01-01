// Predict changes in the birth pulse and the terminal state of each voxel.
// Estimate files contain no responses from the combination being evaluated.
import {snapshot,arrival} from './chronology.mjs'
import {stones} from './bands.mjs'
import assert from 'node:assert/strict'
import {readFileSync,writeFileSync} from 'node:fs'
import {createHash} from 'node:crypto'

const dir=process.env.PORE_INFLUENCE_DATA?new URL(`file://${process.env.PORE_INFLUENCE_DATA}/time/`):new URL('./data/time/',import.meta.url)
const single=['1000','0100','0010','0001']
const multi=Array.from({length:16},(_,i)=>i.toString(2).padStart(4,'0'))
  .filter(c=>c!=='0000'&&!single.includes(c))
const estimators=['sum','first','last']
const sha=data=>createHash('sha256').update(data).digest('hex')
const predictions=seed=>new URL(seed+'-spatial.bin',dir)
const prospective=process.argv.includes('--fresh')
const cohort=prospective?[1229,1301,1409,1511]:stones.slice(0,4)
const manifest=new URL(prospective?'fresh-spatial.json':'spatial.json',dir)
function region(seed){
  const q=cohort.indexOf(seed)
  assert(q>=0&&q<4)
  const ids=[]
  for(let z=0;z<24;z++)for(let y=0;y<36;y++)for(let x=0;x<30;x++)
    ids.push(x+(q&1?0:30)+60*(y+(q&2?0:36)+72*z))
  return ids
}

function predict(seed){
  const base=snapshot(seed,'0000',1)
  const isolated=single.map(c=>snapshot(seed,c,1))
  for(const [i,g] of isolated.entries())for(let t=0;t<=i;t++)assert(g[t].equals(base[t]))
  const ids=region(seed)
  const n=ids.length
  const out=Buffer.alloc(multi.length*n*3)
  let recross=0
  for(const [m,c] of multi.entries()){
    const set=isolated.filter((_,i)=>c[i]==='1')
    for(const [k,id] of ids.entries()){
      let first=5,reversed=false
      for(let t=0;t<=4;t++){
        const b=base[t][id]
        let p=b
        for(const field of set)p+=field[t][id]-b
        // Clipping to [0,255] does not change a threshold test at 128.
        if(p>=128)first=Math.min(t,first)
        else if(first<5)reversed=true
      }
      if(reversed)recross++
      const offset=(m*n+k)*3
      out[offset]=first
      out[offset+1]=arrival(set[0],id)
      out[offset+2]=arrival(set.at(-1),id)
      assert(out[offset+1]<=5&&out[offset+2]<=5)
    }
  }
  writeFileSync(predictions(seed),out)
  return {digest:sha(out),recross,sites:n*multi.length}
}

function classify(original,current){
  assert(original>=0&&current>=0&&original<=5&&current<=5)
  if(original===current)return 0
  assert(original>0&&current>0)
  return original===5||current===5?2:1
}
const counters=()=>Array.from({length:3},()=>Array.from({length:2},()=>({hit:0,extra:0,miss:0})))
function record(owner,guess,truth){
  for(let cat=1;cat<=2;cat++){
    const r=owner[cat-1]
    if(guess===cat&&truth===cat)r.hit++
    else if(guess===cat)r.extra++
    else if(truth===cat)r.miss++
  }
}
function report(id,stats){
  for(let j=0;j<3;j++)for(let t=0;t<2;t++){
    const {hit,extra,miss}=stats[j][t]
    const metrics=[hit/(hit+extra),hit/(hit+miss),2*hit/(2*hit+extra+miss)]
    console.log(id,estimators[j],['timing','final'][t],hit,extra,miss,...metrics.map(x=>x.toFixed(4)))
  }
}
function evaluate(seed,meta,total){
  const data=readFileSync(predictions(seed))
  const ids=region(seed),base=snapshot(seed,'0000',1)
  assert.equal(sha(data),meta.digest)
  assert.equal(data.length,ids.length*multi.length*3)
  const local=counters()
  for(const [m,c] of multi.entries()){
    const real=snapshot(seed,c,1)
    assert(real[0].equals(base[0]))
    const actual=[0,0,0],predicted=[0,0,0]
    for(const [k,id] of ids.entries()){
      const start=arrival(base,id)
      const truth=classify(start,arrival(real,id))
      actual[truth]++
      for(let j=0;j<3;j++){
        const guess=classify(start,data[(m*ids.length+k)*3+j])
        if(j===0)predicted[guess]++
        record(local[j],guess,truth)
        record(total[j],guess,truth)
      }
    }
    if(process.argv.includes('--pairs')&&c.split('1').length===3)
      console.log(seed,c,'timing/occupancy predicted',...predicted.slice(1),'measured',...actual.slice(1))
  }
  report(seed,local)
}

if(process.argv[2]==='predict'){
  const archive=Object.fromEntries(cohort.map(s=>[s,predict(s)]))
  writeFileSync(manifest,JSON.stringify(archive))
  console.log(archive)
}else if(process.argv[2]==='check'){
  const archive=JSON.parse(readFileSync(manifest))
  console.log('seed rule class TP FP FN precision recall F1')
  const total=counters()
  for(const seed of cohort)evaluate(seed,archive[seed],total)
  report('pooled',total)
}else throw new Error('Use predict or check')
