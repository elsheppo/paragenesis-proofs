// Compare occupied cells in identical parent coordinates. The .u8 snapshots are
// rounded values of the engine's smoothed solid fraction, with x varying fastest.
import {readFileSync,writeFileSync} from 'node:fs'
import {join} from 'node:path'
import {fileURLToPath} from 'node:url'
import assert from 'node:assert/strict'
const root=process.env.PORE_INFLUENCE_DATA?process.env.PORE_INFLUENCE_DATA+'/time/':fileURLToPath(new URL('./data/time/',import.meta.url))
const seeds=[401,503,607,709,811,907,1009,1103]
export function snapshot(s,c,scale=2) {
  const data=readFileSync(join(root,s+'-'+c+'-x'+scale+'-c0.u8'))
  const n=60*72*24*scale**3
  assert.equal(data.length,n*5)
  return Array.from({length:5},(_,i)=>data.subarray(n*i,n*(i+1)))
}
export function arrival(x,i,threshold=128) {
    // -1 for a release after first occupation. 0 host, 1..4 pulses, 5 pore.
    let first=5
    for(let j=0;j<5;j++){
        if(x[j][i]>=threshold)first=Math.min(first,j)
        else if(first<5)return -1
    }
    return first
}
export function compare(s,scale,threshold,save=false){
  const a=snapshot(s,'1000',scale),b=snapshot(s,'0100',scale),q=seeds.indexOf(s)%4
  assert(a[0].equals(b[0]))
  const nx=60*scale,ny=72*scale,nz=24*scale
  const inc=0.30/scale,vol=inc**3
  const fresh=()=>({total:0,recross:0,common:0,shift:0,geometry:0,pooled:0,ageOnly:0})
  const all=fresh(), target=fresh(),ys=Array.from({length:ny},fresh)
  for(let i=0;i<a[0].length;i++){
    const x=i%nx,y=Math.floor(i/nx)%ny
    const hit=(2*x>=nx)===!(q&1) && (2*y>=ny)===!(q&2)
    const ta=arrival(a,i,threshold),tb=arrival(b,i,threshold)
    const finish=a[4][i]-b[4][i]
    let variation=0
    for(let p=1;p<=4;p++) variation+=Math.abs(a[p][i]-a[p-1][i]-b[p][i]+b[p-1][i])
    for(const rec of hit?[all,target,ys[y]]:[all]){
        rec.total++
        rec.pooled+=Math.abs(finish)/255
        rec.ageOnly+=(variation-Math.abs(finish))/(2*255)
        if(ta<0||tb<0) {rec.recross++;continue}
        if(ta===0||tb===0)continue
        if((ta===5)!==(tb===5))rec.geometry++
        if(ta<5 && tb<5){rec.common++;if(ta!==tb)rec.shift++}
    }
  }
  const peak=ys.reduce((best,v,i)=> v.shift>ys[best].shift?i:best,0)
  const out={s,scale,threshold,peak,inc,vol,all,target,ys}
  if(save)writeFileSync(join(root,s+'-ages-x'+scale+'.json'),JSON.stringify(out))
  return out
}
if(import.meta.url==='file://'+process.argv[1]){
 for(const s of seeds)for(const scale of (seeds.indexOf(s)<4?[1,2]:[2]))for(const threshold of scale===1?[128]:[96,128,160]){
   const {vol,all,target:r,peak}=compare(s,scale,threshold,threshold===128)
   console.log(s,scale,threshold,peak,'common/shift/geometry/reversal counts',r.common,r.shift,r.geometry,r.recross,'mm3 shift/geometry/offset/smoothL1',...[r.shift,r.geometry,r.ageOnly,r.pooled].map(v=>(vol*v).toFixed(4)),'all',all.shift,all.geometry)
 }
}
