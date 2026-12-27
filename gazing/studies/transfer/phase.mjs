// Same statistic and holdout as the prior phase test. No new spacing search.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {methods,out,table} from "./common.mjs";
import {basis,project,tsv,rand} from "../conjectures/signal.mjs";
const dir="local-data/conjectures/stage01/P/",old=table(dir+"tests.tsv"),seq=readFileSync(dir+"bases.u8");
const avg=x=>x.reduce((s,v)=>s+v,0)/x.length,b=basis(256,1/21.95);
const blocks=[],results=[];
function masked(x){
  const mask=new Uint8Array(x.length);
  for(let d=1;d<=64;d++){
    const span=Math.max(3*d,24)-d;let count=0;
    for(let i=0;i<x.length-d;i++){
      count+=+(x[i]===x[i+d]);
      if(i>=span)count-=+(x[i-span]===x[i-span+d]);
      if(i>=span-1&&count>=.8*span)mask.fill(1,i+1-span,i+1+d);
    }
  }
  return mask;
}
let pos=0;
for(const {id,length} of table(dir+"records.tsv")){
  const x=seq.subarray(pos,pos+=+length),mask=masked(x),original={};
  for(const [m,render] of Object.entries(methods)){
    const t=render(x);
    for(const mode of ["all","masked"]){
      const values=[];let total=0;
      for(let j=0;(j+1)*32768<=x.length;j++){
        if(id==="NC_022111.1" && j%2===0)continue;
        let den=0,num=0,count=0;
        for(let a=j*32768+4096;a+1280<=(j+1)*32768-4096;a+=256){
          if(a%4096+1280>4096)continue;
          if(mode==="masked"&&(mask.subarray(a,a+256).includes(1)||mask.subarray(a+1024,a+1280).includes(1)))continue;
          const u=Float32Array.from(project(t,a,a,b)),v=Float32Array.from(project(t,a+1024,a+1024,b));
          let h=0,g=0,r=0;
          for(let k=0;k<8;k++){h+=u[k]*u[k];g+=v[k]*v[k];r+=u[k]*v[k];}
          num+=r;den+=Math.sqrt(h*g);count++;
        }
        assert(den>0);values.push(num/den);total+=count;blocks.push([id,m,mode,j,num/den,count]);
      }
      const phase=avg(values);
      if(m==="dna"||m==="a28"){
        const ref=old.find(r=>r.record===id&&r.mask===mode&&r.branch===(m==="dna"?"dna":"audio"));
        assert.equal(total,+ref.pairs);assert(Math.abs(phase-ref.phase)<1e-10);
      }
      if(m==="a28")original[mode]=values;
      const ci=["NA","NA","NA"];
      if(original[mode]){
        const diff=values.map((v,i)=>v-original[mode][i]);
        const rng=rand("paired-phase-"+id+"-"+mode);
        const draws=Array.from({length:10000},()=>avg(diff.map(()=>diff[Math.floor(rng()*diff.length)]))).sort((a,b)=>a-b);
        ci.splice(0,3,avg(diff),draws[249],draws[9749]);
      }
      results.push([id,m,mode,values.length,total,phase,...ci]);
    }
  }
}
assert.equal(pos,seq.length);
tsv(out+"blocks.tsv","record method mask block phase pairs".split(" "),blocks);
tsv(out+"phase.tsv","record method mask blocks pairs phase deltaVs28 lo hi".split(" "),results);
