import {root,tsv,periods} from './signal.mjs';
import {readFileSync} from 'node:fs';
const d=root+'/P/',a=readFileSync(d+'phase.f32'),v=new Float32Array(a.buffer,a.byteOffset,a.length/4);
const id=Number(readFileSync(d+'records.tsv','utf8').split('\n').find(r=>r.includes('NC_022111.1')).split('\t')[0]);
const nf=JSON.parse(readFileSync(d+'layout.json')).freq.length,n=2+16*nf,out=[];
for(const [m,branch] of ['dna','audio'].entries()){
 for(const [i,p] of periods.entries()){
  for(const lag of [256,512,768,1024,1280,1536,1792,2048]){
    const D=n*lag/256,blocks=new Map();
    for(let k=D;k<v.length;k+=n){
      if(v[k]!==id||v[k-D]!==id)continue;
      const x=v[k+1],y=v[k-D+1],block=Math.floor(y/32768);
      if(block%2===0||x-y!==lag||y%32768<4096||y%4096+lag+256>4096||x+256>(block+1)*32768-4096)continue;
      const j=k+2+(m*nf+i+2)*8;
      let r=0,t=0,b=0;
      for(let u=j;u<j+8;u++){r+=v[u]*v[u-D];t+=v[u]**2;b+=v[u-D]**2;}
      if(!blocks.has(block))blocks.set(block,[0,0]);
      const c=blocks.get(block);c[0]+=r;c[1]+=Math.sqrt(t*b);
    }
    const mean=Array.from(blocks.values(),c=>c[0]/c[1]).reduce((a,b)=>a+b,0)/blocks.size;
    out.push([branch,p,lag,blocks.size,mean]);
  }
 }
}
tsv(d+'lags.tsv',['branch','period','lag','blocks','phase'],out);
