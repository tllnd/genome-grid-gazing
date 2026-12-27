// Phase test. Each lag chain is a tree, so independent uniform edge rotations
// have the same joint law as differencing independent uniform tile phases.
import {readFileSync,writeFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {rand,root,input,fasta,periods,tsv} from './signal.mjs';
import assert from 'node:assert/strict';
const dir=root+'/P/', data=readFileSync(dir+'phase.f32'),z=new Float32Array(data.buffer,data.byteOffset,data.length/4);
const l=JSON.parse(readFileSync(dir+'layout.json')),nf=l.freq.length,n=2+nf*16;
const names=Array.from(fasta(input+'/'+l.file)),genes=names.map(([k,v])=>new Uint8Array(v.length));
for(const row of gunzipSync(readFileSync(input+'/'+l.file.replace('fna','gff'))).toString().split('\n')){
 const [k,,type,a,b]=row.split('\t');if(type==='CDS')genes[names.findIndex(x=>x[0]===k)].fill(1,a-1,+b);
}
function tandem(seq){
 // At least 3 copies and 24 bp; >=80% self-identity at the tested offset.
 const mask=new Uint8Array(seq.length);
 for(let d=1;d<=64;d++){
   const span=Math.max(3*d,24)-d;let count=0;
   for(let i=0;i<seq.length-d;i++){
     count+=+(seq[i]===seq[i+d]);
     if(i>=span)count-=+(seq[i-span]===seq[i-span+d]);
     if(i>=span-1&&count>=.8*span)mask.fill(1,i+1-span,i+1+d);
   }
 }
 return mask;
}
const tracks=names.map(([k,s])=>tandem(s)), summary=[],curves=[],blockRows=[],nullrows=[];
const avg=a=>a.reduce((x,y)=>x+y,0)/a.length;
function replicate(id,method,fixed){
 const m=method==='dna'?0:1,group=new Map(),seq=names[id][0], length=names[id][1].length;
 for(let j=4*n;j<z.length;j+=n){
  if(z[j]!==id||z[j-4*n]!==id||z[j+1]-z[j-4*n+1]!==1024)continue;
  const a=z[j-4*n+1],b=a+1024,block=Math.floor(a/32768);
  if(a%4096+1024+256>4096||a%32768<4096||b+256>(block+1)*32768-4096||length<(block+1)*32768)continue;
  const c=new Float64Array(63*3);let p=j+2+m*nf*8+16;
  for(let f=0;f<63;f++,p+=8){
    let x=0,y=0,r=0,i=0;
    for(let k=p;k<p+8;k+=2){
     const u=z[k],v=z[k+1],w=z[k-4*n],t=z[k-4*n+1];
     r+=u*w+v*t;i+=v*w-u*t;x+=u*u+v*v;y+=w*w+t*t;
    }
    c[f]=r;c[f+63]=i;c[f+126]=Math.sqrt(x*y);
  }
  const clean=!tracks[id].subarray(a,a+256).includes(1)&&!tracks[id].subarray(b,b+256).includes(1);
  const coding=genes[id][a+128]+genes[id][b+128];
  if(!group.has(block))group.set(block,[]);
  group.get(block).push({c,clean,coding});
 }
 const blocks=[...group.keys()],cal=blocks.filter(i=>i%2===0),test=blocks.filter(i=>i%2);
 assert(cal.length&&test.length);
 function score(i,f,cond=()=>true){
   let v=0,w=0;
   for(const row of group.get(i))if(cond(row)){v+=row.c[f];w+=row.c[126+f];}
   return w?v/w:NaN;
 }
 const train=periods.map((_,f)=>avg(cal.map(i=>score(i,f))));
 const pick=fixed??train.indexOf(Math.max(...train));
 const evalSet=fixed===undefined?test:blocks;
 for(let j=0;j<63;j++){
  const hold=evalSet.map(i=>score(i,j));
  curves.push([seq,method,periods[j%21],1+Math.floor(j/21),avg(cal.map(i=>score(i,j))),avg(hold),+(pick===j%21)]);
 }
 for(const i of blocks)blockRows.push([seq,method,i,i%2?'odd':'even',periods[pick],score(i,pick),score(i,pick,r=>r.clean),score(i,pick+21),score(i,pick+42)]);
 const g=rand('phase-'+seq),boot=rand('phaseCI-'+seq);
 for(const [mask,keep] of [['all',()=>true],['masked',r=>r.clean],['bothCDS',r=>r.coding===2],['neitherCDS',r=>r.coding===0]]){
    const rows=evalSet.map(i=>score(i,pick,keep)).filter(Number.isFinite);
    const obs=avg(rows),sample=Array.from({length:2000},()=>avg(rows.map(()=>rows[Math.floor(boot()*rows.length)]))).sort((a,b)=>a-b);
    let high=0,tail='NA';
    if(mask==='all'||mask==='masked'){
     // Normalize per block once. Re-select the period on calibration blocks in every draw.
     const pairs=[];
     for(const i of blocks){
       const src=group.get(i),testBlock=fixed!==undefined||i%2===1;
       const sel=testBlock?src.filter(keep):src;
       const den=periods.map((_,j)=>sel.reduce((s,r)=>s+r.c[126+j],0));
       for(const {c} of sel){
        const rr=new Float64Array(42);
        for(let f=0;f<21;f++){rr[f]=c[f]/den[f];rr[f+21]=c[f+63]/den[f];}
        pairs.push([testBlock,rr]);
       }
     }
     const h=new Float64Array(21),t=h.slice();
     for(let rep=0;rep<2000;rep++){
       h.fill(0);t.fill(0);
       for(const [hold,c] of pairs){
         const angle=2*Math.PI*g(),u=Math.cos(angle),v=Math.sin(angle),x=hold?h:t;
         for(let j=0;j<21;j++)x[j]+=u*c[j]-v*c[j+21];
       }
       const f=fixed??t.indexOf(Math.max(...t)),result=h[f]/rows.length;
       high+=+(result>=obs);nullrows.push([seq,method,mask,rep,periods[f],result]);
     }
     tail=(high+1)/2001;
    }
    summary.push([seq,method,mask,periods[pick],rows.length,obs,sample[50],sample[1949],tail,evalSet.reduce((s,i)=>s+group.get(i).filter(keep).length,0)]);
 }
 return pick;
}
for(const method of ['dna','audio']){
 const primary=names.findIndex(([id])=>id==='NC_022111.1');
 assert(primary>=0);
 const f=replicate(primary,method);
 replicate(1-primary,method,f);
}
tsv(dir+'tests.tsv','record branch mask period blocks phase lo hi p pairs'.split(' '),summary);
tsv(dir+'curves.tsv','record branch period harmonic training evaluation selected'.split(' '),curves);
tsv(dir+'blocks.tsv','record branch block fold period phase masked second third'.split(' '),blockRows);
tsv(dir+'null.tsv','record branch mask draw period phase'.split(' '),nullrows);
