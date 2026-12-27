// The packaged scorer includes graph.mjs and fitted models.json in this directory.
import {readFileSync} from 'node:fs';
import {graph} from './graph.mjs';
const {models, kernels}=JSON.parse(readFileSync(new URL('models.json',import.meta.url)));
if (process.argv.length!==3) throw Error('Usage: node scorer.mjs sequence.fa');
const fasta=readFileSync(process.argv[2]==='-' ? 0 : process.argv[2],'utf8').trim();
if(!fasta.startsWith('>')) throw Error('Expected plain FASTA');
const names=['echo28','DNA','dry','echo75'];
console.log(['contig','start','end',...names.flatMap(n=>[n,n+'_peak_lag'])].join('\t'));
function signals(x,key) {
  const data=Array.from({length:4},()=>new Float64Array(x.length));
  if(key==='DNA'){
    x.forEach((b,i)=>{ if(b>=0) data[b][i]=1; });
    return data;
  }
  const kernel=kernels[key];
  for (let i=0;i<x.length;i++) {
    const sum=new Float64Array(8);
    for(let k=0;k<=Math.min(i,11);k++) {
      const j=i-k, b=x[j];
      if(b<0) break;
      const tap=kernel[j%4][b][k];
      for(let a=0;a<8;a++) sum[a]+=tap[a];
    }
    for(let a=0;a<4;a++) data[a][i]=Math.sqrt(sum[2*a]**2+sum[2*a+1]**2);
  }
  return data;
}
for (const record of fasta.slice(1).split(/\r?\n>/)) {
  const [head,...lines]=record.split(/\r?\n/),id=head.split(/\s+/)[0];
  const x=Int8Array.from(lines.join('').replace(/\s/g,'').toUpperCase(),c=>'TCAG'.indexOf(c));
  const rows=[];
  for(let i=0;i+512<=x.length;i+=128) if(!x.subarray(i,i+512).includes(-1)) rows.push([id,i,i+512]);
  for(const key of names){
    const sig=signals(x,key), model=models[key];
    for(const row of rows){
      let score=model.intercept,peak=-Infinity,lag=0;
      for(let p=2;p<=128;p++){
        const g=Math.fround(graph(sig,row[1],512,p));
        const z=(g-(p-1)/511)*511/Math.sqrt(p-1);
        if(z>peak){peak=z;lag=p;}
        score+=model.weights[p-2]*(z-model.mean[p-2])/model.scale[p-2];
      }
      row.push(score.toFixed(8),lag);
    }
  }
  for (const row of rows) console.log(row.join('\t'));
}
