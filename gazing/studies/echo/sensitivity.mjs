/** Follow-up after development and evaluation. Check truncation and high feedback. */
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {bank,profile,renderer} from './kernels.mjs';
import {N,power,fold} from './scores.mjs';

const [file,panel,dir]=process.argv.slice(2);
const ref=readFileSync(file);
assert.equal(createHash('sha256').update(ref).digest('hex'),'106826d0dbd410bf71564b68f7dc44ec4ff6697ac530fe93a690fa638b53518b');
const rows=readFileSync(panel,'utf8').trim().split('\n').slice(1).map(x=>x.split('\t'));
const keys=new Set(rows.map(r=>r[5])),refs=new Map();
for(const r of ref.toString('ascii').split('>').slice(1)){
  const i=r.indexOf('\n'),k=r.slice(0,i).trim();
  if(keys.has(k))refs.set(k,Uint8Array.from(r.slice(i).replace(/\s/g,''),x=>'TCAG'.indexOf(x)));
}
const results=[];
for(const fb of [.28,.55,.75,.85]){
  for(const maxEchoes of [10,24,48]){
    const b=bank({feedback:fb,maxEchoes}),p=profile(b),render=renderer(b);
    const panels=new Map();
    for(const [split,family,,,kind,k,a] of rows){
      const tracks=render(refs.get(k),+a,N);
      const centered=tracks.map(v=>{
        const mu=v.reduce((x,y)=>x+y,0)/N;
        return v.map(x=>x-mu);
      });
      const scores=[power(tracks),fold(centered,22)];
      if(!panels.has(family))panels.set(family,{split,intron:[],hard:[]});
      const data=panels.get(family);
      if(kind==='case')data.target=scores;
      else data[kind].push(scores);
    }
    for(const split of ['dev','test'])for(const kind of ['intron','hard'])for(const [j,method] of ['DFT','graph22'].entries()){
      const v=[];
      for(const group of panels.values()){
        if(group.split!==split||!group[kind].length)continue;
        const t=group.target[j];
        v.push(group[kind].reduce((s,u)=>s+(t>u[j]?1:t===u[j]?.5:0),0)/group[kind].length);
      }
      results.push([split,kind,method,fb,maxEchoes,p[1],p[4],p.length-1,v.length,v.reduce((s,x)=>s+x,0)/v.length,v.filter(t=>t===1).length]);
    }
  }
}
writeFileSync(dir+'/sensitivity.tsv',['split panel method feedback echoes lag1 lag4 depth n win first'.split(' '),...results].map(r=>r.join('\t')+'\n').join(''));
