import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {root,rand,tsv,render,analyzer,indicators,score,encode,exact,phase,chunks,periods} from './signal.mjs';
import {impulse} from '../audio.mjs';
import {effects,beatSeconds} from '../../renderer/score.mjs';
mkdirSync(root,{recursive:true});
const cases=readFileSync(root+'/fixture.tsv','utf8').trim().split('\n').slice(1);
assert.equal(cases.length,100);
let err=0,drift=0,replay=0,bases=0;
for(const r of cases){
 const a=r.split('\t'),n=+a[2],b=encode(a.at(-1)),calc=analyzer(n);
 bases+=b.length;
 const t=render(b),s=score(calc(t,32),n),d=score(calc(indicators(b),32),n);
 const rep=score(calc(t.map(x=>Float32Array.from(x)),32),n);
 assert.equal(b.length,32+n);assert.equal(s.bin,+a[5]);assert.equal(d.bin,+a[7]);
 for(const [k,v] of [[4,s.share],[6,d.share],[8,s.cds],[9,d.dna],[10,d.composition],[11,s.triplet]])
   if(a[k]!=='NA')err=Math.max(err,Math.abs(v-Number(a[k])));
 replay=Math.max(replay,Math.abs(rep.share-s.share),n===256?Math.abs(rep.cds-s.cds):0);
}
assert(err<1e-6 && replay<1e-6);
const depth=Math.max(...Array.from('TCAG',x=>Math.max(...[0,1,2,3].map(p=>impulse(x,p).length/(effects.sampleRate*beatSeconds())))));
assert(depth<=32);
const rng=rand('stage0'), res=[];
for(const [name,ps,reset] of [['constant',[]],['random',[]],['triplet',[3]],['seven',[7]],['combined',[3,7]],['oneTurn',[10.75]],['twoTurn',[21.5,10.75]],['reset',[21.5,10.75],true]]){
 let offset=0;
 const s=Array.from({length:65536},(_,j)=>{
   if(reset&&j%256===0)offset=rng()*21.5;
   if(name==='constant')return 'A';
   let x=ps.reduce((z,p)=>z+Math.cos(2*Math.PI*(j+offset)/p),0)*(ps.length===2?.224:.435);
   // Equal expected GC content in all stochastic conditions.
   const r=rng();return (rng()<.5?'AT':'GC')[+(r<.5+x)];
 }).join('');
 bases+=s.length;
 const b=encode(s),audio=render(b);
 if(name==='combined'){
   const whole=analyzer(256);
   for(const c of chunks(s,8073)){
    for(let j=c.a;j<c.b;j++)for(let k=0;k<4;k++)drift=Math.max(drift,Math.abs(c.tracks[1][k][j-c.left]-audio[k][j]));
    if(c.a+256<=s.length){
     const p=whole(audio,c.a).power.slice(),q=whole(c.tracks[1],c.a-c.left).power;
     for(let i=0;i<q.length;i++)drift=Math.max(drift,Math.abs(q[i]-p[i]));
    }
   }
   assert(drift<1e-10);
   const parts=[...chunks(s.slice(0,501)+'NNA'+s.slice(501))];
   assert.equal(parts[0].end,501);assert.equal(parts[1].a,503);
   assert.equal(parts[1].tracks[1][0][0],render(encode('A'),503)[0][0]);
 }
 for(const [tag,t] of [['dna',indicators(b)],['audio',audio]]){
  const power=[3,7,10.75,21.5].map(p=>exact(t,1/p)),c=phase(t,1/21.5);
  res.push([name,tag,...power,c]);
  if(name==='constant'&&tag==='dna')assert(Number.isNaN(c));
  for(const p of ps)if(!reset)assert(power[[3,7,10.75,21.5].indexOf(p)]>.01);
  if(name==='twoTurn')assert(c>.55);
  if(['oneTurn','random','reset'].includes(name))assert(Math.abs(c)<.2);
  if(name==='twoTurn')assert.equal(periods.toSorted((a,b)=>exact(t,1/b)-exact(t,1/a))[0],21.5);
 }
}
assert(bases<=1e6);
tsv(root+'/synthetic.tsv',['case','method','p3','p7','p10.75','p21.5','phase21.5_lag1024'],res);
const result={fixtureRows:cases.length,bases,depth,err,drift,replay};
console.log(result);
writeFileSync(root+'/stage0.json',JSON.stringify(result,null,2)+'\n');
