// Conditioning on selected peaks, these are diagnostics, never discovery p values.
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {root,rand,analyzer,score,tsv,indicators,render} from './signal.mjs';
import {effects} from '../../renderer/score.mjs';
import {spectrogram as dry} from '../audio.mjs?dry';
// Initialize an independent impulse bank with identical dry voices and no feedback.
const old=effects.feedback;try{ effects.feedback=0;dry(new Uint8Array(1)); }finally{effects.feedback=old;}
const get=file=>readFileSync(file,'utf8').trim().split('\n').slice(1).map(s=>s.split('\t'));
const fft=analyzer(256),g=rand('robust'),out=[],nulls=[];
const peak=(t,o)=>score(fft(t,o),256).share;
function shuffle(a){
 for(let j=a.length-1;j>0;j--){const k=Math.floor(g()*(j+1));[a[k],a[j]]=[a[j],a[k]];}
 return a;
}
function scramble(b,what){
 if(what==='di'){
  const arcs=[[],[],[],[]],stack=[b[0]],out=[];
  for(let i=1;i<b.length;i++)arcs[b[i-1]].push(b[i]);
  arcs.forEach(shuffle);
  while(stack.length){const a=arcs[stack.at(-1)];if(a.length)stack.push(a.pop());else out.push(stack.pop());}
  return Uint8Array.from(out.reverse());
 }
 const a=[[],[],[]];b.forEach((x,i)=>a[i%3].push(x));a.forEach(shuffle);
 return b.map((_,i)=>a[i%3].pop());
}
for(const tag of 'PSE'){
 const dir=root+'/'+tag+'/',buf=readFileSync(dir+'bases.u8'),seq=new Map();let p=0;
 for(const [i,k,n] of get(dir+'records.tsv')){seq.set(k,buf.subarray(p,p+Number(n)));p+=Number(n);}
 assert.equal(p,buf.length);
 const list=get(dir+'rank.tsv').filter(r=>r[0]==='dna_peak');
 const gc=(s,j)=>s.subarray(j,j+256).reduce((a,b)=>a+(b&1),0);
 for(const [m,rank,B,k,x,y,c] of list.slice(0,20)){
   const s=seq.get(k),a=+c-128,goal=gc(s,a),options=[];
   for(let i=0;i<300;i++){
    const j=32+32*Math.floor(g()*(s.length-320)/32);
    if(Math.abs(a-j)>500)options.push([Math.abs(gc(s,j)-goal),j]);
   }
   if(!options.length)continue;
   for(const [kind,j] of [['peak',a],['control',options.sort((a,b)=>a[0]-b[0])[0][1]]]){
    const off=Math.min(j,32),u=j-off,b=Uint8Array.from(s.subarray(u,j+288)),orig=b.slice(off,off+256);
    const rc=b.slice().reverse().map(x=>x^2),idx=b.length-256-off;
    const step=j+272<=s.length?16:-16;
    assert(step>=0||off>=16);
    const d=peak(indicators(b),off),audio=peak(render(b,u),off);
    assert(Math.abs(peak(indicators(rc),idx)-d)<1e-10);
    out.push([tag,rank,kind,k,j,goal,gc(s,j),d,audio,...[1,2,3].map(v=>peak(render(b,u+v),off)),
     peak(render(b.map(v=>(v+1)%4),u),off),peak(render(rc,s.length-(u+b.length)),idx),
     peak(render(b,u),off+step),peak(render(b,u,dry),off),peak(indicators(b),off+step)]);
    for(const what of ['di','mod3']){
     let x=0,y=0;
     for(let j=0;j<199;j++){
       b.set(scramble(orig,what),off);
       x+=+(peak(indicators(b),off)>=d);y+=+(peak(render(b,u),off)>=audio);
     }
     nulls.push([tag,rank,kind,what,(x+1)/200,(y+1)/200]);
    }
   }
 }
}
tsv(root+'/stability.tsv','ref rank kind id start gc_target gc dna audio beat1 beat2 beat3 map reverse shifted dry dna_shift'.split(' '),out);
tsv(root+'/local_nulls.tsv','ref rank kind shuffle dna audio'.split(' '),nulls);
