// Equal-footprint diagnostics, alternating length shuffle, matched 256 bp controls.
import {readFileSync} from 'node:fs';
import {root,input,tsv,rand,encode,indicators,render,score,analyzer} from './signal.mjs';
import assert from 'node:assert/strict';
const g=rand('contrast'),fft=analyzer(256);
const lines=f=>readFileSync(f,'utf8').trim().split('\n').slice(1).map(s=>s.split('\t'));
const rows=[],pairs=[],flanks=[];
for(const tag of ['S','E']){
 const d=root+'/'+tag+'/',b=readFileSync(d+'bases.u8'),t=readFileSync(d+'audio.f32');
 const audio=new Float32Array(t.buffer,t.byteOffset,t.length/4),seq=new Map(),label=lines(d+'labels.tsv');
 let at=0;
 for(const [i,k,len] of lines(d+'records.tsv')){
  seq.set(k,{start:at,n:+len,sites:[],introns:new Set()});at+=+len;
 }
 assert(at===b.length&&audio.length===4*at);
 for(const [k,a,e] of label)seq.get(k).sites.push([+a,+e]);
 function get(k,j){
   const {start,n}=seq.get(k);if(j<0||j+256>n)return;
   const a=start+j,u=b.subarray(a,a+256),x=indicators(u);
   const y=Array.from({length:4},(_,c)=>Float64Array.from({length:256},(_,i)=>audio[(a+i)*4+c]));
   const dna=score(fft(x),256),au=score(fft(y),256),key=tag==='E'?'wide':'short';
   return [dna[key],au[key],dna.pair,au.pair,dna.share,au.share];
 }
 for(const [method,rank,B,k,a,e,c] of lines(d+'rank.tsv')){
   if(+rank>B)continue;
   const j=c-128,v=get(k,j),l=get(k,j-256),r=get(k,j+256);
   flanks.push([tag,method,rank,k,j,...v,...[0,1].map(i=>l&&r?v[i]-(l[i]+r[i])/2:'NA')]);
 }
 if(tag==='S')continue;
 let prev;
 for(const line of readFileSync(input+'/Epistylis_hentschel_genome.gff3','utf8').split('\n')){
   const [k,,f,x,y,,,,info]=line.split('\t');if(f!=='exon')continue;
   const parent=info.split('Parent=')[1].split(';')[0];
   if(prev&&parent===prev.parent){
     const a=Math.min(prev.end,+y),len=Math.max(prev.start,x-1)-a;
     if(len>=18&&len<=28)seq.get(k).introns.add(Math.floor((a+len/2)/256)*256);
   }
   prev={parent,start:x-1,end:+y};
 }
 const pool=[[],[]],mx=JSON.parse(readFileSync(d+'layout.json')),idx=mx.head;
 const file=readFileSync(d+'windows.f32'),v=new Float32Array(file.buffer,file.byteOffset,file.length/4);
 const id=Array.from(seq.keys()),w=idx.indexOf('dna_wide'),ak=idx.indexOf('audio_wide');
 for(let r=0;r<v.length;r+=idx.length){
  if(v[r+2]!==256||v[r+1]%256)continue;
  const k=id[v[r]],j=v[r+1],s=seq.get(k);
  if(s.sites.some(([x,y])=>j<y+512&&j+768>x))continue;
  const val=[k,j,v[r+w],v[r+ak],v[r+w+1],v[r+ak+1],v[r+3],v[r+4],v[r+w-2]];
  if(s.introns.has(j))pool[0].push(val);
  if([11,12].includes(val[8]))pool[1].push(val);
 }
 const used=[new Set(),new Set()],families=new Set();
 for(const i of label.map((_,i)=>i).sort((a,b)=>label[b][4]-label[a][4])){
  const [k,x,y,strand,units,first,amb,gene,exons,introns,fam]=label[i];
  if(families.has(fam))continue;
  families.add(fam);
  const a=+x,e=+y,j=Math.round(((a+e)/2-128)/32)*32,s=seq.get(k),p=s.start+j;
  const vals=get(k,j);if(!vals)continue;
  const z=b.subarray(p,p+256);
  const gc=z.reduce((s,v)=>s+(v&1),0)/256,lag=z.slice(22).reduce((s,v,i)=>s+(v===z[i]),0)/234;
  const bin=score(fft(indicators(z)),256).bin;
  for(const [m,arr] of pool.entries()){
   let best=Infinity,opt;
   for(const q of arr){
    if(used[m].has(q)||Math.abs(q[6]-gc)>.05)continue;
    if(m===1&&(Math.abs(q[2]-vals[0])>.01||bin!==q[8]))continue;
    const cost=Math.abs(q[6]-gc)/.05+(m===1?Math.abs(q[2]-vals[0])/.01+Math.abs(q[7]-lag)/.1:0);
    if(cost<best){best=cost;opt=q;}
   }
   if(!opt)continue;
   used[m].add(opt);
   pairs.push([i,fam,m?'period':'intron',k,j,opt[0],opt[1],gc,opt[6],lag,opt[7],...vals.slice(0,4),...opt.slice(2,6)]);
  }
  const lengths=introns.split(',').map(Number),ex=exons.split(','),native=Uint8Array.from(b.subarray(s.start+a,s.start+e));
  if(strand==='-')native.reverse().forEach((x,i)=>native[i]=x^2);
  let pos=0;
  const pieces=lengths.map((n,h)=>{const v=native.slice(pos,pos+n);pos+=n;
   if(h<ex.length){assert.deepEqual(Array.from(native.slice(pos,pos+ex[h].length)),Array.from(encode(ex[h])));pos+=ex[h].length;}return v;});
  assert.equal(pos,native.length);
  if(native.length<256)continue;
  const mid=Math.floor((native.length-256)/2);
  const metrics=v=>[indicators(v),render(v)].flatMap(t=>{const x=score(fft(t,mid),256);return [x.wide,x.pair];});
  const base=metrics(native),sum=[0,0,0,0];
  for(let r=0;r<199;r++){
   const order=ex.slice(),z=new Uint8Array(native.length);
   for(let i=order.length-1;i>0;i--){let j=Math.floor(g()*(i+1));[order[j],order[i]]=[order[i],order[j]];}
   let off=0;
   for(const [j,w] of pieces.entries()){z.set(w,off);off+=w.length;if(j<ex.length){z.set(encode(order[j]),off);off+=order[j].length;}}
   metrics(z).forEach((x,i)=>sum[i]+=x/199);
  }
  rows.push([i,fam,...base,...sum]);
 }
}
tsv(root+'/flanks.tsv','ref method rank id start dna audio dna_pair audio_pair dna_peak audio_peak dna_contrast audio_contrast'.split(' '),flanks);
tsv(root+'/E/controls.tsv','label family control id start other pos gc gc0 lag lag0 dna audio dna_pair audio_pair dna0 audio0 dna_pair0 audio_pair0'.split(' '),pairs);
tsv(root+'/E/scramble.tsv','label family dna dna_pair audio audio_pair dna0 dna_pair0 audio0 audio_pair0'.split(' '),rows);
