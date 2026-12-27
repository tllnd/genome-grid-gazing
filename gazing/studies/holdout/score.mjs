/** New-assembly wrapper around the unchanged Genome Grid renderer, graph and FFT. */
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {bank,renderer} from '../echo/kernels.mjs';
import {graph} from '../echo/graph.mjs';
import {analyzer} from '../c169/spectrum.mjs';
const [tag,file,out]=process.argv.slice(2);
mkdirSync(out,{recursive:true});
const hash=x=>createHash('sha256').update(x).digest('hex');
const raw=readFileSync(file), digest=hash(raw);
const source=readFileSync(new URL('./sources.tsv',import.meta.url),'utf8').trim().split('\n').map(l=>l.split('\t')).find(r=>r[0]===tag);
assert.equal(source[2],digest);
const records=(file.endsWith('.gz')?gunzipSync(raw):raw).toString('ascii').split('>').slice(1)
 .filter(s=>tag!=='A'||/Arabidopsis thaliana chromosome [1-5]\b/.test(s.split('\n',1)[0]))
 .map(r=>[r.split(/\s/,1)[0],r.slice(r.indexOf('\n')).replace(/\s/g,'').toUpperCase()]);
if(tag==='A')assert.equal(records.length,5);
const fixedOnly=process.argv.includes("--fixed-only");
const methods=fixedOnly ? ["feedback75_graph22","dna_graph_22","identity_22"] : ['feedback75_graph22','feedback55_graph22','audio_graph_22','dry_graph22','dna_graph_22','identity_22','original','dnaFT'];
const render=(fixedOnly?[.75]:[.75,.55,.28,0]).map(feedback=>renderer(bank({feedback})));
const steps=[[256,32],[1024,256],[4096,1024]].map(([n,s])=>[n,s,analyzer(n)]);
const spans=records.map(([,s])=>Array.from(s.matchAll(/[TCAG]+/g),m=>[m.index,m.index+m[0].length]));
let N=0,good=0;
for(const lst of spans)for(const [a,b] of lst){
 good+=b-a;
 for(const [n,stride] of steps)N+=Math.max(0,Math.floor((b-n)/stride)-Math.ceil(a/stride)+1);
}
const note={tag,digest,records:records.length,bases:records.reduce((n,[,s])=>n+s.length,0),called:good,windows:N};
console.log(note);
writeFileSync(out+'/layout.json',JSON.stringify(note,null,2)+'\n');
const id=new Uint32Array(N),start=new Uint32Array(N),width=new Uint16Array(N),scores=methods.map(()=>new Float32Array(N));
function directed(fft,v,a,n) {
 const p=fft(v,a).power;let q=0;
 for(let k=Math.ceil(n/24);k<=Math.floor(n/21);k++)q=Math.max(q,p[k-1]+p[k]+p[k+1]);
 return q;
}
let row=0,tick=0;
const code=new Uint8Array(256).fill(4);
for(let c=0;c<4;c++)code['TCAG'.charCodeAt(c)]=c;
for(let sid=0;sid<records.length;sid++){
 const s=records[sid][1];
 for(const [u,v] of spans[sid])for(let lo=u;lo+256<=v;lo+=262144){
  const hi=Math.min(v,lo+262144),end=Math.min(hi+4095,v),from=Math.max(u,lo-11);
  const seq=new Uint8Array(end-from);
  for(let j=0;j<seq.length;j++)seq[j]=code[s.charCodeAt(j+from)];
  const w=render.map(r=>r(seq,0,seq.length,from));
  const dna=[0,1,2,3].map(c=>seq.map(x=>+(x===c)));
  const m=new Uint32Array(seq.length+1);
  for(let j=22;j<seq.length;j++)m[j+1]=m[j]+(seq[j]===seq[j-22]);
  for(const [n,stride,fft] of steps)for(let a=Math.ceil(lo/stride)*stride;a<hi&&a+n<=v;a+=stride){
    const b=a-from;
    id[row]=sid;start[row]=a;width[row]=n;
    if(fixedOnly){
      scores[0][row]=graph(w[0],b,n);
      scores[1][row]=graph(dna,b,n);
      scores[2][row]=(m[b+n]-m[b+22])/(n-22);
      row++;
      continue;
    }
    for(let k=0;k<4;k++)scores[k][row]=graph(w[k],b,n);
    scores[4][row]=graph(dna,b,n);
    scores[5][row]=(m[b+n]-m[b+22])/(n-22);
    scores[6][row]=directed(fft,w[2],b,n);
    scores[7][row]=directed(fft,dna,b,n);
    row++;
  }
  if(row>tick+300000){console.log(row,'windows');tick=row;}
 }
}
assert.equal(N,row);
const order=Uint32Array.from({length:N},(_,i)=>i);
const sets=steps.map(([n])=>order.filter(i=>width[i]===n));
const calls=['method\trank\tid\tstart\tend\trow\tscore\ttail'];
for(const [k,method] of methods.entries()){
 const s=scores[k],tail=new Float64Array(N);
 for(const set of sets){
  set.sort((i,j)=>s[j]-s[i]);
  for(let a=0,b;a<set.length;a=b){
    for(b=a+1;b<set.length&&s[set[a]]===s[set[b]];b++){}
    for(let i=a;i<b;i++)tail[set[i]]=b/set.length;
  }
 }
 // Increase the prefix as needed. Include all ties at the prefix boundary.
 let rank=0;
 for(let limit=4096;rank<100;limit*=2){
  const list=[];
  for(const set of sets)for(let j=0;j<set.length&&(j<limit||tail[set[j]]===tail[set[limit-1]]);j++)list.push(set[j]);
  list.sort((i,j)=>tail[i]-tail[j]||width[i]-width[j]||i-j);
  const seen=records.map(()=>[]),tmp=[];rank=0;let cutoff=1;
  for(const set of sets)if(set.length>limit)cutoff=Math.min(cutoff,tail[set[limit-1]]);
  for(const r of list){
   if(tail[r]>cutoff)break;
   const a=start[r],b=a+width[r],sid=id[r];
   if(seen[sid].some(([x,y])=>a<y+1000&&b+1000>x))continue;
   seen[sid].push([a,b]);
   tmp.push([method,++rank,records[sid][0],a,b,r,s[r],tail[r]].join('\t'));
   if(rank===100)break;
  }
  if(rank===100)calls.push(...tmp);
  else assert(limit<N);
 }
 console.log('ranked',method);
}
const text=calls.join('\n')+'\n';
writeFileSync(out+'/ranks.tsv',text);
writeFileSync(out+'/blind.sha256',hash(text)+'  ranks.tsv\n');
