/** One extra delayed attack per trial. No playback, training or retrieval. */
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {bank,renderer} from '../kernels.mjs';
import {N,indicators,power,identity} from '../scores.mjs';
import {graph} from '../graph.mjs';

const [file,out,parity]=process.argv.slice(2);
assert(file && out,'usage: scan.mjs FASTA OUTPUT [previous-echo-directory]');
mkdirSync(out,{recursive:true});
const hash=x=>createHash('sha256').update(x).digest('hex');
const fasta=readFileSync(file), plan=readFileSync(new URL('./plan.md',import.meta.url));
const data=readFileSync(new URL('../panel.tsv',import.meta.url));
assert.equal(hash(fasta),'106826d0dbd410bf71564b68f7dc44ec4ff6697ac530fe93a690fa638b53518b');
assert.equal(hash(data),'e9029c848cfc413fe3ce54ac2154a1180f1aa84f3e59d3930fe7f591c4c1a7b0');
writeFileSync(out+'/inputs.json', JSON.stringify({fasta:hash(fasta),panel:hash(data),plan:hash(plan),node:process.version},null,2)+'\n');

function table(data){
  const [head,...rows]=data.toString().trim().split('\n').map(line=>line.split('\t'));
  return rows.map(r=>Object.fromEntries(head.map((k,i)=>[k,r[i]])));
}
const panel=table(data), keys=new Set(panel.map(r=>r.id)), refs=new Map();
const previous=new Map();
const uid=r=>[r.id,r.start].join('@');
if(parity)for(const subset of ['dev','test']){
  for(const r of table(readFileSync(parity+'/'+subset+'.tsv'))) previous.set(uid(r),r);
}
for(const rec of fasta.toString('ascii').split('>').slice(1)){
  const j=rec.indexOf('\n'),id=rec.slice(0,j).trim();
  if(!keys.has(id))continue;
  const raw=rec.slice(j).replace(/\s/g,'');
  assert(/^[TCAG]+$/.test(raw));
  refs.set(id,Uint8Array.from(raw,b=>'TCAG'.indexOf(b)));
}
const B=bank(),depth=B[0][0].length,baseline=renderer(B);
const newTracks=()=>Array.from({length:4},()=>new Float64Array(N));
const plus=newTracks(),minus=newTracks(),alone=newTracks(),total=new Float64Array(N*8),zero=new Float64Array(8);
const metrics=['echo','negative','isolated','fixedGraph','movingGraph','dnaGraph','identity','excess'];
const maxGap=53;
const gapNames=Array.from({length:maxGap},(_,i)=>i+1);
const rows=[['split','family','label','role','id','start','original','currentOnly','graph22',
             ...metrics.flatMap(m=>gapNames.map(d=>m+'_'+d))].join('\t')];
let checked=0;
for(const r of panel){
  const seq=refs.get(r.id),a=+r.start,x=seq.subarray(a,a+N),dna=indicators(x);
  assert.equal(x.length,N);assert(Math.abs(power(dna)-Number(r.storedDNA))<1e-7);
  // Cache complex sums for the original synth including true left context.
  total.fill(0);
  const attacks=[];
  for(let i=-maxGap;i<N;i++){
    const j=a+i;
    attacks[i+maxGap]=j<0?zero:B[j&3][seq[j]][0];
    if(i>=0)for(let t=0;t<depth && t<=j;t++){
      const u=B[(j-t)&3][seq[j-t]][t];
      for(let k=0;k<8;k++)total[i*8+k]+=u[k];
    }
  }
  const audio=baseline(seq,a,N);
  for(let i=0;i<N;i++)for(let c=0;c<4;c++){
    const v=attacks[i+maxGap];
    alone[c][i]=Math.sqrt(v[c*2]**2+v[c*2+1]**2);
  }
  const base=power(audio),current=power(alone),g22=graph(audio,0,N,22);
  const counts=[0,0,0,0];
  for(const b of x)counts[b]++;
  const chance=counts.reduce((s,n)=>s+n*(n-1),0)/(N*(N-1));
  const v=Object.fromEntries(metrics.map(k=>[k,[]]));
  for(let d=1;d<=maxGap;d++){
    for(let i=0;i<N;i++){
      const attack=attacks[i+maxGap],copy=attacks[i+maxGap-d];
      for(let c=0;c<4;c++){
        const k=c*2,re=total[8*i+k],im=total[8*i+k+1],f=.1*copy[k],g=.1*copy[k+1];
        plus[c][i]=Math.sqrt((re+f)**2+(im+g)**2);
        minus[c][i]=Math.sqrt((re-f)**2+(im-g)**2);
        alone[c][i]=Math.sqrt((attack[k]+f)**2+(attack[k+1]+g)**2);
      }
    }
    const same=identity(x,d);
    v.echo.push(power(plus));v.negative.push(power(minus));v.isolated.push(power(alone));
    v.fixedGraph.push(graph(plus,0,N,22));
    // One connected chain has no nonconstant zero mode. Lag 1 is undefined here.
    v.movingGraph.push(d===1?'NA':graph(audio,0,N,d));
    v.dnaGraph.push(d===1?'NA':graph(dna,0,N,d));
    v.identity.push(same);v.excess.push(same-chance);
  }
  if(parity){
    const q=previous.get(uid(r));
    const compare=(a,b)=>{assert(Math.abs(a-(+b))<1e-10,[uid(r),a,b]);checked++;};
    compare(base,q.original);compare(current,q.last_0);compare(g22,q.audio_graph_22);
    for(const d of [1,2,3,4,10,11,19,21,22,23,24,44]){
      compare(v.echo[d-1],q['add_'+d]);compare(v.negative[d-1],q['subtract_'+d]);
    }
  }
  rows.push([r.split,r.family,r.label,r.role,r.id,r.start,base,current,g22,...metrics.flatMap(m=>v[m])].join('\t'));
}
assert.equal(rows.length,4462);
writeFileSync(out+'/windows.tsv',rows.join('\n')+'\n');
console.log('Scored',rows.length-1,'windows;',checked,'checks against the earlier echo implementation.');
