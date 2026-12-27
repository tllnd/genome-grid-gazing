/** Full-assembly stress test on the previously studied Epistylis assembly. */
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {bank,renderer,ramp} from './kernels.mjs';
import {graph,specific22} from './graph.mjs';
import {analyzer} from '../c169/spectrum.mjs';

const [fasta,targets,out]=process.argv.slice(2);
const ref=readFileSync(fasta);
assert.equal(createHash('sha256').update(ref).digest('hex'),'106826d0dbd410bf71564b68f7dc44ec4ff6697ac530fe93a690fa638b53518b');
const chosen=JSON.parse(readFileSync(out+'/selected.json'));
assert.equal(chosen.echo,'feedback_85');
assert.equal(chosen.other,'audio_graph_22');

const combined=process.argv.includes('--combined');
const audit=process.argv.includes('--audit');
assert(!(audit && combined));
const sensitivity=['dry_graph22','slope5_graph22','feedback55_graph22','feedback75_graph22',
                   'feedback85_long_graph22','feedback85_graph21','feedback85_graph23'];
const names=audit?sensitivity:combined?['feedback85_graph22','feedback85_graph22_unique','audio_graph22_unique','dna_graph22_unique']:['original','slope_5','feedback_85','audio_graph_22','identity_22','dna_graph_22'];
const N=1607204, id=new Int32Array(N), start=new Int32Array(N), width=new Int32Array(N);
const scores=Object.fromEntries(names.map(m=>[m,new Float32Array(N)]));
const base=bank();
const models=audit ? [bank({feedback:0}),ramp(base,.05),bank({feedback:.55}),bank({feedback:.75}),
                      bank({feedback:.85,maxEchoes:48}),bank({feedback:.85})].map(renderer) :
                     [renderer(base),combined?null:renderer(ramp(base,.05)),renderer(bank({feedback:.85}))];
const steps=[[256,32],[1024,256],[4096,1024]].map(([n,s])=>[n,s,analyzer(n)]);
const ids=[];
let row=0;

for(const rec of ref.toString('ascii').split('>').slice(1)){
  const header=rec.indexOf('\n'),name=rec.slice(0,header).trim();
  const raw=rec.slice(header).replace(/\s/g,'');assert(/^[TCAG]+$/.test(raw));
  const seq=Uint8Array.from(raw,b=>'TCAG'.indexOf(b));
  const sid=ids.push(name)-1;
  const y=models.map(render=>render?.(seq)),dna=[0,1,2,3].map(c=>seq.map(x=>+(x===c)));
  const lagCount=new Uint32Array(seq.length+1);
  for(let p=22;p<seq.length;p++)lagCount[p+1]=lagCount[p]+(seq[p]===seq[p-22]);
  for(let block=0;block<seq.length;block+=262144){
    for(const [n,stride,fft] of steps){
      const first=Math.ceil(n/24),last=Math.floor(n/21);
      for(let a=block;a<block+262144 && a+n<=seq.length;a+=stride){
        id[row]=sid;start[row]=a;width[row]=n;
        if(audit){
          for(let r=0;r<5;r++)scores[sensitivity[r]][row]=graph(y[r],a,n);
          scores.feedback85_graph21[row]=graph(y[5],a,n,21);
          scores.feedback85_graph23[row]=graph(y[5],a,n,23);
          row++;
          continue;
        }
        if(combined){
          scores.feedback85_graph22[row]=graph(y[2],a,n);
          scores.feedback85_graph22_unique[row]=specific22(y[2],a,n);
          scores.audio_graph22_unique[row]=specific22(y[0],a,n);
          scores.dna_graph22_unique[row]=specific22(dna,a,n);
          row++;
          continue;
        }
        for(let i=0;i<3;i++){
          const p=fft(y[i],a).power;
          let q=0;
          for(let k=first;k<=last;k++)q=Math.max(q,p[k-1]+p[k]+p[k+1]);
          scores[names[i]][row]=q;
        }
        scores.audio_graph_22[row]=graph(y[0],a,n);
        scores.dna_graph_22[row]=graph(dna,a,n);
        scores.identity_22[row]=(lagCount[a+n]-lagCount[a+22])/(n-22);
        row++;
      }
    }
  }
  if(sid%300===0)console.log(row,'windows');
}
assert.equal(row,N);
const order=Uint32Array.from({length:N},(_,i)=>i);
const sets=steps.map(([n])=>order.filter(i=>width[i]===n));
const calls=[];
for(const method of names){
  const tail=new Float64Array(N),s=scores[method];
  for(const rows of sets){
    rows.sort((i,j)=>s[j]-s[i]);
    for(let a=0,b;a<rows.length;a=b){
      for(b=a+1;b<rows.length&&s[rows[a]]===s[rows[b]];b++){}
      for(let i=a;i<b;i++)tail[rows[i]]=b/rows.length;
    }
  }
  const ranked=order.slice().sort((i,j)=>tail[i]-tail[j]||width[i]-width[j]||i-j);
  const seen=ids.map(()=>[]);
  let rank=0;
  for(const r of ranked){
    const a=start[r],b=a+width[r],sid=id[r];
    if(seen[sid].some(([x,y])=>a<y+1000 && b+1000>x))continue;
    seen[sid].push([a,b]);
    calls.push([method,++rank,ids[sid],a,b,r,s[r],tail[r]]);
    if(rank===100)break;
  }
}
function table(name,head,rows){
  writeFileSync(out+'/'+(combined?'extra_':audit?'audit_':'')+name+'.tsv',[head.split(' '),...rows].map(r=>r.join('\t')+'\n').join(''));
}
table('ranks','method rank id start end row score tail',calls);
const loci=readFileSync(targets,'utf8').trim().split('\n').slice(1).map(r=>r.split('\t'));
const details=[],summary=[];
for(const m of names){
  const list=calls.filter(c=>c[0]===m);
  function check(pad){
    const found=new Set(),families=new Map();
    for (const [method,rank,k,a,b] of list){
      const mid=(a+b)/2,options=[];
      for(const [label,contig,x,y,fam,rna] of loci){
        if(contig!==k||found.has(label))continue;
        const gap=Math.max(0,+x-mid,mid-y+1);
        if(gap<=pad)options.push([gap,Math.abs(+x+(+y)-1-2*mid),+label,fam,rna]);
      }
      options.sort((u,v)=>u[0]-v[0]||u[1]-v[1]||u[2]-v[2]);
      if(options.length){
        const [,,label,fam,rna]=options[0];
        found.add(String(label));families.set(fam,(families.get(fam)||0)+1);
        if(pad===128)details.push([method,rank,k,a,b,label,fam,rna]);
      }
    }
    return [found.size,families.size,Math.max(0,...families.values())];
  }
  const [n,f,largest]=check(128),[strict]=check(0);
  const matched=details.filter(r=>r[0]===m && +r[7]>0);
  summary.push([m,n,strict,f,largest,matched.length,new Set(matched.map(r=>r[6])).size]);
}
if(!combined&&!audit)assert.deepEqual(summary[0].slice(1,4),[15,14,7]);
if(!combined&&!audit)assert.deepEqual(summary[4].slice(1,4),[34,34,6]);
table('genome','method hits strict families largest RNA_loci RNA_families',summary);
table('hits','method rank id start end label family targetRNA',details);
console.log(summary);
