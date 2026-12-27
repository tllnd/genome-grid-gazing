import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {bank,variants,profile,renderer} from './kernels.mjs';
import {indicators,power,alternatives,identity,N} from './scores.mjs';

const [file,panel,dir,stage]=process.argv.slice(2);
assert(file&&panel&&dir&&['dev','test'].includes(stage),'run.mjs FASTA PANEL OUT dev|test');
mkdirSync(dir,{recursive:true});
const sha=x=>createHash('sha256').update(x).digest('hex');
const fasta=readFileSync(file);
assert.equal(sha(fasta),'106826d0dbd410bf71564b68f7dc44ec4ff6697ac530fe93a690fa638b53518b');
const panelText=readFileSync(panel,'utf8'), raw=panelText.trim().split('\n').slice(1);
const index=new Map(), families=new Set(), controls=new Set();
const data=[];
for(const line of raw){
  const [split,family,label,rna,role,id,start,gc,saved]=line.split('\t');
  assert(!index.has(id)||index.get(id)===split);
  index.set(id,split);
  if(role==='case'){assert(!families.has(family));families.add(family);}
  else {assert(!controls.has([id,start].join('/')));controls.add([id,start].join('/'));}
  if(split===stage)data.push({family,label,rna,role,id,start:+start,gc:+gc,saved:+saved});
}
assert.equal(families.size,109);
const meta={panel:sha(panelText),design:sha(readFileSync(new URL('design.md',import.meta.url)))};
if(stage==='dev')writeFileSync(dir+'/lock.json',JSON.stringify(meta));
else {
  assert.deepEqual(meta,JSON.parse(readFileSync(dir+'/lock.json','utf8')));
  const pick=JSON.parse(readFileSync(dir+'/selected.json','utf8'));
  assert.equal(pick.devSha,sha(readFileSync(dir+'/dev.tsv')));
}
const refs=new Map();
for(const record of fasta.toString('ascii').split('>').slice(1)){
  const p=record.indexOf('\n'),id=record.slice(0,p).trim();
  if(index.get(id)!==stage)continue;
  const seq=record.slice(p).replace(/\s/g,'');
  assert(/^[TCAG]+$/.test(seq));
  refs.set(id,Uint8Array.from(seq,b=>'TCAG'.indexOf(b)));
}
const original=bank(), synth=renderer(original), settings=[];
for(const r of data){
  const seq=refs.get(r.id), a=r.start, x=seq.subarray(a,a+N);
  assert.equal(x.length,N);
  assert.equal(x.reduce((s,v)=>s+(v&1),0),r.gc);
  const dna=indicators(x),audio=synth(seq,a,N);
  const d=power(dna),e=power(audio);
  assert(Math.abs(d-r.saved)<1e-7,'Stage-1 DNA parity');
  // For the reverse strand, preserve phase relative to the other end of the contig.
  const len=Math.min(11,seq.length-a-N);
  const back=seq.slice(a,a+N+len).reverse().map(v=>v^2);
  const rev=power(synth(back,len,N,seq.length-(a+N+len)));
  r.s={dna:d,original:e,identity_22:identity(x,22)};
  for(const [name,t] of [['dna',dna],['audio',audio]])
    for(const [m,v] of Object.entries(alternatives(t))) r.s[name+'_'+m]=v;
  r.s.reverse=rev;r.s.strand_mean=(e+rev)/2;
  r.s.gain=e-d;r.s.ratio=Math.log((e+1e-6)/(d+1e-6));
}
const alternativesList=Object.keys(data[0].s);
for(const [name,group,impulses] of variants(original)){
  const render=renderer(impulses),p=profile(impulses);
  settings.push([name,group,...Array.from({length:12},(_,j)=>p[j]??0),Math.sqrt(p.slice(1).reduce((s,x)=>s+x*x,0))]);
  if (name!=='original') for (const r of data) r.s[name]=power(render(refs.get(r.id),r.start,N));
}
const names=Object.keys(data[0].s);
if(stage==='dev'){
  const headers=['method','group',...Array.from({length:12},(_,j)=>'lag'+j),'tailNorm'];
  const rows=alternativesList.filter(n=>n!=='original').map(n=>[n,['dna','identity_22'].includes(n)?'baseline':'alternative',...Array(13).fill('')]);
  writeFileSync(dir+'/settings.tsv',[headers,...settings,...rows].map(a=>a.join('\t')+'\n').join(''));
  assert.equal(settings.length+rows.length,names.length);
}
const output=[['family','label','targetRNA','role','id','start',...names].join('\t')];
for(const r of data){
  const values=names.map(k=>r.s[k]);assert(values.every(Number.isFinite));
  output.push([r.family,r.label,r.rna,r.role,r.id,r.start,...values].join('\t'));
}
writeFileSync(dir+'/'+stage+'.tsv',output.join('\n')+'\n');
console.log(stage,data.length,'windows',names.length,'methods');
