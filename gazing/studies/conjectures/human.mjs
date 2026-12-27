import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {root,encode,exact,score,basis,project,dot,render,indicators,analyzer,tsv} from './signal.mjs';
const dir=root+'/H/',rows=[],fft=analyzer(256),f=basis(256,1/3);
const load=file=>readFileSync(dir+file,'utf8').trim().split('\n').slice(1).map(r=>r.split('\t'));
const phi=(t,j)=>dot(project(t,0,0,f),project(t,j,j,f));
for(const [id,c,span,query,context] of load('panel.tsv')){
 const x=encode(context),v=encode(query);
 assert.equal(x.length,4096);
 for(const [branch,fn] of [['dna',indicators],['audio',render]]){
   const t=fn(v),gc=v.reduce((s,a)=>s+(a&1),0)/v.length;
   if(+span===1){
     assert(query[256]==='G'&&v.length===513);
     const edited=fn(encode(query.slice(0,256)+query.slice(257)));
     rows.push([id,branch,phi(edited,256)-phi(t,257),phi(t,257),phi(edited,256),exact(t),exact(edited),gc]);
   }else{
     const a=score(fft(fn(x),+c-128),256);
     rows.push([id,branch,branch==='dna'?a.dna:a.cds,'-','-',exact(t),'-',gc]);
   }
 }
}
tsv(dir+'scores.tsv','id branch score before after P3 P3after gc'.split(' '),rows);
const sha=createHash('sha256').update(readFileSync(dir+'scores.tsv')).digest('hex');
writeFileSync(dir+'blind.sha256',sha+'  scores.tsv\n');
