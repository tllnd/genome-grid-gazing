import assert from "node:assert/strict";
import {execFileSync} from "node:child_process";
import {openSync,writeFileSync,writeSync,closeSync,readFileSync} from "node:fs";
import {endianness} from "node:os";
import {genome,sha} from "../c169/reference.mjs";
import {analyzer,peak,predict,frozenFeatures} from "../c169/spectrum.mjs";
import {graph} from "../echo/graph.mjs";
import {methods,out,table} from "./common.mjs";
assert.equal(endianness(),"LE");
const records=new Map();
for(const {chr,split,start,end,baseCodesSHA256} of JSON.parse(readFileSync("local-data/fourier/manifest.json")).regions) {
  if(split==="validation")continue;
  const packed=Buffer.concat(Array.from({length:4},(_,i)=>execFileSync("unzip",["-p","local-data/hg38-self-host.zip","data/hg38/blocks/"+chr+"/"+(start/262144+i)+".dna"])));
  const bases=Uint8Array.from({length:end-start},(_,i)=>(packed[i>>2]>>(6-2*(i%4)))&3);
  assert.equal(sha(bases),baseCodesSHA256);
  records.set(chr,{split,start,bases});
}
for(const [id,{bases}] of genome())records.set(id,{split:"alga",start:0,bases});
for(const r of records.values()){
  r.n=1+Math.floor((r.bases.length-256)/32);
  r.mask=new Uint8Array(r.n);
}
function mark(id,a,b,flag){
  const r=records.get(id);
  if(!r)return;
  const bin=x=>Math.ceil((x-r.start-128)/32);
  for(let i=Math.max(0,bin(a));i<Math.min(r.n,bin(b));i++)r.mask[i]|=flag;
}
for(const {chr,task,start0,end0} of table("local-data/fourier/truth.tsv"))if(task==="cds")mark(chr,start0,end0,1);
for(const row of readFileSync("local-data/c169/tracks.tsv","utf8").split("\n")){
  const [id,a,b,track,label]=row.split("\t");
  if(track==="CDS")mark(id,a,b,1);
  if(track==="tandem")mark(id,a,b,[21,22,23,42,43,44].includes(+label)?6:2);
}
const layout=["id\tsplit\tn\tcds\ttandem"];
for(const [id,r] of records)layout.push([id,r.split,r.n,r.mask.reduce((s,v)=>s+(v&1),0),r.mask.reduce((s,v)=>s+((v>>1)&1),0)].join("\t"));
writeFileSync(out+"layout.tsv",layout.join("\n")+"\n");
writeFileSync(out+"labels.u8",Buffer.concat(Array.from(records.values(),r=>r.mask)));
const fft=analyzer(256);
for(const [name,render] of Object.entries(methods)){
  if(process.argv.length>2&&!process.argv.slice(2).includes(name)) continue;
  const fd=openSync(out+name+".bin","w");
  console.time(name);
  for(const {bases,n} of records.values()){
    const tracks=render(bases), rows=new Float64Array(n*19);
    for(let j=0;j<n;j++){
      const a=j*32,k=j*19, spec=fft(tracks,a),f=frozenFeatures(spec);
      assert.equal(f.length,15);
      rows.set(f,k);
      rows[k+15]=predict(name==="dna"?"dna":"audio",f);
      rows[k+16]=graph(tracks,a,256,22);
      rows[k+17]=graph(tracks,a,256,3);
      rows[k+18]=peak(spec.power).share;
    }
    assert.equal(writeSync(fd,rows),rows.byteLength);
  }
  closeSync(fd);console.timeEnd(name);
}
