// This stage runs after both ranked lists have been saved.
import assert from "node:assert/strict";
import { existsSync, readFileSync, writeFileSync } from "node:fs";
import { inflateSync } from "node:zlib";
import { BASES } from "../../renderer/reference.mjs";
import { read, genome, sha, tsv, root } from "./reference.mjs";

const refs={
  "HQ693844.1":["plastid","daa9d69727d7c45865e3dacde22552ac28b4d21593d3b369b0d131f2710645e1"],
  "HQ874522.1":["mitochondrion","ea106e93ad3c5ddc25fa773e7e7cdfaf33c8aa16151d1ba36d6ce2e4d50462d8"],
  "AB008896.1":["Zepp","ffb29a46103289c5d7ae2c8fdf001c0f624fddcd024433f85aca50ebfd15e8d9"],
  "AB009014.1":["Zepp","8eaaad03af1e3e918e0ac15198e43176c076f993fd8f6f914c60994d0d6a44f4"]
};
const query="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="+Object.keys(refs).join(",");
const controlFile=root+"/input/controls.fa";
function controls(text) {
  const records=text.split(">").slice(1).map(entry=>{
    const [header,...lines]=entry.split(/\r?\n/), id=header.split(" ")[0], seq=lines.join("").toUpperCase();
    assert.ok(Object.hasOwn(refs,id));
    const [track,hash]=refs[id];
    assert.equal(sha(seq),hash,id);
    return {id,track,hash,seq};
  });
  assert.equal(new Set(records.map(x=>x.id)).size,4);
  assert.equal(records.length,4);
  return records;
}

// This pinned little-endian BigBed has one chromosome-tree leaf and one
// data-index leaf per file. Read full-resolution blocks, never zoom summaries.
export function tandemRecords(f,regions) {
  const u16=i=>f.readUInt16LE(i),u32=i=>f.readUInt32LE(i),u64=i=>Number(f.readBigUInt64LE(i));
  assert.equal(u32(0),0x8789f2eb);
  const tree=u64(8),data=u64(16),index=u64(24),keys=u32(tree+8);
  assert.equal(u32(tree),0x78ca8c91);
  assert.equal(f[tree+32],1);
  assert.equal(u16(tree+34),regions.size);
  const names=[];
  for(let i=0;i<regions.size;i++) {
    const k=tree+36+(keys+8)*i,id=f.toString("ascii",k,k+keys).replace(/\0+$/,"");
    assert.equal(regions.get(id).length,u32(k+keys+4));
    names[u32(k+keys)]=id;
  }
  assert.equal(u32(index),0x2468ace0);
  assert.equal(f[index+48],1);
  const items=[];
  for(let i=0;i<u16(index+50);i++) {
    const j=index+52+32*i,offset=u64(j+16),length=u64(j+24);
    const block=inflateSync(f.subarray(offset,offset+length));
    for(let k=0;k<block.length;) {
      const id=names[block.readUInt32LE(k)],start=block.readUInt32LE(k+4),end=block.readUInt32LE(k+8);
      const stop=block.indexOf(0,k+12);
      assert.ok(stop>k);
      const fields=block.toString("ascii",k+12,stop).split("\t");
      assert.equal(fields.length,13);
      items.push([id,start,end,"tandem",fields[1]]);
      k=stop+1;
    }
  }
  assert.equal(items.length,u64(data));
  return items;
}

// TCAG encodes complements via XOR 2. Both 50-bit keys are exact doubles.
// Use the union of matched 25-mers. This is an evidence track, not an alignment.
export function words(bases,visit) {
  const head=2**48;
  let f=0,r=0,valid=0;
  for(let j=0;j<bases.length;j++) {
    const b=bases[j];
    if(b>3) {f=r=valid=0;continue;}
    f=(f%head)*4+b;
    r=Math.floor(r/4)+(b^2)*head;
    if(++valid>=25) visit(Math.min(f,r),j-24);
  }
}
function matchReferences(records,regions,add) {
  const index=new Map();
  for(const [i,{seq,track}] of records.entries()) {
    const extended=track==="Zepp" ? seq : seq+seq.slice(0,24);
    const bases=Uint8Array.from(extended,x=>BASES.indexOf(x));
    words(bases,(key,start)=>{
      const pairs=new Set();
      for(let k=start;k<start+24;k++) pairs.add(4*bases[k]+bases[k+1]);
      if(pairs.size>=8) index.set(key,(index.get(key)||0)|(1<<i));
    });
  }
  for(const {id,bases} of regions.values()) {
    const merged=records.map(()=>[]);
    words(bases,(key,start)=>{
      const flags=index.get(key);
      if(!flags) return;
      for(let k=0;k<records.length;k++) if(flags&(1<<k)) {
        const group=merged[k],last=group.at(-1);
        if(last && last[1]>=start) last[1]=start+25;
        else group.push([start,start+25]);
      }
    });
    merged.forEach((intervals,i)=>{
      for(const [a,b] of intervals) add(id,a,b,records[i].track,records[i].id);
    });
  }
}

if(import.meta.main) {
  if(!existsSync(controlFile) && process.argv.includes("--fetch")) {
    const response=await fetch(query);
    if(!response.ok) throw new Error("NCBI "+response.status);
    const text=await response.text();
    controls(text);
    writeFileSync(controlFile,text,{flag:"wx"});
  }
  const records=controls(readFileSync(controlFile,"utf8"));
  tsv("controls",records.map(({id,track,hash,seq})=>({id,track,bases:seq.length,sha256:hash,url:"https://www.ncbi.nlm.nih.gov/nuccore/"+id})));
  const regions=genome(),rows=[],transcripts=new Map();
  function add(id,start0,end0,track,label) {
    assert.ok(start0>=0 && start0<end0 && end0<=regions.get(id).length, [id,start0,end0,track].join(" "));
    rows.push({id,start0,end0,track,label});
  }
  for(const line of read("refseq").trim().split("\n")) {
    const [id,source,type,a,b,,,,fields]=line.split("\t");
    assert.equal(source,"ncbiRefSeq.2025-06-09");
    if(!["transcript","CDS","exon"].includes(type)) continue;
    const tx=fields.match(/transcript_id "([^"]+)"/)[1], gene=fields.match(/gene_id "([^"]+)"/)[1];
    add(id,+a-1,+b,type,gene);
    if(type==="transcript") {
      assert.ok(!transcripts.has(tx));
      transcripts.set(tx,{id,gene,exons:[]});
    }
    if(type==="exon") transcripts.get(tx).exons.push([+a-1,+b]);
  }
  for(const {id,gene,exons} of transcripts.values()) {
    exons.sort((a,b)=>a[0]-b[0]);
    for(let i=1;i<exons.length;i++) if(exons[i-1][1]<exons[i][0])
      add(id,exons[i-1][1],exons[i][0],"intron",gene);
  }
  for(const line of read("repeats").trim().split("\n").slice(3)) {
    const f=line.trim().split(/\s+/);
    assert.ok(["Low_complexity","Simple_repeat","rRNA"].includes(f[10]));
    add(f[4],+f[5]-1,+f[6],f[10],f[9]);
  }
  for(const row of tandemRecords(read("tandem"),regions)) add(...row);
  matchReferences(records,regions,add);
  rows.sort((a,b)=>a.id.localeCompare(b.id)||a.start0-b.start0||a.end0-b.end0);
  tsv("tracks",rows);
  console.log(Object.fromEntries(Object.entries(Object.groupBy(rows,x=>x.track)).map(([k,v])=>[k,v.length])));
}
