// Post-selection diagnostics. Each of the retained windows has already been
// selected for an extreme audio score, so simulation counts are not p-values.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { shuffledCopy } from "../../renderer/voice.mjs";
import { spectrogram } from "../audio.mjs";
import { analyzer, peak } from "./spectrum.mjs";
import { genome, read, root, tsv } from "./reference.mjs";
import { words } from "./tracks.mjs";

export const reverse=bases=>bases.slice().reverse().map(b=>b^2);
export function byPairs(seq,random) {
  const outgoing=[[],[],[],[]];
  for(let i=1;i<seq.length;i++) outgoing[seq[i-1]].push(seq[i]);
  for(let n=0;n<10000;n++) {
    const links=outgoing.map(x=>shuffledCopy(x,random)),result=[seq[0]];
    while(links[result.at(-1)].length) result.push(links[result.at(-1)].pop());
    if(result.length===seq.length) return Uint8Array.from(result);
  }
  throw new Error("Unable to preserve dinucleotides");
}
function byPhase(seq,random) {
  const result=seq.slice();
  for(let phase=0;phase<3;phase++) {
    const group=shuffledCopy(seq.filter((_,i)=>i%3===phase),random);
    for(let j=phase;j<seq.length;j+=3) result[j]=group[(j-phase)/3];
  }
  return result;
}
function table(name) {
  const [header,...data]=readFileSync(root+"/"+name+".tsv","utf8").trim().split("\n").map(l=>l.split("\t"));
  return data.map(r=>Object.fromEntries(header.map((k,i)=>[k,r[i]])));
}
function lag(seq) {
  let score=0,period;
  for(let k=1;k<=seq.length/4;k++) {
    let m=0;
    for(let i=k;i<seq.length;i++) if(seq[i]===seq[i-k]) m++;
    const v=m/(seq.length-k);
    if(v>score) {score=v; period=k;}
  }
  return {lag_bp:period,lag_identity:score};
}
function checks(p,draws,powers) {
  const {seq,ref,rank,start0:a,end0:b,width:n}=p;
  const analyze=analyzer(n);
  assert.ok(a>=160 && b+160<=ref.length);
  const audio=(s,offset=32)=>analyze(spectrogram(s),offset).power;
  const context=ref.slice(a-32,b);
  const original=audio(context).slice(),score=peak(original).share;
  assert.ok(Math.abs(score-p.share)<1e-8);
  const rev=audio(reverse(ref.slice(a,b+32))).slice();
  const rotate=audio(context.map(x=>(x+1)%4)).slice();
  const phase=[0,1,2,3].map(i=>peak(audio(ref.slice(a-32-i,b),32+i)).share);
  const shift=n===256?32:128;
  const displaced=[-shift,shift].map(i=>peak(audio(ref.slice(a-32+i,b+i))).share);
  for(let k=0;k<original.length;k++) powers.push({rank,k,cycles_per_bp:k/n,power:original[k],reverse:rev[k],remapped:rotate[k]});
  let state=169000+rank;
  const rng=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/2**32);
  const stats={};
  for(const [key,shuffle] of [["pairs",byPairs],["mod3",byPhase]]) {
    const values=[];
    for(let i=0;i<199;i++) {
      context.set(shuffle(seq,rng),32);
      const value=peak(audio(context)).share;
      values.push(value);
      draws.push({rank,control:key,draw:i+1,share:value});
    }
    values.sort((a,b)=>a-b);
    stats[key+"_median"]=values[99];
    stats[key+"_q95"]=values[189];
    stats[key+"_ge"]=values.filter(x=>x>=score).length;
  }
  return {...lag(seq),phase_min:Math.min(...phase),shift_min:Math.min(...displaced),
          reverse_share:peak(rev).share,remap_share:peak(rotate).share,...stats};
}
// Search every scaffold for the candidates' exact words on either strand.
// Merge nearby target words. Count only distinct covered target bases.
function relatives(candidates,regions) {
  const index=new Map(),hits=[];
  for(const {seq,rank} of candidates) {
    words(seq,key=>{
      if(!index.has(key)) index.set(key,new Set());
      index.get(key).add(rank);
    });
  }
  for(const {id,bases} of regions.values()) {
    const current=new Map();
    words(bases,(key,j)=>{
      const ranks=index.get(key);
      if(!ranks) return;
      for(const rank of ranks) {
        const last=current.get(rank);
        if(last && j<=last.end0+64) {
          last.bp+=Math.min(25,j+25-last.end0);
          last.end0=j+25;
        } else {
          const row={rank,id,start0:j,end0:j+25,bp:25};
          hits.push(row);
          current.set(rank,row);
        }
      }
    });
  }
  return hits.filter(x=>x.bp>=50);
}

// Extend an ungapped seed with match +1, mismatch -3, stopping at a
// 25-point drop from the best score. Do not bridge assembly ends.
export function extend(x,y,i,j,direction) {
  const equal=k=>x[i+k]===(direction===1?y[j+k]:(y[j-k]^2));
  const side=step=>{
    let best=0,score=0,end=0;
    for(let k=step; i+k>=0 && i+k<x.length && j+direction*k>=0 && j+direction*k<y.length;k+=step) {
      score+=equal(k)?1:-3;
      if(score>best) {best=score; end=k;}
      if(best-score>=25) break;
    }
    return end;
  };
  const lo=side(-1),hi=side(1);
  let matches=0;
  for(let k=lo;k<=hi;k++) matches+=+equal(k);
  return {a0:i+lo,a1:i+hi+1,b0:j+Math.min(direction*lo,direction*hi),
          b1:j+Math.max(direction*lo,direction*hi)+1,strand:direction===1?"+":"-",length:hi-lo+1,matches};
}
function linkPairs(candidates) {
  const pairs=[];
  for(const [i,x] of candidates.entries()) for(const y of candidates.slice(i+1)) {
    let best=null;
    for(const direction of [1,-1]) {
      const target=direction===1?y.seq:reverse(y.seq);
      const encoded=Buffer.from(target);
      for(let q=0;q<=x.width-25;q++) {
        const j=encoded.indexOf(x.seq.subarray(q,q+25));
        if(j<0) continue;
        const r=extend(x.ref,y.ref,x.start0+q,direction===1?y.start0+j:y.end0-1-j,direction);
        if(!best || r.length>best.length) best=r;
        q+=Math.min(r.a1-x.start0-q,25)-1;
      }
    }
    if(best) pairs.push({rankA:x.rank,rankB:y.rank,idA:x.id,idB:y.id,...best});
  }
  return pairs;
}
if(import.meta.main) {
  const regions=genome(),all=table("annotated-peaks");
  const selected=all.filter(r=>r.method==="audio" && r.explained==="FALSE" && r.Zepp_near==="FALSE"
    && ["intergenic","intron"].includes(r.context));
  const candidates=selected.map(r=>{
    const ref=regions.get(r.id).bases;
    return {...r,ref,rank:+r.rank,width:+r.width,start0:+r.start0,end0:+r.end0,seq:ref.slice(+r.start0,+r.end0)};
  });
  const overlap=(x,y)=>x.id===y.id && +x.start0<+y.end0 && +x.end0>+y.start0;
  const tracks=table("tracks").filter(r=>["transcript","tandem","Simple_repeat","Low_complexity","Zepp"].includes(r.track));
  for(const track of ["augustus","xeno"]) {
    for(const line of read(track).trim().split("\n")) {
      const [id,,type,a,b,,,,fields]=line.split("\t");
      if(type!=="exon") continue;
      assert.ok(+a>0 && +a<=+b && +b<=regions.get(id).length);
      tracks.push({id,start0:+a-1,end0:+b,track,label:fields.match(/gene_id "([^"]+)"/)[1]});
    }
  }
  const relativesFound=relatives(candidates,regions);
  tsv("word-hits",relativesFound);
  const pairs=linkPairs(candidates);
  tsv("linked-peaks",pairs);
  const draws=[],powers=[];
  const results=candidates.map(p=>{
    const {rank,id,start0,end0,context,gene_ids,period_bp,gc,share,other_share}=p;
    const nearest=type=>tracks.reduce((gap,t)=>t.id===id && t.track===type ?
      Math.min(gap,Math.max(0,t.start0-end0,start0-t.end0)) : gap,Infinity);
    const models=type=>[...new Set(tracks.filter(x=>x.track===type && overlap(x,p)).map(x=>x.label))].join(",")||".";
    const other=relativesFound.filter(x=>x.rank===rank && !overlap(x,p));
    const comparators=all.filter(x=>x.method==="dna" && overlap(x,p));
    const partners=pairs.filter(x=>x.rankA===rank || x.rankB===rank).map(x=>x.rankA===rank?x.rankB:x.rankA);
    return {rank,id,start0,end0,context,gene_ids,period_bp,gc,share,dna_share:other_share,
      dna_rank:comparators[0]?.rank||".",gene_gap:nearest("transcript"),repeat_gap:Math.min(nearest("tandem"),nearest("Simple_repeat"),nearest("Low_complexity")),
      augustus_exons:models("augustus"),xeno_exons:models("xeno"),other_hits:other.length,
      other_scaffolds:new Set(other.filter(x=>x.id!==id).map(x=>x.id)).size,partners:partners.join(",")||".",...checks(p,draws,powers)};
  });
  tsv("candidates",results);
  tsv("draws",draws);
  tsv("spectra",powers);
  console.log(results.length,"candidate windows,",pairs.length,"pairs sharing a 25-mer");
}
