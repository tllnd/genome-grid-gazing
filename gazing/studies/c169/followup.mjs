// Exploratory follow-up to the residual screen. These are the loci with
// >=50 target bases in matching 25-mers, including the original window.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { reverse } from "./audit.mjs";
import { genome, root, tsv } from "./reference.mjs";
import { analyzer, peak } from "./spectrum.mjs";
import { spectrogram } from "../audio.mjs";
import { shuffledCopy } from "../../renderer/voice.mjs";

// Smith-Waterman, linear gap penalty. Return zero-based spans, plus aligned
// query positions. Score both strands separately, without terminal penalties.
export function align(x,y) {
  const w=y.length+1,d=new Int32Array((x.length+1)*w);
  let best=0;
  for(let i=1;i<=x.length;i++) for(let j=1;j<=y.length;j++) {
    const k=i*w+j;
    d[k]=Math.max(0,d[k-w-1]+(x[i-1]===y[j-1]?2:-3),d[k-w]-4,d[k-1]-4);
    if(d[k]>d[best]) best=k;
  }
  const endX=Math.floor(best/w),endY=best%w;
  let i=endX,j=endY,k=best,columns=0,matches=0;
  const identical=[];
  while(d[k]>0) {
    columns++;
    if(d[k]===d[k-w-1]+(x[i-1]===y[j-1]?2:-3)) {
      if(x[i-1]===y[j-1]) { matches++;identical.push(i-1); }
      i--;j--;
    } else if(d[k]===d[k-w]-4) i--;
    else j--;
    k=i*w+j;
  }
  return {score:d[best],startX:i,endX,startY:j,endY,columns,matches,identical};
}
function rows(name) {
  const [head,...body]=readFileSync(root+"/"+name+".tsv","utf8").trim().split("\n").map(x=>x.split("\t"));
  return body.map(row=>Object.fromEntries(head.map((k,i)=>[k,row[i]])));
}
if(import.meta.main) {
  const g=genome(),rank=843;
  const seed=rows("candidates").find(p=>+p.rank===rank);
  const x=g.get(seed.id).bases.slice(+seed.start0,+seed.end0);
  const evidence=rows("word-hits").filter(h=>+h.rank===rank && !(h.id===seed.id && +h.start0<+seed.end0 && +h.end0>+seed.start0));
  const tracks=Object.groupBy(rows("tracks"),r=>r.id);
  const coverage=x.map(()=>0),same=coverage.slice(),analyze=analyzer(x.length);
  const padding=512;
  const longQuery=g.get(seed.id).bases.slice(seed.start0-padding,+seed.end0+padding);
  const spanSupport=new Uint16Array(longQuery.length);
  const summaries=evidence.map(h=>{
    const target=g.get(h.id).bases,lo=Math.max(0,h.start0-256),hi=Math.min(target.length,+h.end0+256);
    const y=target.slice(lo,hi);
    const pos=align(x,y),neg=align(x,reverse(y)),forward=pos.score>=neg.score,r=forward?pos:neg;
    const a=forward?lo+r.startY:hi-r.endY,b=forward?lo+r.endY:hi-r.startY;
    assert.ok(a<h.end0 && b>h.start0);
    for(let i=r.startX;i<r.endX;i++) coverage[i]++;
    for(const i of r.identical) same[i]++;
    // The seed can truncate a repeat. Extend with 512 bp on both sides,
    // using only alignments that still cover the target seed.
    // If a stronger neighboring match displaces this one, restrict the
    // target flank to 100 bases on each side of the seed alignment.
    function expand(left,right) {
      const outerLo=Math.max(0,left),outerHi=Math.min(target.length,right);
      const expanded=target.slice(outerLo,outerHi);
      const long=align(longQuery,forward?expanded:reverse(expanded));
      const startLong=forward?outerLo+long.startY:outerHi-long.endY;
      const endLong=forward?outerLo+long.endY:outerHi-long.startY;
      const valid=startLong<+h.end0 && endLong>+h.start0 && long.startX<768 && long.endX>512;
      return {long,startLong,endLong,valid};
    }
    const broad=expand(lo-padding,hi+padding);
    const {long,startLong,endLong,valid}=broad.valid ? broad : expand(a-100,b+100);
    assert.ok(valid);
    for(let k=long.startX;k<long.endX;k++) spanSupport[k]++;
    const has=track=>+tracks[h.id].some(t=>t.track===track && +t.start0<h.end0 && +t.end0>h.start0);
    // Recover a homolog-centered 256-base window by projecting the midpoint
    // of the aligned query span onto the target. No search for a better peak.
    const mid=Math.round((a+b)/2+(forward?1:-1)*(128-(r.startX+r.endX)/2));
    const start=mid-128;
    assert.ok(start>=32 && start+256<=target.length);
    const context=start%4+32;
    const power=analyze(spectrogram(target.slice(start-context,start+256)),context).power;
    const {share,bin}=peak(power);
    return {id:h.id,hit_start0:h.start0,hit_end0:h.end0,covered_bp:h.bp,
      align_start0:a,align_end0:b,strand:forward?"+":"-",query_start0:r.startX,query_end0:r.endX,
      restricted_flank:+!broad.valid,extended_start0:startLong,extended_end0:endLong,
      extended_offset0:long.startX-padding,extended_limit0:long.endX-padding,
      extended_columns:long.columns,extended_matches:long.matches,
      columns:r.columns,matches:r.matches,identity:r.matches/r.columns,intron:has("intron"),exon:has("exon"),
      transcript:has("transcript"),tandem:has("tandem"),window_start0:start,share,bin,
      seed_band:power[4]+power[5]+power[6]};
  });
  tsv("matches-843",summaries);
  tsv("extension-843",Array.from(spanSupport,(covered,k)=>({offset0:k-padding,covered})));
  const profile=Array.from(x,(_,i)=>({offset0:i,covered:coverage[i],identical:same[i]}));
  tsv("support-843",profile);
  const shared=profile.filter(p=>p.covered>=0.8*evidence.length).map(p=>p.offset0);
  assert.ok(shared.length && shared.at(-1)-shared[0]+1===shared.length);
  const complement=profile.map(p=>p.offset0).filter(i=>!shared.includes(i));
  const original=g.get(seed.id).bases.slice(seed.start0-32,+seed.end0);
  const draws=[];
  let state=843;
  const random=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/2**32);
  for(const [part,indices] of [["shared",shared],["remainder",complement]]) {
    for(let j=1;j<=500;j++) {
      const input=original.slice(),order=shuffledCopy(indices,random);
      indices.forEach((i,k)=>input[32+i]=x[order[k]]);
      const power=analyze(spectrogram(input),32).power;
      draws.push({part,draw:j,share:peak(power).share,seed_band:power[4]+power[5]+power[6]});
    }
  }
  tsv("perturb-843",draws);
  console.log("Query support from",shared[0],"to",shared.at(-1)+1,"(end exclusive)");
}
