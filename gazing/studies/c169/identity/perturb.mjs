// Exploratory interventions after ranking. Preserve the overall base counts
// and the number of perturbed bases per 32-bp band in each matched control.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { shuffledCopy } from "../../../renderer/voice.mjs";
import { spectrogram } from "../../audio.mjs";
import { analyzer } from "../spectrum.mjs";
import { genome, root, tsv } from "../reference.mjs";
const g=genome(),analyze=analyzer(256);
const lines=readFileSync(root+"/candidates.tsv","utf8").trim().split("\n").slice(1).map(l=>l.split("\t"));
let state=843924;
const rng=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/2**32);
const rows=[],summaries=[];
for(const [rank,k,label,regions] of [
  [843,5,"both 10-mers",[[107,117],[158,168]]],
  [843,5,"upstream 10-mer",[[107,117]]],
  [843,5,"inner 10-mer",[[158,168]]],
  [843,5,"both with 4 bp flanks",[[103,121],[154,172]]],
  [546,12,"GC runs with 4 bp flanks",[[90,108],[110,127],[131,154],[156,172]]],
  [940,7,"central G runs with 4 bp flanks",[[79,92],[118,137],[155,173],[197,209]]],
  [821,24,"two AT words with 4 bp flanks",[[189,215]]],
  [821,24,"shared segment",[[27,184]]],
  [924,7,"shared segment",[[63,180]]],
  [924,7,"other bases",[[0,63],[180,256]]]
]) {
  const [,id,a,b,,,,,score]=lines.find(r=>+r[0]===rank);
  const original=g.get(id).bases.slice(+a-32,+b);
  function measure(x){
    const p=analyze(spectrogram(x),32).power;
    return p[k-1]+p[k]+p[k+1];
  }
  const observed=measure(original);
  assert.ok(Math.abs(observed-Number(score))<1e-8);
  const positions=regions.flatMap(([l,r])=>Array.from({length:r-l},(_,i)=>l+i));
  const pools=Array.from({length:8},(_,j)=>Array.from({length:32},(_,i)=>32*j+i));
  const sizes=pools.map(pool=>pool.filter(i=>positions.includes(i)).length);
  const sample=indices=>{
    const order=shuffledCopy(indices,rng),input=original.slice();
    indices.forEach((i,j)=>input[i+32]=original[order[j]+32]);
    return measure(input);
  };
  const draws=[];
  for(let draw=1;draw<=500;draw++){
    const mask=pools.flatMap((p,i)=>shuffledCopy(p,rng).slice(0,sizes[i]));
    draws.push({rank,label,draw,shuffle:sample(positions),matched:sample(mask)});
  }
  rows.push(...draws);
  const quant=(name,q)=>draws.map(x=>x[name]).sort((x,y)=>x-y)[Math.floor(q*draws.length)];
  summaries.push({rank,label,span:regions.map(x=>x.join("-")).join(","),bases:positions.length,k,observed,
    median:quant("shuffle",.5),control:quant("matched",.5),control_q05:quant("matched",.05),control_q95:quant("matched",.95)});
}
tsv("identity/interventions",summaries);
tsv("identity/intervention-draws",rows);
