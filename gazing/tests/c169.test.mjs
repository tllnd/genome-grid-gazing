import assert from "node:assert/strict";
import test from "node:test";
import { BASES } from "../renderer/reference.mjs";
import { sequenceSpectrum } from "../renderer/voice.mjs";
import { spectrogram } from "../studies/audio.mjs";
import { spectrum } from "../studies/features.mjs";
import { analyzer, indicators, peak } from "../studies/c169/spectrum.mjs";
import { words } from "../studies/c169/tracks.mjs";
import { reverse, byPairs, extend } from "../studies/c169/audit.mjs";
import { align } from "../studies/c169/followup.mjs";

const encode=s=>Uint8Array.from(s,c=>BASES.indexOf(c));
const seq=encode(("TGGTATAGATTGCTCAA" + "ATTCACGGAATCGACCA").repeat(140));
test("packed transforms agree with all inspector bins at every scan scale",()=>{
  for(const n of [256,1024,4096]) {
    const f=analyzer(n);
    const observed=f(indicators(seq),32).power;
    const expected=sequenceSpectrum(seq.subarray(32,32+n)).power;
    assert.ok(observed.every((v,k)=>Math.abs(v-expected[k])<1e-12));
    assert.ok(f(indicators(new Uint8Array(n))).power.every(v=>v===0));
  }
  const tracks=spectrogram(seq);
  const a=analyzer(256)(tracks,96),b=spectrum(tracks,96);
  assert.deepEqual(a.means,b.means);
  assert.ok(a.power.every((v,k)=>Math.abs(v-b.power[k])<1e-12));
});
test("spectral peak distinguishes triplet and seven-base rhythms",()=>{
  for(const word of ["ATG","TTTAGGG"]) {
    const p=peak(analyzer(256)(spectrogram(encode(word.repeat(100)))).power);
    assert.equal(p.bin,Math.round(256/word.length));
  }
});
test("25-mer keys preserve strand symmetry and skip ambiguities",()=>{
  const s=seq.slice(0,57);
  s[26]=4;
  const keys=x=>{ const v=[];words(x,(key,i)=>v.push([key,i]));return v; };
  const rc=s.slice().reverse().map(x=>x===4?4:x^2);
  const f=keys(s);
  assert.deepEqual(f,keys(rc).reverse().map(([k,i])=>[k,s.length-i-25]));
  assert.deepEqual(f.map(x=>x[1]),[0,1,27,28,29,30,31,32]);
  assert.equal(new Set(f.map(x=>x[0])).size,8);
});
test("pair shuffles preserve every directed transition",()=>{
  let state=1;
  const rng=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/2**32);
  const hist=x=>Array.from(x.slice(1),(b,i)=>4*x[i]+b).sort();
  const y=byPairs(seq,rng);
  assert.notDeepEqual(y,seq);
  assert.deepEqual(hist(seq),hist(y));
});
test("both aligners recover reverse blocks, local offsets and mismatch counts",()=>{
  const x=seq.slice(0,90),y=reverse(x);
  y[12]^=1;
  const r=extend(x,y,33,56,-1);
  assert.deepEqual(r,{a0:0,a1:90,b0:0,b1:90,strand:"-",length:90,matches:89});
  const a=align(x,Uint8Array.from([3,3,...reverse(y),1,1]));
  assert.deepEqual([a.startX,a.endX,a.startY,a.endY,a.matches,a.columns],[0,90,2,92,89,90]);
  const b=align(x,Uint8Array.from([...x.slice(0,30),1,...x.slice(30)]));
  assert.equal(b.matches,90);
  assert.equal(b.columns,91);
});
