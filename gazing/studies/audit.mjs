// Retrospective diagnostics on the original frozen pilot. No refitting.
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { BLOCK } from "../renderer/reference.mjs";
import { shuffledCopy } from "../renderer/voice.mjs";
import { spectrogram } from "./audio.mjs";
import { featureNames, features, spectrum } from "./features.mjs";

const run = process.argv[2] || "local-data/fourier", bundle = process.argv[3];
const out = run + "/audit";
const read = file => readFileSync(run + "/" + file, "utf8");
const manifest = JSON.parse(read("manifest.json"));
const sha = data => createHash("sha256").update(data).digest("hex");
assert.equal(manifest.width, 256);
function table(file) {
  const [head, ...lines] = read(file).trim().split("\n").map(row => row.split("\t"));
  return lines.map(fields => Object.fromEntries(head.map((k, i) => [k, fields[i]])));
}
function save(name, rows) {
  const keys = Object.keys(rows[0]);
  const tsv = [keys.join("\t"), ...rows.map(r => keys.map(k => r[k]).join("\t"))];
  writeFileSync(out + "/" + name + ".tsv", tsv.join("\n") + "\n");
}
const peaks = table("peaks.tsv");
const beta = Object.fromEntries(table("coefficients.tsv")
  .filter(row => row.task === "cds" && row.model === "audio").map(row => [row.term, +row.estimate]));
const regions = new Map();
for (const r of manifest.regions.filter(r => r.split === "test")) {
  const raw = readFileSync("docs/data/hg38/annotations/" + r.chr + ".json");
  assert.equal(sha(raw), r.annotationSHA256);
  const bases = new Uint8Array(r.end-r.start);
  for (let i = r.start; i < r.end; i += BLOCK) {
    const path = "blocks/" + r.chr + "/" + (i/BLOCK) + ".dna";
    const block = bundle ? readFileSync(bundle + "/" + path)
      : execFileSync("unzip", ["-p", "local-data/hg38-self-host.zip", "data/hg38/" + path]);
    for (let j = 0; j < BLOCK; j++)
      bases[i-r.start+j] = (block[j >> 2] >> (6-2*(j % 4))) & 3;
  }
  assert.equal(sha(bases), r.baseCodesSHA256);
  regions.set(r.chr, { ...r, bases, genes: JSON.parse(raw) });
}

// Overlap the union of all 256-base windows in each positive run, not just its apex.
const audit = peaks.map((p, i) => {
  const { genes, start, bases } = regions.get(p.chr);
  const a = +p.first_center0-128, b = +p.last_center0+128, peak = +p.peak0;
  const spans = genes.filter(([lo,hi]) => lo<b && hi>a);
  const touchesCDS = spans.some(([, , , , cds]) =>
    cds.some((lo,j) => j%2===0 && lo<b && cds[j+1]>a));
  const win = bases.subarray(peak-128-start,peak+128-start);
  assert.equal(win.length,256);
  const gc = win.filter(x => x===1 || x===3).length/256;
  const gap = Math.min(...genes.map(([lo,hi]) => Math.max(0,lo-b,a-hi)));
  return { rank:i+1, chr:p.chr, peak0:peak, score:+p.audio, start0:a, end0:b,
    cds_centers:+p.cds_centers, touchesCDS:+touchesCDS, touchesGene:+(spans.length>0),
    geneSpanGap_bp:gap, genes:spans.map(r => r[3]).join(","), gc };
});
assert.ok(audit.every((p,i) => (!i || p.score<=audit[i-1].score) && (!p.cds_centers || p.touchesCDS)));
mkdirSync(out,{recursive:true});
save("overlaps",audit);
for (const n of [100,audit.length]) {
  const rows = audit.slice(0,n);
  console.log(n,"runs,",rows.filter(p => !p.touchesCDS).length,"off CDS,",
    rows.filter(p => !p.touchesGene).length,"outside gene spans,",
    rows.filter(p => p.geneSpanGap_bp>=1000).length,"at least 1 kb from gene spans");
}

const draws = 1000, seed = 42371;
let state = seed;
const random = () => ((state = (Math.imul(state,1664525)+1013904223)>>>0)/2**32);
function byPhase(s) {
  const x = s.slice();
  for (let frame=0; frame<3; frame++) {
    const bucket = shuffledCopy(s.filter((_,i) => i%3===frame),random);
    for (let i=frame; i<s.length; i+=3) x[i] = bucket[(i-frame)/3];
  }
  return x;
}
// Permute the outgoing transitions of each base. Reject a traversal that
// stops early, so each accepted ordering uses every original pair once.
function byPairs(s) {
  const edges = [[],[],[],[]];
  for (let j=1;j<s.length;j++) edges[s[j-1]].push(s[j]);
  for (let attempt=0;attempt<10000;attempt++) {
    const links = edges.map(a => shuffledCopy(a,random));
    const x = [s[0]];
    while (links[x.at(-1)].length) x.push(links[x.at(-1)].pop());
    if (x.length===s.length) return Uint8Array.from(x);
  }
  throw new Error("No complete dinucleotide shuffle");
}
function histogram(s,mode) {
  const counts = Array(16).fill(0);
  for (let j=0;j<s.length;j++) {
    if (mode==="pairs" && j===0) continue;
    const group = mode==="pairs" ? s[j-1] : mode==="phase" ? j%3 : 0;
    counts[4*group+s[j]]++;
  }
  return counts;
}
const selected = new Set([...regions.keys()].map(chr => audit.find(p => p.chr===chr)));
for (const p of audit.filter(p => !p.touchesCDS).slice(0,5)) selected.add(p);
selected.add(audit.find(p => !p.touchesGene));
const results = [], samples = [];
for (const p of selected) {
  const { bases, start } = regions.get(p.chr);
  const j = p.peak0-128-start;
  // 16 unchanged preceding beats cover the tail and preserve the pad clock.
  const lead = Math.min(16,j);
  assert.equal(lead%4,0);
  const clip = bases.slice(j-lead,j+256), original = clip.slice(lead);
  function score(s) {
    clip.set(s,lead);
    const v = features(spectrum(spectrogram(clip),lead));
    const logit = v.reduce((acc,x,i) => acc+beta["audio_"+featureNames[i]]*Number(x.toPrecision(8)),beta.intercept);
    return 1/(1+Math.exp(-logit));
  }
  assert.ok(Math.abs(score(original)-p.score)<1e-10);
  for (const [mode,permute] of Object.entries({bases:s => shuffledCopy(s,random),pairs:byPairs,phase:byPhase})) {
    const expected = histogram(original,mode);
    const scores = Array.from({length:draws},(_,i) => {
      const s = permute(original);
      assert.deepEqual(histogram(s,mode),expected);
      const value = score(s);
      samples.push({rank:p.rank,mode,draw:i+1,score:value});
      return value;
    }).sort((a,b) => a-b);
    const median = (scores[draws/2-1]+scores[draws/2])/2;
    results.push({rank:p.rank,chr:p.chr,peak0:p.peak0,original:p.score,mode,seed,draws,
      q05:scores[49],median,q95:scores[949],at_least_original:scores.filter(x => x>=p.score).length});
  }
}
save("controls",results);
save("draws",samples);
