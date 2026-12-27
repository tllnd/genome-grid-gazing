// Run from the repository root. Reads only local Genome Grid assets.
import { createHash } from "node:crypto";
import { execFileSync } from "node:child_process";
import { closeSync, createWriteStream, mkdirSync, openSync, readFileSync, writeFileSync } from "node:fs";
import { pipeline } from "node:stream/promises";
import { createGzip } from "node:zlib";
import { BLOCK } from "../renderer/reference.mjs";
import { DEFAULT_TEMPO, effects } from "../renderer/score.mjs";
import { PATTERN_WINDOW as width } from "../renderer/voice.mjs";
import { union } from "../renderer/annotations.mjs";
import { spectrogram, carriers, echoes } from "./audio.mjs";
import { featureNames, features, permuteBeats, seed, spectrum, stride } from "./features.mjs";

const output = process.argv[2] || "local-data/fourier";
const bundle = process.argv[3];
const zip = "local-data/hg38-self-host.zip", root = "docs/data/hg38";
const reference = JSON.parse(readFileSync(root + "/index.json"));
const annotation = JSON.parse(readFileSync(root + "/annotations/index.json"));
if (reference.id !== "hg38" || annotation.assembly !== reference.id || annotation.id !== "gencode-49-grch38")
  throw new Error("Expected hg38 and GENCODE 49");
const sha = data => createHash("sha256").update(data).digest("hex");
const files = ["gazing/renderer/voice.mjs", "gazing/renderer/score.mjs", "gazing/renderer/reference.mjs", "gazing/renderer/annotations.mjs",
  "gazing/studies/audio.mjs", "gazing/studies/features.mjs", "gazing/studies/scan.mjs",
  root + "/index.json", root + "/annotations/index.json"];
const manifest = { node: process.version, assembly: reference.id, annotation: annotation.id,
  coordinates: "0-based, half-open; center0 is a single base", width, stride, seed,
  audioPower: { file: "audio-power.f32le", bins: width / 2 + 1, order: "windows.tsv.gz, k=0..128, cycles/base=k/256" },
  bpm: DEFAULT_TEMPO, carriers, echoes, effects, sha256: Object.fromEntries(files.map(f => [f, sha(readFileSync(f))])),
  regions: [] };

function unpack(chr, offset) {
  const blocks = Array.from({ length: 4 }, (_, i) => {
    const path = "blocks/" + chr + "/" + (offset + i) + ".dna";
    const raw = bundle ? readFileSync(bundle + "/" + path)
      : execFileSync("unzip", ["-p", zip, "data/hg38/" + path]);
    if (raw.length !== BLOCK / 4) throw new Error("Missing or incomplete packed block");
    return raw;
  });
  const packed = Buffer.concat(blocks);
  const bases = new Uint8Array(packed.length * 4);
  for (let i = 0; i < bases.length; i++)
    bases[i] = (packed[i >> 2] >> (6 - 2 * (i % 4))) & 3;
  return bases;
}

const truth = ["chr\ttask\tstart0\tend0"];
function labels(chr, rows, start, end, task) {
  const mask = new Uint8Array(end - start);
  const intervals = [];
  for (const [a, b, , , cds] of rows) {
    if (a >= end || b <= start) continue;
    if (task === "gene") intervals.push([a, b]);
    else for (let i = 0; i < cds.length; i += 2) intervals.push([cds[i], cds[i + 1]]);
  }
  for (const [a, b] of union(intervals)) {
    if (a >= end || b <= start) continue;
    mask.fill(1, Math.max(0, a - start), Math.min(end, b) - start);
    truth.push([chr, task, a, b].join("\t"));
  }
  return mask;
}

async function* scan(powerFile) {
  const columns = ["audio", "shuffle", "dna"].flatMap(prefix =>
    featureNames.map(name => prefix + "_" + name));
  yield ["split", "chr", "center0", "cds", "gene", ...columns].join("\t") + "\n";
  for (let number = 11; number <= 22; number++) {
    const chr = "chr" + number;
    const split = number <= 16 ? "train" : number <= 18 ? "validation" : "test";
    const c = reference.chromosomes.find(c => c.name === chr);
    const offset = Math.floor(0.7 * c.length / BLOCK);
    const start = offset * BLOCK, end = start + 4 * BLOCK;
    if (end > c.length || c.gaps.some(([a, b]) => a < end && b > start))
      throw new Error("Pilot requires complete gap-free intervals");
    const bases = unpack(chr, offset);
    const raw = readFileSync(root + "/annotations/" + chr + ".json");
    const rows = JSON.parse(raw);
    manifest.regions.push({ chr, split, start, end, baseCodesSHA256: sha(bases), annotationSHA256: sha(raw) });
    const audio = spectrogram(bases);
    const shuffled = permuteBeats(audio, seed + number);
    const dna = Array.from({ length: 4 }, (_, k) => bases.map(b => Number(b === k)));
    const cds = labels(chr, rows, start, end, "cds"), gene = labels(chr, rows, start, end, "gene");
    const count = Math.floor((bases.length - width) / stride) + 1;
    const power = Buffer.alloc(count * manifest.audioPower.bins * 4);
    let byte = 0, text = "";
    for (let i = 0; i + width <= bases.length; i += stride) {
      const j = i + width / 2;
      const sound = spectrum(audio, i);
      for (const p of sound.power) byte = power.writeFloatLE(p, byte);
      const values = [sound, spectrum(shuffled, i), spectrum(dna, i)].flatMap(features);
      text += [split, chr, start + j, cds[j], gene[j], ...values.map(v => v.toPrecision(8))].join("\t") + "\n";
      if (text.length > 65536) { yield text; text = ""; }
    }
    writeFileSync(powerFile, power);
    yield text;
    console.log(split, chr, start, end);
  }
}

mkdirSync(output, { recursive: true });
const powerFile = openSync(output + "/" + manifest.audioPower.file, "w");
try {
  await pipeline(scan(powerFile), createGzip({ level: 3 }), createWriteStream(output + "/windows.tsv.gz"));
} finally {
  closeSync(powerFile);
}
writeFileSync(output + "/truth.tsv", truth.join("\n") + "\n");
writeFileSync(output + "/manifest.json", JSON.stringify(manifest, null, 2) + "\n");
