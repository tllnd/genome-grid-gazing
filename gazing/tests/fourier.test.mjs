import assert from "node:assert/strict";
import test from "node:test";
import { BASES } from "../renderer/reference.mjs";
import { beatSeconds, effects } from "../renderer/score.mjs";
import { sequenceSpectrum } from "../renderer/voice.mjs";
import { impulse, project, spectrogram } from "../studies/audio.mjs";
import { features, permuteBeats, seed, spectrum, stride } from "../studies/features.mjs";

const encode = text => Uint8Array.from(text, b => BASES.indexOf(b));

test("cached complex projections agree with Fourier analysis of mixed PCM including tails and rests", () => {
  const text = "ATGCNCTGANCGTANNNNNNTGC";
  const beat = beatSeconds() * effects.sampleRate;
  const wav = new Float64Array(text.length * beat);
  for (let i = 0; i < text.length; i++) {
    if (text[i] === "N") continue;
    const samples = impulse(text[i], i % 4);
    const size = Math.min(samples.length, wav.length - i * beat);
    for (let j = 0; j < size; j++) wav[i * beat + j] += samples[j];
  }
  const slow = project(wav), fast = spectrogram(encode(text));
  for (let i = 0; i < text.length; i++) {
    const values = fast.map(track => track[i]);
    if (text[i] !== "N") assert.equal(BASES[values.indexOf(Math.max(...values))], text[i]);
    for (let k = 0; k < 4; k++)
      assert.ok(Math.abs(values[k] - Math.hypot(slow[i][2*k], slow[i][2*k+1])) < 1e-12);
  }
});

test("headless direct-DNA comparator agrees with every inspector power bin", () => {
  const bases = encode(("TGTCAGCGAT"+"CGACAAAAAA").repeat(13)).slice(0, 256);
  const tracks = Array.from({ length: 4 }, (_, k) => bases.map(b => Number(b === k)));
  const { power } = spectrum(tracks, 0);
  const expected = sequenceSpectrum(bases).power;
  assert.ok(power.every((p, k) => Math.abs(p - expected[k]) < 1e-12));
});

test("shuffling preserves the joint measurements in every window but disrupts the triplet peak", () => {
  const audio = spectrogram(encode("AGC".repeat(130)));
  const shuffled = permuteBeats(audio, seed);
  assert.deepEqual(shuffled, permuteBeats(audio, seed));
  for (let i = 0; i <= audio[0].length - 256; i += stride) {
    const rows = tracks => Array.from({ length: 256 }, (_, j) => tracks.map(t => t[i+j]).join(",")).sort();
    assert.deepEqual(rows(audio), rows(shuffled));
    assert.ok(features(spectrum(audio, i))[3] > features(spectrum(shuffled, i))[3]);
  }
});
