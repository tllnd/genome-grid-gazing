// A fixed-tempo linear synthesizer. Cache each note's complex contribution
// to each beat of the spectrogram, then superpose BEFORE taking magnitudes.
import { BASES } from "../renderer/reference.mjs";
import { beatSeconds, effects, notes, scoreTones } from "../renderer/score.mjs";

export const echoes = 10;
const rate = effects.sampleRate, beat = beatSeconds() * rate;
export const carriers = Array.from(BASES.slice(0, 4), b => notes[b][0]);

// Stereo fold-down of a single attack, including its pad, harmonic and tail.
// The feedback loop precedes the wet stereo pan. No export end fade.
export function impulse(base, phase, {
  delaySeconds = effects.delay, feedback = effects.feedback, maxEchoes = echoes
} = {}) {
  const delay = Math.round(delaySeconds * rate);
  if (!Number.isSafeInteger(delay) || delay < 0 || !Number.isFinite(feedback) || Math.abs(feedback) > 1 ||
      !Number.isSafeInteger(maxEchoes) || maxEchoes < 0)
    throw new RangeError("Invalid echo settings");
  const voices = [];
  scoreTones(base, phase, 0, (_, f, level, attack, decay, pan) =>
    voices.push({ f, level, attack, decay, pan }));
  const duration = Math.max(0, ...voices.map(v => v.decay + effects.release));
  const dry = new Float64Array(Math.ceil(duration * rate)), wet = dry.slice();
  const angle = effects.pan * Math.PI / 2;
  for (const { f, level, attack, decay, pan } of voices) {
    const left = Math.cos((pan + 1) * Math.PI / 4);
    const right = Math.sin((pan + 1) * Math.PI / 4);
    const echoSum = right + left * (Math.cos(angle) + Math.sin(angle));
    for (let i = 0; i < (decay + effects.release) * rate; i++) {
      const t = i / rate;
      const env = t < attack ? level * t / attack
        : t < decay ? level * (effects.floor / level) ** ((t - attack) / (decay - attack))
        : effects.floor * (1 - (t - decay) / effects.release);
      const wave = 0.5 * effects.gain * env * Math.sin(2 * Math.PI * f * t);
      dry[i] += (left + right) * wave;
      wet[i] += echoSum * wave;
    }
  }
  const out = new Float64Array(beat * Math.ceil((dry.length + maxEchoes * delay) / beat));
  out.set(dry);
  for (let k = 1; k <= maxEchoes; k++) {
    const gain = feedback ** k;
    for (let i = 0; i < wet.length; i++) out[i + k * delay] += gain * wet[i];
  }
  return out;
}

// Four complex Fourier coefficients per beat, at the actual (off-bin)
// carrier frequencies. Hann taper reduces leakage from nearby notes.
const basis = carriers.flatMap(f => [Math.cos, Math.sin].map((trig, part) =>
  Float64Array.from({ length: beat }, (_, i) =>
    (1 - 2 * part) * trig(2 * Math.PI * f * i / rate) * (1 - Math.cos(2 * Math.PI * i / beat)) / beat)));
export function project(wave) {
  if (wave.length % beat) throw new Error("Expected whole beats of audio");
  return Array.from({ length: wave.length / beat }, (_, b) =>
    Float64Array.from(basis, weights => {
      let sum = 0;
      for (let i = 0; i < beat; i++) sum += weights[i] * wave[b * beat + i];
      return sum;
    }));
}

let bank;
export function spectrogram(bases) {
  bank ??= Array.from({ length: 4 }, (_, phase) =>
    Array.from(BASES.slice(0, 4), base => project(impulse(base, phase))));
  const tracks = carriers.map(() => new Float64Array(bases.length));
  const sum = new Float64Array(8);
  const depth = Math.max(...bank.flat().map(note => note.length));
  for (let i = 0; i < bases.length; i++) {
    sum.fill(0);
    for (let age = 0; age < depth && age <= i; age++) {
      const j = i - age, z = bank[j % 4][bases[j]]?.[age];
      if (z) for (let k = 0; k < 8; k++) sum[k] += z[k];
    }
    for (let k = 0; k < 4; k++) {
      const re = sum[2 * k], im = sum[2 * k + 1];
      tracks[k][i] = Math.sqrt(re * re + im * im);
    }
  }
  return tracks;
}
