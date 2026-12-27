import { fftPower, PATTERN_WINDOW as width, shuffledCopy } from "../renderer/voice.mjs";

export const stride = 32;
export const seed = 84931;
export const featureNames = ["mean1", "mean2", "mean3", "third", "fourth", "half",
  "peak", "entropy", ...Array.from({ length: 7 }, (_, i) => "band" + i)];
const hann = Float64Array.from({ length: width }, (_, i) =>
  0.5 - 0.5 * Math.cos(2 * Math.PI * i / (width - 1)));

// Exactly the inspector's power calculation for known one-hot inputs.
// The audio branch receives only measured carrier magnitudes.
export function spectrum(tracks, start) {
  const means = [], power = new Float64Array(width / 2 + 1);
  const samples = new Float64Array(width);
  for (const track of tracks) {
    let mean = 0;
    for (let i = 0; i < width; i++) mean += track[start + i];
    mean /= width;
    means.push(mean);
    for (let i = 0; i < width; i++) samples[i] = (track[start + i] - mean) * hann[i];
    const p = fftPower(samples);
    for (let k = 0; k < power.length; k++) power[k] += p[k];
  }
  const total = power.reduce((a, b) => a + b, 0);
  if (total) for (let k = 0; k < power.length; k++) power[k] /= total;
  return { means, power };
}

export function features({ means, power }) {
  const scale = means.reduce((a, b) => a + b, 0) || 1;
  const bands = Array(7).fill(0);
  let peak = 0, entropy = 0;
  for (let k = 0; k < power.length; k++) {
    const p = power[k];
    if (p > 0) entropy -= p * Math.log(p);
    peak = Math.max(peak, p);
    if (k < 112 && k !== 64 && k !== 85 && k !== 86) bands[k >> 4] += p;
  }
  const strength = p => Math.log1p(128 * p);
  return [...means.slice(0, 3).map(m => m / scale), strength(power[85] + power[86]),
    strength(power[64]), strength(power[128]), strength(peak), entropy, ...bands];
}

// Jointly permute all carrier magnitudes once within each stride. Every
// overlapping window retains its exact multiset of measured beats.
export function permuteBeats(tracks, initialSeed) {
  let state = initialSeed;
  const random = () => ((state = (Math.imul(state, 1664525) + 1013904223) >>> 0) / 2 ** 32);
  const result = tracks.map(t => new Float64Array(t.length));
  const order = Array.from({ length: stride }, (_, i) => i);
  for (let i = 0; i < tracks[0].length; i += stride) {
    const indices = shuffledCopy(order.slice(0, tracks[0].length - i), random);
    for (let k = 0; k < tracks.length; k++)
      for (let j = 0; j < indices.length; j++) result[k][i + j] = tracks[k][i + indices[j]];
  }
  return result;
}
