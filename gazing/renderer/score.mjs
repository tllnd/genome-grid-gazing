import { BASES, libraryEntries, referencePreview, sequence } from "./reference.mjs";

// Gene Arukah's nucleotide mapping and pad harmonics, adapted under MIT.
// Copyright (c) 2026 Md. Ismiel Hossen Abir / Kore Amitz. See ../model/Gene-Arukah-LICENSE.txt.
export const notes = {
  A: [261.63, "C4"], T: [329.63, "E4"], G: [392, "G4"], C: [440, "A4"],
};
export const DEFAULT_TEMPO = 120;
export const WARP_TEMPO = 360;
export const beatSeconds = (bpm = DEFAULT_TEMPO) => 60 / bpm;
// Shared by Web Audio and the offline Fourier experiment.
export const effects = {
  gain: 0.7, delay: beatSeconds() * 0.75, feedback: 0.28, pan: 0.55,
  floor: 0.0001, release: 0.02, sampleRate: 48000,
};

export function scoreTones(base, step, time, tone) {
  const note = notes[base];
  if (!note) return;
  const [f] = note;
  const position = [-0.45, -0.15, 0.15, 0.45][step % 4];
  tone(time, f, 0.18, 0.024, 0.86, position);
  tone(time, f * 2, 0.045, 0.012, 0.45, -position);
  if (step % 4 === 0) {
    for (const [ratio, volume] of [[1, 0.16], [1.5, 0.07], [2, 0.04]])
      tone(time, f * ratio / 4, volume, 0.28, 2.2, -position);
  }
}

export async function scoreBase(id, ref, state, step, signal) {
  signal.throwIfAborted();
  const focus = state?.chr ? state : state?.camera.approach;
  if (!ref || !focus) {
    const bases = await referencePreview(id);
    const index = step % bases.length;
    const entry = libraryEntries.get(id);
    return { base: bases[index], chr: entry.chromosomes[0], pos: entry.previewStart + index };
  }
  const chr = ref.chromosomes.find((c) => c.name === focus.chr);
  const range = state.selection;
  const inRange = range && range[0] <= focus.pos && focus.pos < range[1];
  const start = inRange ? range[0] : Math.floor(focus.pos);
  const end = inRange ? range[1] : chr.length;
  const pos = start + step % (end - start);
  const base = chr.posterBases
    ? chr.posterBases[pos]
    : (await sequence(ref, chr, pos, pos + 1, signal))[0];
  return { base: BASES[base], chr: chr.name, pos };
}

// The same envelopes, stereo delay and note clock drive both audio contexts.
function instrument(ctx, endTime) {
  const master = ctx.createGain();
  master.gain.value = effects.gain;
  if (endTime) {
    master.gain.setValueAtTime(effects.gain, Math.max(0, endTime - 0.12));
    master.gain.linearRampToValueAtTime(0, endTime);
  }
  master.connect(ctx.destination);
  const echo = ctx.createDelay();
  echo.delayTime.value = effects.delay;
  const feedback = ctx.createGain();
  feedback.gain.value = effects.feedback;
  const pan = ctx.createStereoPanner();
  pan.pan.value = effects.pan;
  echo.connect(feedback).connect(echo);
  feedback.connect(pan).connect(master);

  function tone(time, freq, level, attack, decay, position) {
    const osc = ctx.createOscillator();
    osc.frequency.value = freq;
    const env = ctx.createGain();
    env.gain.setValueAtTime(0, time);
    env.gain.linearRampToValueAtTime(level, time + attack);
    env.gain.exponentialRampToValueAtTime(effects.floor, time + decay);
    env.gain.linearRampToValueAtTime(0, time + decay + effects.release);
    const stereo = ctx.createStereoPanner();
    stereo.pan.value = position;
    osc.connect(env).connect(stereo);
    stereo.connect(master);
    stereo.connect(echo);
    osc.onended = () => { osc.disconnect(); env.disconnect(); stereo.disconnect(); };
    osc.start(time);
    osc.stop(time + decay + effects.release);
  }

  return (base, step, time) => scoreTones(base, step, time, tone);
}

export function playScore(readBase, showNote, onError, { bpm = DEFAULT_TEMPO, onContext } = {}) {
  const ctx = new AudioContext();
  const play = instrument(ctx);
  onContext?.(ctx);
  let timer, lastTime, start, pending, active = false, stopped = false, step = 0;
  function schedule() {
    clearTimeout(timer);
    if (!active || pending || stopped) return;
    const time = lastTime === undefined ? ctx.currentTime : lastTime + beatSeconds(bpm);
    timer = setTimeout(() => tick().catch(failed), Math.max(0, time - ctx.currentTime - 0.035) * 1000);
  }
  async function tick() {
    const request = new AbortController();
    const target = lastTime === undefined ? ctx.currentTime : lastTime + beatSeconds(bpm);
    pending = request;
    try {
      const note = await readBase(step, Math.max(0, target - start), request.signal);
      if (request.signal.aborted) return;
      lastTime = Math.max(target, ctx.currentTime + 0.006);
      play(note.base, step++, lastTime);
      showNote(note);
    } catch (error) {
      if (!request.signal.aborted) failed(error);
    } finally {
      if (pending === request) {
        pending = null;
        schedule();
      }
    }
  }
  async function run() {
    await ctx.resume();
    start = ctx.currentTime;
    active = true;
    schedule();
  }
  function failed(error) {
    if (!stopped) onError(error);
  }
  run().catch(failed);
  return {
    setTempo(next) {
      if (bpm === next) return;
      bpm = next;
      pending?.abort();
      pending = null;
      schedule();
    },
    stop() {
      stopped = true;
      pending?.abort();
      clearTimeout(timer);
      void ctx.close();
    },
  };
}

export async function renderScore(seconds, readBase, signal, bpm = DEFAULT_TEMPO) {
  const beat = beatSeconds(bpm);
  const sampleRate = effects.sampleRate;
  const ctx = new OfflineAudioContext(2, Math.round(seconds * sampleRate), sampleRate);
  const play = instrument(ctx, seconds);
  for (let step = 0; step * beat < seconds; step++) {
    signal.throwIfAborted();
    const time = step * beat;
    const note = await readBase(step, time, signal);
    play(note.base, step, time);
  }
  signal.throwIfAborted();
  const buffer = await ctx.startRendering();
  signal.throwIfAborted();
  return buffer;
}
