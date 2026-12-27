import { impulse, project } from '../audio.mjs';

// Dimensions are phase, base, elapsed bases, carrier real/imaginary pairs.
export function bank(options = {}) {
  const rows = Array.from({length: 4}, (_, p) =>
    Array.from('TCAG', b => project(impulse(b, p, options))));
  const depth = Math.max(...rows.flat().map(r => r.length));
  for (const note of rows.flat()) while (note.length < depth) note.push(new Float64Array(8));
  return rows;
}
export function profile(rows) {
  const power = Array(rows[0][0].length).fill(0);
  for (const note of rows.flat()) note.forEach((v, j) => {
    for (const u of v) power[j] += u*u;
  });
  return power.map(x => Math.sqrt(x/power[0]));
}
function scaled(rows, ratios) {
  const original = profile(rows);
  return rows.map(notes => notes.map(note => note.map((v, j) =>
    v.map(x => x*(ratios[j] ?? original[j])/original[j]))));
}
export function ramp(rows, target, fixedEnergy=false) {
  const old = profile(rows), r = old.slice();
  for (let age=2; age<=4; age++) r[age] = old[1]*(target/old[1])**((age-1)/3);
  if (fixedEnergy) {
    const energy = x => x.slice(1,5).reduce((s,v) => s+v*v,0);
    const gain = Math.sqrt(energy(old)/energy(r));
    for (let i=1; i<=4; i++) r[i]*=gain;
  }
  return scaled(rows, r);
}
function turn(rows, degrees) {
  const t = degrees*Math.PI/180, a = Math.cos(t), b = Math.sin(t);
  return rows.map(notes => notes.map(note => note.map((v,j) => j===0 ? v :
    v.map((x,k) => x*a+v[k^1]*b*(k%2 ? 1 : -1)))));
}
function tap(rows, lag, signedGain) {
  // Superpose a short copy of the current response only at the specified lag.
  return rows.map(notes => notes.map(note => {
    const out = note.slice();
    while (out.length<=lag) out.push(new Float64Array(8));
    out[lag]=note[0].map((x,k) => out[lag][k]+x*signedGain);
    return out;
  }));
}
export function* variants(original) {
  yield ['original','baseline',original];
  yield ['dry','baseline',bank({feedback:0})];
  for (const n of [0,1,2,3,4]) {
    yield ['last_'+n,'history',original.map(notes=>notes.map(row=>row.slice(0,n+1)))];
  }
  for (const pct of [0.25,0.5,1,2,3,5,8,12,20]) {
    yield ['slope_'+pct,'slope',ramp(original,pct/100)];
    yield ['fourth_'+pct,'isolated',scaled(original,{4:pct/100})];
    yield ['energy_'+pct,'energy',ramp(original,pct/100,true)];
  }
  for (const pct of [10,20,35,45,55,65,75,85]) {
    yield ['feedback_'+pct,'feedback',bank({feedback:pct/100})];
  }
  for (const ms of [125,250,350,373,374,374.5,375.5,376,377,400,500,625,750,1000]) {
    yield ['delay_'+ms,'delay',bank({delaySeconds:ms/1000})];
  }
  for (const degrees of [-135,-90,-45,45,90,135,180]) {
    yield ['phase_'+degrees,'phase',turn(original,degrees)];
  }
  for (const lag of [1,2,3,4,10,11,19,21,22,23,24,44]) {
    for (const gain of [.1,-.1]) yield [(gain>0?'add_':'subtract_')+lag,'tap',tap(original,lag,gain)];
  }
}

// Compute only requested positions. Each impulse uses the source base's absolute beat.
// Keep original phase at contig boundaries. Do not pad with fictitious nucleotides.
export function renderer(rows) {
  const depth=rows[0][0].length;
  return function render(seq,start=0,n=seq.length-start,origin=0) {
    const y=Array.from({length:4},()=>new Float64Array(n));
    for (let i=0; i<n; i++) {
      const p=start+i;
      let a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0;
      for (let age=0; age<depth && age<=p; age++) {
        const q=p-age, u=rows[(origin+q)&3][seq[q]][age];
        a+=u[0];b+=u[1];c+=u[2];d+=u[3];e+=u[4];f+=u[5];g+=u[6];h+=u[7];
      }
      y[0][i]=Math.sqrt(a*a+b*b);y[1][i]=Math.sqrt(c*c+d*d);
      y[2][i]=Math.sqrt(e*e+f*f);y[3][i]=Math.sqrt(g*g+h*h);
    }
    return y;
  };
}
