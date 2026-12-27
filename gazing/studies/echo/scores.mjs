import { analyzer,indicators } from '../c169/spectrum.mjs';
export {indicators};

export const N=256;
const fft=analyzer(N);
export function power(tracks) {
  const p=fft(tracks).power;
  return p[11]+p[12]+Math.max(p[10],p[13]);
}
const vec = f => Float64Array.from({length:N},(_,j)=>f(j));
const hann = vec(i => 0.5-0.5*Math.cos(2*Math.PI*i/(N-1)));
const norm2 = a => {let s=0;for(let i=0;i<a.length;i++)s+=a[i]*a[i];return s;};
const dot = (x,y) => {let s=0;for(let j=0;j<N;j++)s+=x[j]*y[j];return s;};
export const cosine = k => vec(j => Math.sqrt(2/N)*Math.cos(Math.PI*k*(j+.5)/N));
export function walsh(k) {
  // Bit-reversed Gray order has exactly k sign changes.
  const gray=k^(k>>1);
  let mask=0;
  for(let j=0;j<8;j++)mask=(mask<<1)|((gray>>j)&1);
  return vec(j=>{
    let sign=1;
    for(let a=j&mask;a;a&=a-1) sign=-sign;
    return sign/Math.sqrt(N);
  });
}
const range=(length,fn)=>Array.from({length},(_,j)=>fn(j));
const paths=range(8,j=>cosine(19+j)), hadamard=range(8,j=>walsh(19+j));
// Six real coefficients per candidate, centered on modes 21.5 or 23.5.
// The three DFT frequencies likewise use six real degrees of freedom.
function bestSix(rows,tracks,energy){
  const q=rows.map(u=>tracks.reduce((s,t)=>s+dot(t,u)**2,0));
  return (q[2]+q[3]+q[4]+q[5]+Math.max(q[0]+q[1],q[6]+q[7]))/energy;
}
function atoms(period,w) {
  return [Math.cos,Math.sin].map(fn=>vec(j=>fn(2*Math.PI*j/period)*w[j]));
}
const exact=range(13,j=>atoms(21+j*.25,vec(()=>1)));
const local=[64,128,192].map(x => {
  const w=vec(j=>Math.exp(-.5*((j-x)/33)**2));
  return {w,bases:[21,22,23,24].map(period=>atoms(period,w))};
});
function projection(t,basis){
  let v=0;
  for (const row of t) for (const u of basis) v+=dot(row,u)**2;
  return v;
}
// Graph edges (i,i+lag) yield disconnected paths. The zero-eigenspace projector
// averages each residue class. The signal is centered before this calculation.
export function fold(t,lag){
  let part=0,total=0;
  for(const row of t){
    total+=norm2(row);
    for(let j=0;j<lag;j++){
      let s=0,n=0;
      for(let k=j;k<row.length;k+=lag){s+=row[k];n++;}
      part+=s*s/n;
    }
  }
  return total?part/total:0;
}
export function alternatives(tracks) {
  const centered=tracks.map(t=>{
    const mu=t.reduce((a,b)=>a+b,0)/N;
    return vec(j=>t[j]-mu);
  });
  const tapered=centered.map(t=>vec(j=>t[j]*hann[j]));
  const energy=tapered.reduce((s,v)=>s+norm2(v),0)||1;
  const out={
    path:bestSix(paths,tapered,energy),
    walsh:bestSix(hadamard,tapered,energy),
    fine:2*Math.max(...exact.map(b=>projection(tapered,b)))/(N*energy),
    local:0
  };
  for (const {w,bases} of local) {
    const localNorm=centered.reduce((s,t)=>s+norm2(vec(j=>t[j]*w[j])),0)||1;
    out.local+=2*Math.max(...bases.map(b=>projection(centered,b)))/(3*N*localNorm);
  }
  for (const lag of [19,20,21,22,23,24,25,44]) out['graph_'+lag]=fold(centered,lag);
  return out;
}
export function identity(seq,lag){
  let same=0;
  for(let j=lag;j<seq.length;j++)same+=+(seq[j]===seq[j-lag]);
  return same/(seq.length-lag);
}
