import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { features, featureNames } from "../features.mjs";

// Reusable workspace per scale. Pack two real tracks into each complex FFT.
// Summing powers at +k and -k cancels cross terms and recovers the sum
// of the two one-sided real spectra. See the inspector parity test.
export function analyzer(n) {
  assert.ok(n>=16 && !(n & (n-1)));
  const re=new Float64Array(n), im=new Float64Array(n), p=new Float64Array(n/2+1);
  const make=f=>Float64Array.from({length:n},(_,i)=>f(i));
  const window=make(i=>0.5-0.5*Math.cos(2*Math.PI*i/(n-1)));
  const cos=make(i=>Math.cos(-2*Math.PI*i/n)), sin=make(i=>Math.sin(-2*Math.PI*i/n));
  const rev=new Uint32Array(n);
  for(let i=1;i<n;i++) rev[i]=(rev[i>>1]>>1) | ((i&1)*(n>>1));
  return (tracks,start=0)=>{
    const means=[];
    p.fill(0);
    for(let channel=0;channel<4;channel+=2) {
      const x=tracks[channel],y=tracks[channel+1];
      let a=0,b=0;
      for(let i=start;i<start+n;i++) { a+=x[i]; b+=y[i]; }
      a/=n; b/=n;
      means.push(a,b);
      for(let i=0;i<n;i++) {
        re[rev[i]]=(x[start+i]-a)*window[i];
        im[rev[i]]=(y[start+i]-b)*window[i];
      }
      for(let step=1;step<n;step*=2) {
        const stride=n/(2*step);
        for(let base=0;base<n;base+=2*step) {
          for(let i=base,k=0;i<base+step;i++,k+=stride) {
            const j=i+step,u=re[j]*cos[k]-im[j]*sin[k],v=re[j]*sin[k]+im[j]*cos[k];
            re[j]=re[i]-u; im[j]=im[i]-v; re[i]+=u; im[i]+=v;
          }
        }
      }
      for(let k=0;k<n;k++) p[Math.min(k,n-k)]+=re[k]*re[k]+im[k]*im[k];
    }
    let total=0;
    for(let k=0;k<p.length;k++) total+=p[k];
    if(total) for(let k=0;k<p.length;k++) p[k]/=total;
    return {means,power:p}; // owned by this workspace until the next call
  };
}
export function peak(power) {
  // Include at least four cycles. Keep Nyquist as a possible dominant bin.
  let share=0,bin=0;
  for(let k=4;k<power.length-1;k++) {
    const s=power[k-1]+power[k]+power[k+1];
    if(s>share) {
      share=s;
      bin=power[k-1]>power[k] ? k-1 : k;
      if(power[k+1]>power[bin]) bin=k+1;
    }
  }
  return {share,bin};
}
export const indicators=bases=>[0,1,2,3].map(c=>bases.map(x=>+(x===c)));
const betas={};
for(const line of readFileSync(new URL("frozen.tsv",import.meta.url),"utf8").trim().split("\n").slice(1)) {
  const [,model,term,value]=line.split("\t");
  const index=term==="intercept" ? -1 : featureNames.indexOf(term.split("_")[1]);
  assert.ok(index>=0 || term==="intercept");
  (betas[model]??=[]).push([index,+value]);
}
export function predict(model,f) {
  let eta=0;
  for(const [index,beta] of betas[model]) eta+=beta*(index<0 ? 1 : f[index]);
  return 1/(1+Math.exp(-eta));
}
export const frozenFeatures=s=>features(s).map(x=>+x.toPrecision(8));
