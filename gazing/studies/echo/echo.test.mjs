import test from 'node:test';
import assert from 'node:assert/strict';
import { bank,profile,ramp,renderer } from './kernels.mjs';
import { cosine,walsh,fold,power,indicators } from './scores.mjs';
import { graph,specific22 } from './graph.mjs';
import { spectrogram,impulse } from '../audio.mjs';
const near=(a,b,tol=1e-11)=>assert(Math.abs(a-b)<tol,String(a)+' vs '+String(b));
const src=Uint8Array.from({length:600},(_,i)=>Math.floor(100*Math.cos(i*1.73))&3);
const original=bank();
test('identical to the original synth with left context, at each phase',()=>{
  const ref=spectrogram(src);
  for(const start of [0,10,35,61,160]){
    const y=renderer(original)(src,start,256);
    for(let c=0;c<4;c++) assert.deepEqual(y[c],ref[c].slice(start,start+256));
  }
  assert.throws(()=>impulse('C',0,{maxEchoes:-1}),RangeError);
});
test('fourth-lag engineering and constant-energy comparator',()=>{
  const p=profile(original),v=profile(ramp(original,.05)),q=profile(ramp(original,.05,true));
  const energy=a=>a.slice(1).reduce((s,x)=>s+x*x,0);
  near(p[4],.001374969856507881);
  near(v[4],.05);
  near(p[1],v[1]);
  near(v[2]/v[1],v[4]/v[3]);
  near(energy(q),energy(p));
  assert.deepEqual(v.slice(5),p.slice(5));
});
test('path modes are Laplacian eigenvectors and Walsh rows have the specified sequency',()=>{
  for(let k=19;k<=26;k++){
    const a=cosine(k),b=walsh(k);
    const ev=2-2*Math.cos(Math.PI*k/256);
    assert.equal(b.slice(1).filter((x,j)=>x!==b[j]).length,k);
    for(let j=0;j<256;j++)near(2*a[j]-(a[j-1]??a[j])-(a[j+1]??a[j]),ev*a[j]);
    for(const fn of [cosine,walsh]){
      const v=fn(k),w=fn(k+1);
      near(v.reduce((s,x,j)=>s+x*w[j],0),0);
      near(v.reduce((s,x)=>s+x*x,0),1);
    }
  }
});
test('graph projection agrees with direct averaging and removes both shorter periods',()=>{
  for(const n of [256,1024,4096]){
    const note=period=>Float64Array.from({length:n+35},(_,j)=>Math.cos(2*Math.PI*j/period));
    const a=note(22),b=note(11),c=note(2);
    near(graph([a],35,n),1);
    near(specific22([b],35,n),0);
    near(specific22([c],35,n),0);
    assert(specific22([a],35,n)>.99);
    const y=a.map((x,j)=>x+.4*b[j]+c[j]+Math.sin(j)),v=y.slice(35);
    const mu=v.reduce((s,x)=>s+x,0)/n;
    const centered=v.map(x=>x-mu);
    for(const lag of [21,22,23])near(graph([y],35,n,lag),fold([centered],lag));
    assert(specific22([y],35,n)<=graph([y],35,n));
  }
});
test('the quick DFT scorer matches direct trigonometric sums',()=>{
  const rows=indicators(src.slice(0,256)),sum=Array(4).fill(0);
  let ss=0;
  for(const r of rows){
    const mu=r.reduce((s,x)=>s+x,0)/256;
    const x=Float64Array.from(r,(v,i)=>(v-mu)*(.5-.5*Math.cos(2*Math.PI*i/255)));
    ss+=x.reduce((s,v)=>s+v*v,0);
    for(let k=10;k<=13;k++){
      for(const f of [Math.cos,Math.sin])sum[k-10]+=x.reduce((s,v,i)=>s+v*f(2*Math.PI*k*i/256),0)**2;
    }
  }
  near(power(rows),2*(sum[1]+sum[2]+Math.max(sum[0],sum[3]))/(256*ss));
});
