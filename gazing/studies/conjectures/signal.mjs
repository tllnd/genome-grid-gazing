// Pure numerical functions. Inputs are aligned to the forward-reference clock.
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync, mkdirSync} from "node:fs";
import {gunzipSync} from "node:zlib";
import {spectrogram,impulse,echoes} from "../audio.mjs";
import {analyzer,indicators,peak,frozenFeatures,predict} from "../c169/spectrum.mjs";
export {analyzer,indicators,peak,spectrogram};
export const root=process.env.ROOT, input=process.env.INPUT;
export const scales=[[256,32],[1024,256],[4096,1024]], periods=Array.from({length:21},(_,i)=>21+i/20);
export function rand(key){
 let u=createHash("sha256").update("84931/"+key).digest().readUInt32LE();
 return ()=>((u=(Math.imul(u,1664525)+1013904223)>>>0)/4294967296);
}
export const tsv=(path,head,rows)=>writeFileSync(path,head.join("\t")+"\n"+rows.map(r=>r.join("\t")+"\n").join(""));
export function fasta(path){
 const buf=readFileSync(path),data=(path.endsWith(".gz")?gunzipSync(buf):buf).toString("ascii");
 return new Map(data.trim().split(">").slice(1).map(r=>[r.split(/\s/,1)[0],r.slice(r.indexOf("\n")+1).replace(/\s/g,"").toUpperCase()]));
}
const lut=new Uint8Array(256).fill(4);
for(const [i,c] of Array.from("TCAG").entries())lut[c.charCodeAt(0)]=i;
export const encode=s=>Buffer.from(s,"ascii").map(v=>lut[v]);
export function render(bases,origin=0,engine=spectrogram) {
 const offset=(origin%4+4)%4;
 if(!offset)return engine(bases);
 const tmp=new Uint8Array(bases.length+offset).fill(4);tmp.set(bases,offset);
 return engine(tmp).map(t=>t.subarray(offset));
}
export const slice=(t,a,b)=>t.map(x=>x.subarray(a,b));
export function* chunks(seq,size=262144) {
 // Preserve the four-beat phase at a gap or chunk. Never propagate echoes across N.
 for(const m of seq.matchAll(/[ACGT]+/g)){
   const start=m.index,end=start+m[0].length;
   for(let a=start;a<end;a+=size) {
     const b=Math.min(end,a+size),left=Math.max(start,a-32),right=Math.min(b+4095,end);
     const bases=encode(seq.slice(left,right));
     yield {a,b,left,right,start,end,bases,tracks:[indicators(bases),render(bases,left)]};
   }
 }
}
export function band(p,n,lo,hi){
 let best=0;
 for(let k=Math.ceil(n/hi);k<=Math.floor(n/lo);k++)best=Math.max(best,p[k-1]+p[k]+p[k+1]);
 return best;
}
export function score(s,n){
 const {bin,share}=peak(s.power),p=s.power;
 const q=n===256?frozenFeatures(s):null;
 return {bin,share,cds:q?predict("audio",q):NaN,dna:q?predict("dna",q):NaN,composition:q?predict("composition",q):NaN,
  triplet:q?predict("triplet",q):NaN, short:band(p,n,21,23),wide:band(p,n,21,24),pair:band(p,n,42,48)};
}
export function basis(n,f){
 const h=Float64Array.from({length:n},(_,i)=>.5-.5*Math.cos(2*Math.PI*i/(n-1)));
 return {n,f,cos:h.map((v,i)=>v*Math.cos(2*Math.PI*i*f)),sin:h.map((v,i)=>-v*Math.sin(2*Math.PI*i*f))};
}
export function project(t,start,abs,{n,f,cos,sin},out=new Float64Array(8),base=0){
 const angle=-2*Math.PI*(abs*f%1),c=Math.cos(angle),s=Math.sin(angle);
 for(let j=0;j<4;j++){
   let x=0,y=0,mu=0; const a=t[j];
   for(let i=start;i<start+n;i++)mu+=a[i]; mu/=n;
   for(let i=0;i<n;i++){const z=a[start+i]-mu;x+=z*cos[i];y+=z*sin[i];}
   out[base+2*j]=c*x-s*y;out[base+2*j+1]=s*x+c*y;
 }
 return out;
}
export function dot(a,b){
 let r=0,x=0,y=0;
 for(let i=0;i<8;i++){r+=a[i]*b[i];x+=a[i]**2;y+=b[i]**2;}
 return r/Math.sqrt(x*y);
}
export function exact(t,f=1/3){
 const n=t[0].length, z=project(t,0,0,basis(n,f));let energy=0;
 for(const x of t){
   const mu=x.reduce((a,b)=>a+b,0)/n;
   for(let i=0;i<n;i++)energy+=((x[i]-mu)*(.5-.5*Math.cos(2*Math.PI*i/(n-1))))**2;
 }
 return energy?2*z.reduce((a,b)=>a+b*b,0)/(n*energy):NaN;
}
export function phase(t,f=1/3,lag=1024,n=256){
 const z=[],q=basis(n,f),r=[];
 for(let a=0;a+n<=t[0].length;a+=n){
  z.push(project(t,a,a,q));if(a>=lag)r.push(dot(z.at(-1),z[z.length-1-lag/n]));
 }
 return r.reduce((a,b)=>a+b,0)/r.length;
}
