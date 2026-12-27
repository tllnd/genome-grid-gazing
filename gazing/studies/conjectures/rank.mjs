// Freeze rankings before deriving sequence labels, on the float32 score grid.
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {root,tsv} from './signal.mjs';
const locked=[];
for(const tag of ['P','S','E']){
 const path=root+'/'+tag+'/',l=JSON.parse(readFileSync(path+'layout.json'));
 const rec=readFileSync(path+'records.tsv','utf8').trim().split('\n').slice(1).map(x=>x.split('\t'));
 const data=readFileSync(path+'windows.f32'),v=new Float32Array(data.buffer,data.byteOffset,data.length/4);
 const n=l.head.length, N=l.nw,B=Math.min(100,Math.ceil(5*l.nb/1e6));
 if(N*n!==v.length||rec.reduce((a,r)=>a+Number(r[2]),0)!==l.ng)throw Error("Bad layout");
 const byWidth=l.scales.map(([w])=>Uint32Array.from({length:N},(_,i)=>i).filter(i=>v[i*n+2]===w));
 const lists=[];
 for(const key of ['dna_peak','audio_peak','dna_'+(tag==='S'?'short':'wide'),'audio_'+(tag==='S'?'short':'wide'),'lag','diMax','gc']){
   const k=l.head.indexOf(key),bin=l.head.indexOf(key.split('_')[0]+'_bin');
   const x=Float32Array.from({length:N},(_,i)=>key==='gc'?Math.abs(.5-v[i*n+k]):v[i*n+k]);
   const tail=new Float64Array(N);
   for(const ids of byWidth){
     ids.sort((a,b)=>x[b]-x[a]);
     for(let i=0,end;i<ids.length;i=end){
       end=i+1;while(end<ids.length&&x[ids[i]]===x[ids[end]])end++;
       for(let h=i;h<end;h++)tail[ids[h]]=end/ids.length;
     }
   }
   const order=Uint32Array.from({length:N},(_,i)=>i);
   order.sort((a,b)=>tail[a]-tail[b]||v[a*n+2]-v[b*n+2]||a-b);
   const taken=rec.map(()=>[]);let rank=0;
   for(const i of order){
     const h=i*n,r=v[h],a=v[h+1],b=a+v[h+2];
     if(taken[r].some(([u,z])=>u<b+1000&&a<z+1000))continue;
     taken[r].push([a,b]);
     const period=bin<0||!v[h+bin]?'NA':(b-a)/v[h+bin];
     lists.push([key,++rank,B,rec[r][1],a,b,(a+b)/2,x[i],tail[i],period,i]);
     if(rank>=Math.min(100,Math.ceil(10*l.nb/1e6)))break;
   }
 }
 tsv(path+'rank.tsv',['method','rank','budget','id','start','end','center','score','tail','dominant_bp','row'],lists);
 for(const f of ['rank.tsv','windows.f32','phase.f32','audio.f32','bases.u8','tiles.tsv','records.tsv']){
   locked.push(createHash('sha256').update(readFileSync(path+f)).digest('hex')+'  '+tag+'/'+f);
 }
}
writeFileSync(root+'/blind.sha256',locked.join('\n')+'\n');
