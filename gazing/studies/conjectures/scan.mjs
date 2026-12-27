// No annotations or locus definitions are loaded by this program.
import {openSync,writeSync,closeSync,readFileSync,mkdirSync,writeFileSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {endianness} from 'node:os';
import {root,input,fasta,chunks,scales,tsv,analyzer,score,periods,project,basis} from './signal.mjs';
import assert from 'node:assert/strict';
assert(endianness()==='LE' && existsSync(root+'/stage0.json'));
const refs={P:'GCF_000163055.2_ASM16305v2_genomic.fna.gz',S:'GCA_045613865.1_ASM4561386v1_genomic.fna.gz',E:'Epistylis_hentscheli_genome.fasta'};
const head=['seq','start','width','gc','lag','diMax'];
for(const m of ['dna','audio'])head.push(...['peak','bin','short','wide','pair','entropy','cds','triplet','composition',...Array.from({length:5},(_,i)=>['k'+i,'v'+i]).flat()].map(k=>m+'_'+k));
const top=new Float64Array(10);
function peaks(p){
 top.fill(0);
 for(let k=1;k<p.length;k++){
   if(p[k]<p[k-1]||p[k]<p[k+1]||p[k]<=top[9])continue;
   let j=8;while(j>0&&p[k]>top[j-1]){top[j]=top[j-2];top[j+1]=top[j-1];j-=2;}
   top[j]=k;top[j+1]=p[k];
 }
 return top;
}
const filter=process.argv.slice(2);
for(const [tag,file] of Object.entries(refs)){
 if(filter.length&&!filter.includes(tag))continue;
 const path=root+'/'+tag;
 mkdirSync(path,{recursive:true});
 if(existsSync(path+'/layout.json'))throw Error("Use a fresh output folder");
 const startTime=performance.now(),seqs=fasta(input+'/'+file);
 const freq=[1/3,1/7,...(tag==='E'?[1/21.5,2/21.5,3/21.5]:[1,2,3].flatMap(h=>periods.map(p=>h/p)))],grid=freq.map(f=>basis(256,f));
 const meta=[],tiles=[],fd=['windows.f32','phase.f32','audio.f32','bases.u8'].map(x=>openSync(path+'/'+x,'w'));
 const scans=scales.map(([n])=>analyzer(n));
 let nw=0,nz=0,nb=0,ng=0,id=-1,first=null;
 const row=new Float32Array(head.length*4096),z=new Float32Array(2+grid.length*16),dimer=new Uint32Array(16);
 let ptr=0;
 for(const [name,seq] of seqs){
   meta.push([++id,name,seq.length]);ng+=seq.length;
   for(const t of chunks(seq)){
     const {a,b,right,left,tracks,bases}=t;
     const y=a-left,chunk=b-a;
     tiles.push([id,a,b,nb,nw,nz]);
     writeSync(fd[3],bases.subarray(y,y+chunk));
     const amp=new Float32Array(chunk*4);
     for(let c=0;c<4;c++)for(let i=0;i<chunk;i++)amp[4*i+c]=tracks[1][c][y+i];
     writeSync(fd[2],amp);nb+=chunk;
     for(let j=Math.ceil(a/256)*256;j<b&&j+256<=right;j+=256){
       z[0]=id;z[1]=j;
       for(let m=0;m<2;m++)for(let l=0;l<grid.length;l++)
         project(tracks[m],j-left,j,grid[l],z,2+8*(m*grid.length+l));
       writeSync(fd[1],z);nz++;
     }
     for(const [s,[n,step]] of scales.entries()){
       for(let j=Math.ceil(a/step)*step;j<b&&j+n<=right;j+=step){
         const off=j-left;let gc=0,lag=0;dimer.fill(0);
         for(let i=off;i<off+n;i++){
           gc+=bases[i]&1;
           if(i>off)dimer[bases[i-1]*4+bases[i]]++;
           if(i>=off+22)lag+=+(bases[i]===bases[i-22]);
         }
         row[ptr++]=id;row[ptr++]=j;row[ptr++]=n;row[ptr++]=gc/n;
         row[ptr++]=lag/(n-22);row[ptr++]=Math.max(...dimer)/(n-1);
         for(const m of [0,1]){
           const w=scans[s](tracks[m],off),r=score(w,n);let entropy=0;
           for(const v of w.power)if(v>0)entropy-=v*Math.log(v);
           row[ptr++]=r.share;row[ptr++]=r.bin;row[ptr++]=r.short;row[ptr++]=r.wide;
           row[ptr++]=r.pair;row[ptr++]=entropy;row[ptr++]=m?r.cds:r.dna;
           row[ptr++]=m?r.triplet:NaN;row[ptr++]=m?NaN:r.composition;
           row.set(peaks(w.power),ptr);ptr+=10;
         }
         nw++;if(ptr===row.length){writeSync(fd[0],row);ptr=0;}
       }
     }
     if(nb>=1e6&&!first)first={bases:nb,seconds:(performance.now()-startTime)/1000,peakRSS:process.resourceUsage().maxRSS};
   }
 }
 if(ptr)writeSync(fd[0],row.subarray(0,ptr));
 fd.forEach(x=>closeSync(x));
 tsv(path+'/records.tsv',['seq','id','length'],meta);
 tsv(path+'/tiles.tsv',['seq','start','end','offset','row','phaseRow'],tiles);
 const l={tag,file,head,scales,freq,phaseLayout:'seq,start then [method dna,audio][frequency][TCAG][real,imag]',ng,nb,nw,nz,first,seconds:(performance.now()-startTime)/1000,peakRSS:process.resourceUsage().maxRSS};
 console.log(tag,ng,nb,nw,nz,l.seconds);
 writeFileSync(path+'/layout.json',JSON.stringify(l,null,2)+'\n');
}
