/** Post hoc diagnostic. Keep the instrument and replace the DNA by independent uniform bases.
 * Compare the same echoes read out through the target band and two other bands. */
import {writeFileSync} from 'node:fs';
import {bank} from '../kernels.mjs';
import {analyzer} from '../../c169/spectrum.mjs';
const N=256, guard=56, B=bank(), fft=analyzer(N), count=1024;
let state=71923;
function rand(){
  state^=state<<13;state^=state>>>17;state^=state<<5;
  return state>>>30;
}
const sum=Array.from({length:54},()=>[0,0,0]);
const tracks=Array.from({length:4},()=>new Float64Array(N));
const old=new Float64Array(8*N);
for(let r=0;r<count;r++){
  const seq=Uint8Array.from({length:N+guard},rand);
  const notes=Array.from(seq,(x,i)=>B[i&3][x]);
  old.fill(0);
  for(let j=0;j<N;j++){
    for(let age=0;age<B[0][0].length;age++){
      const q=notes[j+guard-age][age];
      for(let k=0;k<8;k++)old[8*j+k]+=q[k];
    }
  }
  for(let d=0;d<=53;d++){
    for(let j=0;j<N;j++){
      const ref=notes[guard+j-d][0];
      for(let k=0;k<8;k+=2){
        const g=d===0?0:.1;
        const a=old[8*j+k]+g*ref[k],b=old[8*j+k+1]+g*ref[k+1];
        tracks[k/2][j]=Math.sqrt(a*a+b*b);
      }
    }
    const p=fft(tracks).power;
    sum[d][0]+=p[11]+p[12]+Math.max(p[10],p[13]);
    sum[d][1]+=p[24]+p[25]+Math.max(p[23],p[26]);
    sum[d][2]+=p[16]+p[17]+Math.max(p[15],p[18]);
  }
}
const lines=['lag\tband22\tband10_5\tband15_5'];
sum.forEach((v,i)=>lines.push([i,...v.map(x=>x/count)].join('\t')));
writeFileSync(process.argv[2]+'/noise.tsv',lines.join('\n')+'\n');
