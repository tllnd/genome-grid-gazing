// Score arbitrary FASTA without labels, a server, a genome install or any npm packages.
import {readFileSync} from 'node:fs';
import {chunks,analyzer,score} from './signal.mjs';
import {gunzipSync} from 'node:zlib';
const path=process.argv[2];
if(!path){console.error('Usage: node gazing/studies/conjectures/predict.mjs input.fa[.gz] > scores.tsv');process.exit(2);}
const data=readFileSync(path),text=(path.endsWith('.gz')?gunzipSync(data):data).toString('ascii');
const fft=analyzer(256);
if(!text.trimStart().startsWith('>'))throw Error('Expected FASTA');
console.log('id\tstart\tend\tdna_cds\taudio_cds\tdna_peak\taudio_peak\tdna_21_24\taudio_21_24\tdna_42_48\taudio_42_48\tlag22');
let count=0;
for(const record of text.trim().split('>').slice(1)){
 const name=record.split(/\s/,1)[0],s=record.slice(record.indexOf('\n')+1).replace(/\s/g,'').toUpperCase();
 if(!name||!record.includes('\n')||!s.length||/[^ACGTRYSWKMBDHVN.-]/.test(s))throw Error('Check FASTA record '+name);
 for(const {left,a,b,right,tracks,bases} of chunks(s)){
   let rows='';
   for(let j=Math.ceil(a/32)*32;j<b&&j+256<=right;j+=32){
    const u=j-left,d=score(fft(tracks[0],u),256),y=score(fft(tracks[1],u),256);let lag=0;
    for(let k=u+22;k<u+256;k++)lag+=+(bases[k]===bases[k-22]);
    rows+=[name,j,j+256,d.dna,y.cds,d.share,y.share,d.wide,y.wide,d.pair,y.pair,lag/234].join('\t')+'\n';
    count++;
   }
   if(rows&&!process.stdout.write(rows))await new Promise(resolve=>process.stdout.once('drain',resolve));
 }
}
if(!count)console.error('No complete gap-free 256 bp windows on the 32 bp grid.');
