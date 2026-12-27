import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {bank,renderer} from '../echo/kernels.mjs';
import {graph} from '../echo/graph.mjs';
const render=renderer(bank({feedback:.75}));
for(const tag of process.argv.slice(2)){
  const checks=readFileSync('local-data/arrays/'+tag+'-check.tsv','utf8').trim().split('\n').slice(1);
  let max=0;
  for(const row of checks){
    const [group,id,origin,start,w,score,code]=row.split('\t'),seq=Buffer.from(code,'hex');
    const tracks=render(seq,0,seq.length,+origin);
    const actual=Math.fround(graph(tracks,start-origin,+w,22));
    const error=Math.abs(actual-Number(score));
    assert(error<1e-7,[group,id,start,w,score,actual]);max=Math.max(max,error);
  }
  console.log(tag,checks.length,"scores checked, max error",max);
}
