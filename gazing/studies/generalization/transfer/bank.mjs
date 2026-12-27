import{bank,renderer}from '../../echo/kernels.mjs';
import{graph}from '../../echo/graph.mjs';
import{writeFileSync}from 'node:fs';
import assert from 'node:assert/strict';
const path=process.argv[2], a=Uint8Array.from({length:512},(_,i)=>((i*19+i*i*5)%61)%4);
for(const f of [0,28,75]){
 const b=bank({feedback:f/100});
 assert.equal(b[0][0].length,12);
 writeFileSync(path+'/'+f+'.f64',Float64Array.from(b.flat(2).flatMap(v=>[...v])));
 const y=renderer(b)(a);
 writeFileSync(path+'/'+f+'.json',JSON.stringify({p:[2,7,22,43,121,128].map(p=>graph(y,0,512,p)),y:y.map(v=>[...v])}));
}
