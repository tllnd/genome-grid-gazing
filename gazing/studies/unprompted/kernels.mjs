import {writeFileSync} from 'node:fs';
import {bank} from '../echo/kernels.mjs';
import {endianness} from 'node:os';
import assert from 'node:assert/strict';
assert.equal(endianness(),'LE');
for(const f of [0,25,50,75]){
 const b=bank({feedback:f/100});
 assert.equal(b[0][0].length,12);
 writeFileSync(process.argv[2]+'/'+f+'.f64',Float64Array.from(b.flat(2).flatMap(v=>[...v])));
}
