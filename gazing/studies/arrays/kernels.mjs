// Export exactly the existing complex responses for the previously tested 75% setting.
import {writeFileSync} from 'node:fs';
import {bank,profile} from '../echo/kernels.mjs';
import {endianness} from 'node:os';
import assert from 'node:assert/strict';
assert.equal(endianness(),"LE");
const b=bank({feedback:0.75});
assert.equal(b[0][0].length,12);
writeFileSync(process.argv[2]+"/kernel.f64",Float64Array.from(b.flat(2).flatMap(v=>[...v])));
writeFileSync(process.argv[2]+"/echo.tsv",["feedback\tage\trelative_rms",...[0,.28,.55,.75,.85].flatMap(f=>profile(bank({feedback:f})).map((r,i)=>[f,i,r].join("\t")))].join("\n")+"\n");
