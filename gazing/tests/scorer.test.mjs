import test from 'node:test';
import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';
import {graph} from '../model/graph.mjs';

test('a periodic signal projects fully onto its period and multiples', () => {
  const signal = [Array.from({length:512},(_,i)=>Number(i%17===0))];
  for (const p of [17,34,51]) assert.ok(Math.abs(graph(signal,0,512,p)-1)<1e-10);
  assert.ok(graph(signal,0,512,16)<0.02);
  assert.equal(graph([Array(512).fill(1)],0,512,17),0);
});

test('CLI reads multiple records, skips ambiguous windows and reports a synthetic lag', () => {
  const example=('T'.repeat(16)+'G').repeat(38);
  const p=spawnSync(process.execPath,[fileURLToPath(new URL('../model/scorer.mjs',import.meta.url)),'-'],
    {input:'>one\n'+example+'\n>two\nN'+example+'\n',encoding:'utf8'});
  assert.equal(p.status,0,p.stderr);
  const [header,...rows]=p.stdout.trim().split('\n').map(s=>s.split('\t'));
  assert.equal(header.length,11);
  assert.deepEqual(rows.map(r=>r.slice(0,3)),[['one','0','512'],['one','128','640'],['two','128','640']]);
  for (const r of rows) {
    assert.equal(r[6],'17');
    assert.ok(r.slice(3).every(s=>Number.isFinite(Number(s))));
  }
});
