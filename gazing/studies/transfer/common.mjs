import {readFileSync,mkdirSync} from "node:fs";
import {indicators} from "../c169/spectrum.mjs";
import {bank, renderer} from "../echo/kernels.mjs";
export const out="local-data/transfer/";
mkdirSync(out,{recursive:true});
export const methods={dna:indicators};
for(const n of [28,55,75,85,0]) methods["a"+n]=renderer(bank({feedback:n/100}));
export function table(file){
  const [h,...rows]=readFileSync(file,"utf8").trimEnd().split(/\r?\n/);
  const cols=h.split("\t");
  return rows.map(l=>{const v=l.split("\t");return Object.fromEntries(cols.map((c,i)=>[c,v[i]]));});
}
