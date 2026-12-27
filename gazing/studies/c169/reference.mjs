// UCSC GenArk mirror. The MD5s are from the hub's md5sum.txt.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { gunzipSync } from "node:zlib";
import { basename } from "node:path";
import { BASES } from "../../renderer/reference.mjs";

export const root = "local-data/c169";
export const assembly = "GCF_000258705.1";
const prefix = assembly + "_Coccomyxa_subellipsoidae_v2.0";
const hub = "https://hgdownload.soe.ucsc.edu/hubs/GCF/000/258/705/" + assembly + "/";
export const sources = {
  genome: [assembly + ".fa.gz","6fba2fe7817abd7d9d8a50b2df769788"],
  report: [assembly + "_assembly_report.txt","34ff31ba4eee35950b8d39468c5e77e7"],
  refseq: ["genes/" + prefix + ".ncbiRefSeq.gtf.gz","6ce2425b9610cc055998973132f9d6c0"],
  repeats: [assembly + ".repeatMasker.out.gz","86afdf93ee5311739740169e1683821e"],
  augustus: ["genes/" + prefix + ".augustus.gtf.gz","c065930339ba2ae99dd3ce421f616aba"],
  xeno: ["genes/" + prefix + ".xenoRefGene.gtf.gz","2d56b46d89f52a869c3261a4c4d1b251"],
  tandem: ["bbi/" + prefix + ".simpleRepeat.bb","a1137d6a1ff2c97f5976d6a9208e945b"]
};
export const sha = x => createHash("sha256").update(x).digest("hex");
export const fileHash = f => sha(readFileSync(f));
const input = key => root + "/input/" + basename(sources[key][0]);
const verify = (key,data) => {
  assert.equal(createHash("md5").update(data).digest("hex"), sources[key][1], "Release mismatch for " + key);
  return data;
};
export function read(key) {
  const bytes = verify(key,readFileSync(input(key)));
  if (key === "tandem") return bytes;
  return (input(key).endsWith(".gz") ? gunzipSync(bytes) : bytes).toString("ascii");
}
export function genome() {
  const lengths = new Map(read("report").trim().split(/\r?\n/).filter(x=>!x.startsWith("#")).map(line=>{
    const f = line.split("\t");
    return [f[6],{ id:f[6], name:f[0], length:+f[8] }];
  }));
  const lut = new Uint8Array(256).fill(4);
  for (const c of "tcagTCAG") lut[c.charCodeAt(0)] = BASES.indexOf(c.toUpperCase());
  const result = new Map();
  let total=0;
  for (const entry of read("genome").split(">").slice(1)) {
    const i=entry.indexOf("\n"), id=entry.slice(0,i).trim(), rec=lengths.get(id);
    const seq=entry.slice(i+1).replace(/\s/g,"");
    assert.ok(rec && !result.has(id));
    assert.equal(seq.length,rec.length,id);
    const bases=new Uint8Array(seq.length);
    for (let j=0;j<seq.length;j++) bases[j]=lut[seq.charCodeAt(j)];
    assert.equal(bases.indexOf(4),-1,"Unexpected ambiguity in "+id);
    result.set(id,{...rec,bases});
    total+=seq.length;
  }
  assert.equal(result.size,29);
  assert.equal(total,48826616);
  return result;
}
export function tsv(name,rows) {
  assert.ok(rows.length,"Empty output "+name);
  const columns=Object.keys(rows[0]);
  writeFileSync(root+"/"+name+".tsv",[columns.join("\t"),...rows.map(r=>columns.map(k=>r[k]).join("\t"))].join("\n")+"\n");
}
if (import.meta.main) {
  mkdirSync(root+"/input",{recursive:true});
  for (const [key,[path]] of Object.entries(sources)) {
    if (!existsSync(input(key))) {
      if (!process.argv.includes("--fetch")) throw new Error("Missing "+input(key)+" (run with --fetch)");
      const response=await fetch(hub+path);
      if (!response.ok) throw new Error(response.status+" "+path);
      const bytes=verify(key,Buffer.from(await response.arrayBuffer()));
      writeFileSync(input(key),bytes,{flag:"wx"});
    }
    console.log(key,sha(verify(key,readFileSync(input(key)))));
  }
  tsv("inputs",Object.entries(sources).map(([key,[path,md5]])=>({key,url:hub+path,md5,sha256:fileHash(input(key))})));
}
