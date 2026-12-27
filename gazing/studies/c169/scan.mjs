// Only the assembly report, sequence and frozen human coefficients enter scoring.
import { createWriteStream, writeFileSync } from "node:fs";
import { pipeline } from "node:stream/promises";
import { createGzip } from "node:zlib";
import { spectrogram } from "../audio.mjs";
import { analyzer, frozenFeatures, indicators, peak, predict } from "./spectrum.mjs";
import { assembly, genome, fileHash, root, tsv } from "./reference.mjs";

const scales=[[256,32],[1024,256],[4096,1024]];
const regions=genome();
tsv("scaffolds",Array.from(regions.values(),({id,name,length})=>({id,name,length})));
const dir="gazing/studies/c169/";
const paths=["gazing/renderer/score.mjs","gazing/renderer/voice.mjs","gazing/renderer/reference.mjs","gazing/studies/audio.mjs",
  "gazing/studies/features.mjs",...["frozen.tsv","reference.mjs","spectrum.mjs","scan.mjs"].map(x=>dir+x)];
const manifest={assembly,coordinates:"0-based half-open",node:process.version,scales,
  code:Object.fromEntries(paths.map(f=>[f,fileHash(f)])),windows:0};
const started=performance.now();
const round=x=>x.toPrecision(9);
async function* scan() {
  yield "id\tstart0\twidth\tgc_count\taudio_share\taudio_bin\tdna_share\tdna_bin\taudio_cds\tdna_cds\tcomposition_cds\ttriplet_cds\n";
  for(const {id,bases} of regions.values()) {
    const audio=spectrogram(bases),dna=indicators(bases),gc=new Uint32Array(bases.length+1);
    for(let i=0;i<bases.length;i++) gc[i+1]=gc[i]+(bases[i]&1);
    for(const [width,stride] of scales) {
      const analyze=analyzer(width);
      let text="";
      for(let start=0;start+width<=bases.length;start+=stride) {
        const a=analyze(audio,start),ap=peak(a.power);
        const af=width===256 && frozenFeatures(a);
        const d=analyze(dna,start),dp=peak(d.power);
        const df=width===256 && frozenFeatures(d);
        const scores=af ? [predict("audio",af),predict("dna",df),predict("composition",df),predict("triplet",af)].map(round) : ["NA","NA","NA","NA"];
        text+=[id,start,width,gc[start+width]-gc[start],round(ap.share),ap.bin,round(dp.share),dp.bin,...scores].join("\t")+"\n";
        manifest.windows++;
        if(text.length>131072) { yield text; text=""; }
      }
      if(text) yield text;
    }
    console.log(id,manifest.windows,Math.round((performance.now()-started)/1000)+"s");
  }
}
const out=root+"/windows.tsv.gz";
await pipeline(scan(),createGzip({level:2}),createWriteStream(out));
manifest.elapsedSeconds=(performance.now()-started)/1000;
manifest.windowsSha256=fileHash(out);
writeFileSync(root+"/scan.json",JSON.stringify(manifest,null,2)+"\n");
