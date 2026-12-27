import {readFileSync} from "node:fs";
import assert from "node:assert/strict";
import {methods,out,table} from "./common.mjs";
import {graph} from "../echo/graph.mjs";
import {analyzer,encode,basis,project,dot,tsv,band,scales,score} from "../conjectures/signal.mjs";
const root="local-data/conjectures/stage01/", prior={dna:"dna",a28:"audio"};
function records(tag){
  const dir=root+tag+"/",seq=readFileSync(dir+"bases.u8");
  let i=0;
  const rec=table(dir+"records.tsv").map(({id,length})=>({id,x:seq.subarray(i,i+=+length)}));
  assert.equal(i,seq.length);assert(!seq.some(b=>b>3));
  return rec;
}
function save(name,fields,rows){tsv(out+name+".tsv",fields.split(" "),rows);}
function human(){
  const dir=root+"H/",panel=table(dir+"panel.tsv"),key=new Map(table(dir+"key.tsv").map(r=>[r.id,r]));
  const rows=[],fft=analyzer(256),f=basis(256,1/3),old=table(dir+"result.tsv");
  const phi=(t,j)=>dot(project(t,0,0,f),project(t,j,j,f));
  for(const [m,fn] of Object.entries(methods)){
    const ranks=new Map();
    function add(id,name,s){
      const {task,case:flag}=key.get(id),k=task+" "+name;
      if(!ranks.has(k))ranks.set(k,[]);
      assert(Number.isFinite(s));
      ranks.get(k).push({flag,s});
    }
    for(const {id,center,span,query,context} of panel){
      if(+span===1){
        assert.equal(query.length,513);assert.equal(query[256],"G");
        const p=phi(fn(encode(query)),257),q=phi(fn(encode(query.slice(0,256)+query.slice(257))),256);
        add(id,"phaseChange",q-p);
      } else {
        const a=center-128,t=fn(encode(context)),s=score(fft(t,a),256);
        add(id,"coding",m==="dna"?s.dna:s.cds);
        add(id,"graph22",graph(t,a,256,22));
      }
    }
    for(const [k,list] of ranks){
      const [task,name]=k.split(" "),cases=list.filter(r=>r.flag==="1");
      assert.equal(cases.length,1);assert.equal(list.length,200);
      const s=cases[0].s,rank=1+list.filter(r=>r.s>s).length;
      if(prior[m] && name!=="graph22"){
        const ref=old.find(r=>r.branch===prior[m]&&r.task===task);
        assert.equal(rank,+ref.rank);assert(Math.abs(s-ref.score)<1e-10);
      }
      rows.push([task,m,name,rank,list.length,s]);
    }
  }
  save("panels","catalogPath method score rank n value",rows);
}
function repeats(){
  const dir=root+"S/",labels=table(dir+"labels.tsv"),old=table(dir+"rank.tsv");
  const rec=records("S"),scores=[],calls=[],layout=JSON.parse(readFileSync(dir+"layout.json"));
  const scan=scales.map(([w,step])=>[w,step,analyzer(w)]);
  function hits(list,pad){
    const seen=new Set();
    for(const {id,a,w} of list){
      const x=a+w/2;
      const near=labels.flatMap(({id:key,start:u,end:v},i)=>key!==id||seen.has(i)?[]:
        [[Math.max(0,u-x,x-v+1),Math.abs(+u+ +v-1-2*x),i]]);
      near.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
      if(near.length&&near[0][0]<=pad)seen.add(near[0][2]);
    }
    return seen.size;
  }
  for(const [m,fn] of Object.entries(methods)){
    const rows=[];
    for(const {id,x} of rec){
      const t=fn(x);
      for(let start=0;start<x.length;start+=262144)for(const [w,step,fft] of scan){
        for(let a=start;a<start+262144&&a+w<=x.length;a+=step){
          const ft=Math.fround(band(fft(t,a).power,w,21,23)),g=Math.fround(graph(t,a,w,22));
          rows.push({id,a,w,i:rows.length,ft,g});
        }
      }
    }
    assert.equal(rows.length,layout.nw);
    for(const k of ["ft","g"]){
      for(const [w] of scan){
        const set=rows.filter(r=>r.w===w).sort((a,b)=>b[k]-a[k]);
        for(let i=0,j;i<set.length;i=j){
          j=i+1;while(j<set.length&&set[i][k]===set[j][k])j++;
          for(let h=i;h<j;h++)set[h].p=j/set.length;
        }
      }
      const taken=[],name=k==="ft"?"FT21-23":"graph22";
      for(const r of rows.toSorted((a,b)=>a.p-b.p||a.w-b.w||a.i-b.i)){
        if(taken.some(t=>r.id===t.id&&r.a<t.a+t.w+1000&&t.a<r.a+r.w+1000))continue;
        taken.push(r);
        calls.push([m,name,taken.length,r.id,r.a,r.w,r.i,r[k]]);
        if(taken.length===20)break;
      }
      if(k==="ft"&&prior[m])assert.deepEqual(taken.map(r=>r.i),old.filter(r=>r.method===prior[m]+"_short").slice(0,20).map(r=>+r.row));
      for(const k of [10,20])scores.push([m,name,k,hits(taken.slice(0,k),128),hits(taken.slice(0,k),0),labels.length]);
    }
  }
  save("arrays","method score budget hits strict targets",scores);
  save("calls","method score rank id start width row value",calls);
}
human();repeats();
