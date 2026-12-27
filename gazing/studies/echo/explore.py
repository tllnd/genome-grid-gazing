"""Make an offline reader for the measured parameter grid, without any sequence data."""
from pathlib import Path
import sys,csv,json
out=Path(sys.argv[1])
def tab(file):
    with (out/(file+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def measures(split):
    return {r['method']+'_'+r['panel']:[float(r['win']),int(r['first']),int(r['n'])] for r in tab(split+'_summary')}
data={'dev':measures('dev'),'test':measures('test'),
      'example':{r['method']:[int(r['rank']),float(r['score']),float(r['medianControl'])] for r in tab('example')},
      'grid':{r['method']:[r['group'],*[float(r['lag'+str(j)]) for j in range(8) if r['lag0']]] for r in tab('settings')},
      'scan':[r for s in ['genome','extra_genome','audit_genome'] for r in tab(s)]}
page=r"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>DNA Matrix • Echo experiment</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f7f9f6;color:#142d40;font:16px/1.5 system-ui,sans-serif}main{max-width:1020px;margin:auto;padding:38px 5%}
small,label{font-weight:650;color:#126d65;letter-spacing:.08em;font-size:.8rem;text-transform:uppercase}
h1{font-size:clamp(2rem,5.8vw,3.9rem);line-height:1.04;margin:23px 0 18px;letter-spacing:-.045em}p{color:#435c68;max-width:78ch;margin:10px 0 20px}
select,button{font:inherit;color:inherit;background:white;border:1px solid #aebab9;padding:9px;border-radius:6px;cursor:pointer;min-width:0;max-width:100%}select{display:block;width:100%;margin-top:5px;font-weight:470;font-size:1rem;text-transform:none;letter-spacing:normal}button{font-size:.9rem;padding:6px 11px}button:hover,button[aria-pressed=true]{background:#146c65;color:white}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:15px}section{border-top:1px solid #adbdc2;padding:24px 0 6px;margin-top:25px}
.chips{display:flex;gap:8px;flex-wrap:wrap;margin:15px 0 24px}strong{font-size:2.25rem;line-height:1.15;letter-spacing:-.04em;display:block;color:#00776b}h2{font-size:1.6rem;margin:0 0 8px;letter-spacing:-.02em}
.metrics{display:grid;grid-template-columns:repeat(3,1fr);gap:14px;margin:20px 0}.metric{padding:14px 0 10px;border-top:3px solid #264855}.metric span,td,th{font-size:.9rem}#compare,#explain{font-size:.93rem}
.row{display:grid;grid-template-columns:62px auto 78px;align-items:center;gap:7px;font-size:.9rem;margin:8px 0}.track{background:#e4eae8;border-radius:2px}.fill{background:#00776b;height:12px;border-radius:2px}.row b{text-align:right;font-variant-numeric:tabular-nums}
table{border-collapse:collapse;width:100%;text-align:right;font-variant-numeric:tabular-nums}th,td{padding:9px 8px;border-bottom:1px solid #d6dfdd}th:first-child,td:first-child{text-align:left}th{color:#436071}tr.best{background:#daf0e9}article{overflow-x:auto}
footer{color:#486371;margin-top:32px;font-size:.85rem}a{color:#00776b}
@media(max-width:620px){.grid,.metrics{grid-template-columns:1fr}.metric{display:flex;justify-content:space-between;align-items:center;padding:6px 0}strong{font-size:1.8rem}.metrics{gap:4px}main{padding-top:25px}}
</style><main><small>DNA Matrix &nbsp; / &nbsp; Epistylis hentscheli</small>
<h1>How far should a base echo?</h1>
<p>Explore 117 measured scoring rules on the same 256-base windows. The target is an array of alternating one- and two-base exons. Each array represents a different sequence family.</p>
<section><div class="grid"><label>Experiment<select id="group"></select></label><label>Measured setting<select id="choice"></select></label>
<label>Sequence families<select id="split"><option value="test">Reserved families</option><option value="dev">Development families</option></select></label>
<label>Comparison<select id="panel"><option value="intron">32 ordinary short-intron regions</option><option value="hard">8 DNA-peak-matched regions</option></select></label></div>
<div class="chips" id="quick"></div>
<div class="metrics" aria-live="polite"><div class="metric"><strong id="win"></strong><span>Mean share of controls beaten</span></div><div class="metric"><strong id="delta"></strong><span>Points vs original audio</span></div><div class="metric"><strong id="first"></strong><span>Families ranked first</span></div></div>
<p id="explain"></p>
<h2 id="barTitle">Response by age</h2><div id="bars"></div><p id="compare"></p>
<p id="example"></p></section>
<section><small>Exploratory • same assembly</small><h2>What made the top 100?</h2>
<p>Each method ranked 1,607,204 windows. “Families” groups related hits. “Largest” counts matches in the most frequent family. “RNA” counts families with a joined sequence in the earlier RNA assembly.</p>
<label>Order by<select id="sort"><option value="families">Distinct families</option><option value="hits">Matched arrays</option><option value="RNA_families">Families with assembled RNA evidence</option></select></label>
<article><table><thead><tr><th>Method</th><th>Arrays</th><th>Inside</th><th>Families</th><th>Largest</th><th>RNA</th></tr></thead><tbody id="table"></tbody></table></article>
<p>“Inside” requires the predicted center inside an array. Other matches allow a 128-base margin. The graph groups positions separated by 22 bases unless specified. “Unique” removes variation explained by repeats of 2 and 11.</p></section>
<footer>One previously studied genome. The primary contrast is the 5% decay setting versus original audio. Additional combinations were explored after looking at the results. Candidate structures and assembled RNA matches do not establish translation. No network requests or sequence uploads are required.</footer>
</main><script>
const d=PAYLOAD;
const $=id=>document.getElementById(id), put=(id,value)=>$(id).textContent=value;
const titles={slope:'Decay slope',isolated:'Change lag 4 alone',energy:'Redistribute fixed energy',feedback:'Physical feedback',delay:'Delay in milliseconds',history:'Truncate memory',phase:'Rotate trailing phase',tap:'Add a delayed copy',baseline:'Reference methods',alternative:'Other transforms and scores'};
const desc={slope:'Lag 1 stays at 22.22%. Lags 2–4 decrease geometrically to the chosen fraction. Later lags keep their original values.',energy:'The slope setting is rescaled to preserve total energy across lags 1–4. The measured value at lag 4 will differ from the nominal endpoint.',isolated:'Only the fourth position changes. Everything else keeps the original amplitude and phase.',feedback:'The mixer feeds this fraction of each echo into the next. High feedback can make older notes louder than a newly played note.',delay:'Only the spacing in time changes. A one-millisecond shift can reverse the interaction between two notes.',history:'Discard all contributions older than this many bases.',phase:'Rotate the complex response of all trailing positions by the same angle. Magnitudes stay fixed.',tap:'Add or subtract 10% of an isolated attack at a particular lag. The normal echo stays in place.',alternative:'Different scoring rules use different scales. Compare their ranks within the same panel.',baseline:'Original audio uses 28% feedback with a 375 ms delay. The dry control retains the note envelope.'};
const label={original:'Original audio',dry:'Audio without feedback',dna:'Direct DNA',identity_22:'Identity at 22 bases',dna_graph_22:'DNA · 22-base graph',audio_graph_22:'Original audio · 22-base graph',dna_path:'DNA · path graph',audio_path:'Audio · path graph',audio_walsh:'Audio · Walsh–Hadamard',dna_walsh:'DNA · Walsh–Hadamard',slope_5:'5% at lag 4',feedback_85:'85% feedback',feedback_75:'75% feedback',audio_fine:'Audio · fine Fourier grid',dna_fine:'DNA · fine Fourier grid',audio_local:'Audio · local Fourier',dna_local:'DNA · local Fourier',dry_graph22:'Dry audio · graph',slope5_graph22:'5% at lag 4 · graph',feedback85_long_graph22:'85% feedback · graph, 48 echoes',feedback85_graph22_unique:'85% feedback · graph, unique',audio_graph22_unique:'Original · graph, unique',dna_graph22_unique:'DNA · graph, unique',reverse:'Reverse complement',strand_mean:'Mean of both strands',ratio:'Log audio / DNA',gain:'Audio minus DNA'};
function name(k){
 if(label[k])return label[k];
 const [prefix,val]=k.split('_');
 if(/^feedback\d+_graph\d+$/.test(k))return prefix.slice(8)+'% feedback · '+val.slice(5)+'-base graph';
 if(['slope','energy','fourth','feedback'].includes(prefix))return val+'%';
 if(prefix==='delay')return val+' ms';
 if(prefix==='phase')return val+'°';
 return k.replaceAll('_',' ');
}
function options(node,arr){node.replaceChildren(...arr.map(([v,t])=>new Option(t,v)))}
options($('group'),Object.entries(titles));
function setup(key){
 if(key)$('group').value=d.grid[key][0];
 const list=Object.keys(d.grid).filter(k=>d.grid[k][0]===$('group').value);
 options($('choice'),list.map(k=>[k,name(k)]));
 if(key)$('choice').value=key;
 refresh();
}
for(const k of ['original','slope_5','feedback_75','audio_graph_22','audio_walsh']){
 const btn=document.createElement('button');btn.textContent=name(k);btn.dataset.key=k;btn.onclick=()=>setup(k);$('quick').append(btn);
}
function refresh(){
 const k=$('choice').value,group=$('group').value,split=$('split').value,p='_'+$('panel').value;
 const [w,f,n]=d[split][k+p],delta=(w-d[split]['original'+p][0])*100;
 put('win',(100*w).toFixed(2)+'%');put('delta',(delta>0?'+':'')+delta.toFixed(2));put('first',f+' / '+n);
 put('explain',desc[group]);
 for(const b of $('quick').children)b.setAttribute('aria-pressed',String(b.dataset.key===k));
 const values=d.grid[k].slice(1),top=Math.max(1,...values);
 const bars=$('bars');bars.replaceChildren();
 put('barTitle',values.length?'Response by age':'Comparison across panels');
 const panelScores=['intron','hard'].map(z=>d[split][k+'_'+z][0]);
 (values.length?values:panelScores).forEach((x,i)=>{
  const row=document.createElement('div');row.className='row';
  const a=document.createElement('span'),track=document.createElement('div'),fill=document.createElement('div'),val=document.createElement('b');
  a.textContent=values.length?(i?'Lag '+i:'Current'):['Intron','Matched'][i];
  track.className='track';fill.className='fill';fill.style.width=(100*x/top)+'%';
  if(i===4)fill.style.background='#b54e26';
  val.textContent=x>0&&x<.0001?'<0.01%':(100*x).toFixed(2)+'%';
  track.append(fill);row.append(a,track,val);bars.append(row);
 });
 put('compare',values.length?'RMS amplitude across bases and beat phases, relative to the current note. Up to seven prior bases shown.':'Mean percentage of controls beaten. The second comparison also matches the direct DNA band score.');
 const [rank,score,median]=d.example[k];
 put('example','Worked example · tig00000815, positions 6336–6591 (zero-based). This development window ranked '+rank+' of 33. Its score was '+score.toPrecision(4)+' against a control median of '+median.toPrecision(4)+'.');
}
function drawTable(){
 const field=$('sort').value,body=$('table');body.replaceChildren();
 for(const r of d.scan.slice().sort((a,b)=>b[field]-a[field]||b.families-a.families)){
  const tr=document.createElement('tr');
  if(r.method==='feedback75_graph22')tr.className='best';
  for(const s of [name(r.method),r.hits,r.strict,r.families,r.largest,r.RNA_families]){
   const td=document.createElement('td');td.textContent=s;tr.append(td);
  }
  body.append(tr);
 }
}
$('group').onchange=()=>setup();for(const key of ['choice','split','panel'])$(key).onchange=refresh;
$('sort').onchange=drawTable;setup('slope_5');drawTable();
</script></html>"""
(out/'echo-explorer.html').write_text(page.replace('PAYLOAD',json.dumps(data,separators=(',',':'))))
