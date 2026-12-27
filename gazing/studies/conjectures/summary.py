"""Post-lock reports, including sensitivity analyses."""
from common import *
import platform,subprocess
counts=[];checks=[];cost=[];review=root/'review';review.mkdir(exist_ok=True)
for tag in 'PSE':
    d=root/tag;meta=json.load(open(d/'layout.json'))
    size=sum(f.stat().st_size for f in d.glob('*.f32'))+(d/'bases.u8').stat().st_size
    cost.append((tag,meta['ng'],meta['nw'],meta['nz'],size,meta['seconds'],meta['peakRSS']))
    hits=tab(d/'rank.tsv')
    with open(review/(tag+'.bed'),'w') as f:
        for r in hits:
            if int(r['rank'])<=int(r['budget']):
                f.write('\t'.join([r['id'],r['start'],r['end'],r['method']+'_'+r['rank']])+'\n')
    sub=[r for r in tab(root/'stability.tsv') if r['ref']==tag]
    for m in ['dna','audio','beat1','beat2','beat3','map','reverse','shifted','dry','dna_shift']:
        x=[float(r[m]) for r in sub if r['kind']=='peak'];y=[float(r[m]) for r in sub if r['kind']=='control']
        checks.append((tag,m,len(x),st.median(x),st.median(y),sum(a>b for a,b in zip(x,y))))
put(root/'stability_summary.tsv','ref method n median_peak median_control wins',checks)
panel=tab(root/'H/panel.tsv')
cost.append(('H_context_sum',sum(len(r['context']) for r in panel),400,0,0,'NA','NA'))
cost.append(('H_query_sum',sum(len(r['query']) for r in panel),0,0,0,'NA','NA'))
put(root/'cost.tsv','ref bases windows phase_tiles cache_bytes scan_seconds peakRSS_KiB',cost)
ctrl=tab(root/'E/controls.tsv')
for name,subset in [('intron',[r for r in ctrl if r['control']=='intron']),('period',[r for r in ctrl if r['control']=='period']),('scrambled',tab(root/'E/scramble.tsv'))]:
    for col in ['dna','audio','dna_pair','audio_pair']:
        v=[float(r[col])-float(r[col+'0']) for r in subset]
        counts.append([name,col,len(v),sum(x>0 for x in v),st.fmean(v),*ci(v,'control'+name+col)])
put(root/'E/paired.tsv','set metric n wins mean_delta lo hi',counts)
matches=tab(root/'matches.tsv');rna=tab(root/'E/RNA.tsv');rows=[]
for t,sel in [('S','short'),('E','wide')]:
    labels=tab(root/t/'labels.tsv')
    methods=['dna_'+sel,'audio_'+sel,'lag']
    for sets in [[p] for p in methods]+[methods[:2],methods[1:],methods]:
        ids={int(r['label']) for r in matches if r['ref']==t and r['method'] in sets}
        fam={labels[i].get('family',i) for i in ids}
        rows.append([t,'+'.join(sets),len(ids),len(fam),sum(int(rna[i]['eligible'])>0 for i in ids) if t=='E' else '-',sum(int(rna[i]['supported'])>0 for i in ids) if t=='E' else '-'])
put(root/'unions.tsv','ref methods loci families RNA_evaluable RNA_matched',rows)
# Paired method contrasts aggregated by family or by held-out block.
rows=[]
for t,sel in [('S','short'),('E','wide')]:
    fs={r.get('family',str(i)) for i,r in enumerate(tab(root/t/'labels.tsv'))}
    def recovered(m):return {r['family'] for r in matches if r['ref']==t and r['method']==m}
    for m in ['dna_'+sel,'lag']:
        v=[int(i in recovered('audio_'+sel))-int(i in recovered(m)) for i in sorted(fs)]
        rows.append([t,'audio_'+sel,m,len(v),st.fmean(v),*ci(v,t+m)])
blk=tab(root/'P/blocks.tsv')
def values(method,col):return [float(r[col]) for r in blk if r['record']=='NC_022111.1' and r['fold']=='odd' and r['branch']==method]
for l,r in [(('audio','phase'),('dna','phase')),(('dna','masked'),('dna','phase')),(('audio','masked'),('audio','phase'))]:
    v=[a-b for a,b in zip(values(*l),values(*r))]
    rows.append(['P','_'.join(l),'_'.join(r),len(v),st.fmean(v),*ci(v,str(l)+str(r))])
put(root/'paired.tsv','ref left right n mean_delta lo hi',rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
code=sorted(p for p in src.iterdir() if p.suffix in ['.mjs','.py','.sh','.R','.tsv'] and p.name not in ['sources.py','bundle.py'])
code+=list(map(Path,['gazing/renderer/score.mjs','gazing/renderer/voice.mjs','gazing/renderer/reference.mjs','gazing/renderer/palettes.mjs','gazing/studies/audio.mjs','gazing/studies/features.mjs','gazing/studies/c169/spectrum.mjs','gazing/studies/c169/frozen.tsv']))
manifest=dict(source_revision='20968ea7154fb0140b3b3dbbc8005bc027585121 + working-tree hashes',seed=84931,node=subprocess.check_output(['node','--version'],text=True).strip(),python=platform.python_version(),arch=platform.machine(),input_manifest_sha256=sha(src/'inputs.tsv'),ranks_sha256=sha(root/'blind.sha256'),panel_sha256=sha(root/'H/blind.sha256'),coordinates='0-based half-open',windows=[[256,32],[1024,256],[4096,1024]],halo=32,reset_on='non-ACGT',channels='TCAG',phase_clock='absolute zero-based coordinate mod 4',files={str(p.resolve().relative_to(Path.cwd())):sha(p) for p in code})
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Report tables complete')
