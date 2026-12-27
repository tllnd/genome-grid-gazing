"""Curated working interpretations, explicitly separated from the measurements."""
from common import *
def rna():
    ids={k:len(s) for k,s in fasta(out/'rna.fa')}
    hits=defaultdict(list)
    for line in (out/'rfam.tbl').read_text().splitlines():
        if not line or line.startswith('#'):continue
        t=line.split()
        a,b=sorted([int(t[7]),int(t[8])])
        offset=100 if t[0].startswith('COCSU') else 300
        if a<=ids[t[0]]-offset and b>offset:hits[t[0]].append(t[3])
    save('rna-controls',[dict(id=k,called=int('RF00005' in hits[k])) for k in ids if k.startswith('COCSU')])
    return hits
def classify():
    curated={
        '926':('XRN1-like coding candidate','XRN_N overlaps all 49 predicted peak residues. Two matched proteins have XRN1 D1 and D2/D3 domains. Likely role in 5-prime to 3-prime RNA decay.'),
        '417':('XRN-related coding candidate','27 exact residues in XRN_M of SAG 216-7 protein KAK9907328.1. The local domain alignment misses the window in the C-169 prediction. Subtype unresolved.'),
        '980':('Ankyrin-repeat coding candidate','Predicted ankyrin repeats overlap the peak and conserved peptides in two other proteomes. Plausible interaction surface, partner unknown.'),
        '843':('Known SINE-like family','Core matches all eight published C-169 clones. No activity established at the locus.'),
        '924':('Unclassified dispersed repeat','Eight direct sites including the seed, twelve after expansion. Ten lie in introns. No validated splice or mobility function.'),
        '331':('Tandem repeat related to coding DNA','All 56 other alignments touch tandems and CDS. 53 fall in COCSUDRAFT_40018. No gene call at the seed.'),
        '546':('GC-rich local periodicity','Clusters of G and C runs. No family assignment or independent functional evidence.'),
        '940':('G-rich local periodicity','Several spaced G runs. No conserved family assignment.'),
        '821':('Short duplicated segment','Two matches at paralog-like loci containing CDS and introns. Seed lies 14 bp from a repeat.'),
        '566':('Long duplicated tract','Two reverse-oriented relatives extend across 1274 alignment columns. Origin unresolved.'),
        '925':('DNA repair-related duplication','31 exact residues in the HhH-GPD domain of XP_005645166.1. Duplicated sequence. An intact local glycosylase is unproven.'),
        '935':('Weak repeat evidence','Two short intronic matches cover only a small portion of the 1024-bp window.'),
        '668':('Ambiguous repeat similarity','Multiple short matches to repeat references do not identify a family.'),
        '501':('Glycine-rich peptide similarity','Low-complexity matches to several repeat references. Family attribution unreliable.'),
        '743':('Duplicated coding-like sequence','A 34-aa exact match to XP_005642622.1 is compositionally biased.'),
        '781':('Helicase-associated OB-fold candidate','OB_NTP_bind overlaps 20 predicted residues. Helicase architecture in two other proteins. The full AUGUSTUS model contains an internal stop.'),
    }
    for k in ('508','651','796','835'):
        curated[k]=('Segmental duplication','Four peaks in one 12150-bp inverted block pair. Assembly redundancy remains possible.')
    extra={r['rank']:r for r in load(base/'candidates.tsv')}
    peps=load(out/'peptide-hits.tsv')
    dom=load(out/'domains.tsv')
    rnas=rna()
    results=[]
    for row in load(out/'screen.tsv'):
        k=row['rank']; c=extra[k]
        p=[x for x in peps if x['rank']==k]
        d=[x for x in dom if x['rank']==k and int(x['overlap_aa'])>=10]
        domains=', '.join(sorted(set(x['domain']+' '+x['pfam'] for x in d))) or '.'
        others=sum(int(v)>0 for key,v in row.items() if key.startswith('GCA_'))
        if k in curated:label,note=curated[k]
        elif p:label,note='Conserved predicted coding segment','Exact peptide support in another proteome. Expression and full gene boundaries remain open.'
        elif others:label,note='DNA similarity only','A match in another assembly may reflect ordinary conservation. No specific function assigned.'
        else:label,note='Unresolved','No family assignment from this panel. A gene prediction alone is insufficient.'
        if d:
            if k not in curated:label='Predicted protein domain'
            note+=' See overlapping Pfam calls. Domain evidence does not validate the entire gene model.'
        results.append(dict(rank=k,classification=label,interpretation=note,context=c['context'],gene=c['gene_ids'],
                            period_bp=round(float(c['period_bp']),3),augustus=c['augustus_exons'],xeno=c['xeno_exons'],
                            max_exact_aa=max([int(x['identical_aa']) for x in p],default=0),overlapping_domains=domains,domain_sources=','.join(sorted({x['tx'] for x in d})) or '.',
                            rfam=','.join(rnas[k]) or '.',**{key:v for key,v in row.items() if key!='rank'}))
    save('classifications',results)
    print(Counter(r['classification'] for r in results))
if __name__=='__main__':classify()
