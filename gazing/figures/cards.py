"""Rebuild social figures 1–4, then collect all five figures in a single PDF."""
from collections import Counter
from pathlib import Path
import gzip, math, os, statistics, sys
import pymupdf
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfmetrics import registerFont, stringWidth

OUT = Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'analysis'))
from check import audit, frames, read, tally
from fetch import fetch

audit()
PDF = OUT/'Genome-Grid-figures.pdf'
SLUGS = ['01-Alternaria', '02-Echo', '03-Stop-codons', '04-Retraining']
[hit] = [r for r in read('fungal-loci.tsv') if r['definition']=='primary']
pos = list(map(int,hit['positions'].split(',')))
assert len(pos)==21 and set(b-a for a,b in zip(pos,pos[1:]))=={68}
[item] = [r for r in read('../references/example-inputs.tsv') if r['study']=='alternaria']
folder=OUT.parent/'work'
fetch(item,folder,True)
with gzip.open(folder/item['name'],'rt') as f:
    dna = next(''.join(t.split('\n')[1:]) for t in f.read().split('>') if t.split() and t.split()[0]==hit['contig'])
grid = [dna[i-32:i+36] for i in pos]
assert all(len(s)==68 and s[30:32]=='AG' and s[35:37]=='GT' for s in grid)
ledger=read('ciliate-loci.tsv')
echo=[tally(ledger,s) for s in 'EC']
obs,exp=frames()
refits = {r['check']:r for r in read('spacing68-refits.tsv')}
target = refits['exclude_68_spanning_intervals']
random = [v for k,v in refits.items() if k.startswith('matched_')]
ranks = [int(r['best_locus_rank']) for r in random]
drop = int(target['best_locus_rank'])
assert len(ranks)==20 and statistics.median(ranks)==2.5 and drop==36197
assert all(len(r['omitted_positive_labels'].split(','))==58 and int(r['positives'])==775 for r in random+[target])
assert int(refits['full']['positives'])==1051
assert int(refits['full']['best_locus_rank'])==1

# Draw in a top-left coordinate system. Export both print and screen versions.
fontfile=Path('/System/Library/Fonts/Avenir Next.ttc')
for k,i,style in [('bold',0,'-Bold'),('demi',2,'-Bold'),('med',5,''),('italic',6,'-Oblique'),('heavy',8,'-Bold')]:
    registerFont(TTFont(k,str(fontfile),subfontIndex=i) if fontfile.exists() else TTFont(k,
        str(Path(os.environ.get('GG_FONTS','/usr/share/fonts/truetype/dejavu'))/('DejaVuSans'+style+'.ttf'))))
ink='#0C1423'; main='#F7F8FB'; sub='#C0CDDF'; dim='#A4B4CA'; faint='#2D4059'
aqua='#62FFDB'; blue='#93ABFF'; gold='#FFDA73'; coral='#FF8895'; gray='#BAC7D8'
palette=dict(zip('TCAG',['#657AFF','#FF7182','#62FFDB','#FFDF69']))
c=Canvas(str(PDF),pagesize=(800,800),invariant=1, pageCompression=1)
c.setTitle('Genome Grid | Microexon array searches')
c.setAuthor('Genome Grid')
def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,800-y-h,w,h,fill=1,stroke=0)
def rule(x1,y1,x2,y2,color=faint,w=1.4):
    c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x1,800-y1,x2,800-y2)
def outline(x,y,w,h,color=main,lw=2):
    c.setStrokeColor(HexColor(color));c.setLineWidth(lw);c.rect(x,800-y-h,w,h,fill=0,stroke=1)
def dot(x,y,r,color):
    c.setFillColor(HexColor(color));c.circle(x,800-y,r,fill=1,stroke=0)
def label(x,y,s,size=22,color=main,font='med',align='left',limit=None):
    s=str(s)
    if limit is not None:
        size=min(size,size*limit/stringWidth(s,font,size))
    width=stringWidth(s,font,size)
    x-=width*dict(left=0,right=1,center=.5)[align]
    assert x>=10 and x+width<=790,(s,x,width)
    c.setFont(font,size);c.setFillColor(HexColor(color));c.drawString(x,800-y,s)
    return x+width
def head(n,topic,title):
    rect(0,0,800,800,ink)
    for j,b in enumerate('ATGC'):
        rect(43+14*(j%2),33+14*(j//2),11,11,palette[b])
    label(81,53,'GENOME GRID',17.5,main,'bold')
    label(757,53,topic+'    /    0'+str(n),16.5,dim,'demi','right')
    rule(43,77,757,77)
    label(41,142,title,49,main,'bold',limit=719)
def end(a,b):
    rule(43,691,757,691)
    label(43,732,a,22,main,'demi',limit=714)
    label(43,765,b,21,sub,limit=714)
    c.showPage()
head(1,'CROSS-SPECIES TEST','From a ciliate to a fungus')
x=label(43,185,'Trained on ',24,sub)
x=label(x,185,'Epistylis',24,main,'italic')
x=label(x,185,', tested on ',24,sub)
label(x,185,'Alternaria alternata',24,main,'italic')
x=label(38,280,'1st',86,aqua,'heavy')
label(x+20,277,'of 267,774 DNA windows',38,main,'demi',limit=750-x-20)
label(43,326,'Both the DNA and echo models ranked this array first.',24,sub,limit=713)
# 21 rows of actual chromosome sequence, three exon bases in the middle.
left=43; dx=10.5; dy=10.5; top=401
label(43,382,'68 bases per row',19,sub,'demi')
mid=left+33.5*dx
label(mid,368,'3-base exon',19.5,main,'bold','center')
rule(mid,376,mid,393,main,1.6)
for j,s in enumerate(grid):
    for k,base in enumerate(s):
        rect(left+k*dx,top+j*dy,dx-1,dy-1,palette[base])
# Thin dark and ivory borders isolate the exon columns without covering any bases.
outline(left+32*dx-2,top-2,3*dx+3,dy*21+3,ink,5)
outline(left+32*dx-2,top-2,3*dx+3,dy*21+3,main,2.2)
for i,b in enumerate('ACGT'):
    x=548+i*54
    rect(x,366,15,15,palette[b]);label(x+20,382,b,19,main,'demi')
label(43,662,'21 predicted microexons with starts 68 bases apart',23,main,'demi',limit=714)
end('One assembled RNA sequence matched all 63 joined bases.',
    'Both models tested spacings of 2–128 bp. This is one known array.')

head(2,'CILIATE ARRAYS','What did the echo add?')
label(43,184,'RNA-supported arrays among the first 100 calls',26,sub,'demi',limit=714)
x0=234; x1=748; unit=(x1-x0)/100
for val in (0,25,50,75,100):
    x=x0+val*unit
    label(x,231,val,18.5,dim,'demi','center')
    for cy in (296,515):rule(x,cy-6,x,cy+129,faint,1.1)
for j,(taxon,counts) in enumerate(zip(['Epistylis hentscheli','Campanella sinica'],echo)):
    cy=296+219*j
    label(43,cy-24,taxon,25,main,'italic')
    label(751,cy-24,f'{counts[0][1]/counts[0][0]:.1f}× with echo',23,aqua,'bold','right')
    for k,(name,cl,v) in enumerate(zip(['DNA graph','Echo graph','Structural rule'],[blue,aqua,gray],counts[0])):
        center=cy+13+k*47
        label(43,center+8,name,21.5,sub if k!=1 else main,'demi',limit=179)
        rect(x0,center-12,v*unit,24,cl)
        label(x0+v*unit+11,center+8,v,24,cl,'bold')
    if j==0:rule(43,450,757,450)
end('Both graphs used 22 bp. The echo used 75% feedback.',
    'RNA evidence includes reads or assemblies. The rule ranks longer arrays first.')

head(3,'CANDIDATE CODING SIGNAL','Five stops, 56 expected')
x=label(43,185,'Campanella umbellaria',25,main,'italic')
label(x,185,'   /   469 array families',24,sub)
label(43,240,'TGA stop codons across predicted transcripts',24,main,'demi',limit=710)
rect(44,266,22,16,aqua); label(78,282,'Observed',21,main,'demi')
rect(227,266,22,16,gray);label(260,282,'Expected after shuffling exons',21,sub)
x0=243;unit=437/110
for g in [0,25,50,75,100]:
    x=x0+g*unit
    rule(x,340,x,611,faint,1.1)
    label(x,324,g,18.5,dim,'demi','center')
for j,(name,ob,ex) in enumerate(zip(['Proposed frame','Shift by 1 base','Shift by 2 bases'],obs,exp)):
    cy=370+104*j
    label(43,cy+7,name,21.5,main if j==0 else sub,'demi',limit=186)
    for dy,val,tag,cl in [(-17,ob,str(ob),aqua),(16,ex,f'{ex:.1f}',gray)]:
        rect(x0,cy+dy-11,val*unit,22,cl)
        label(x0+val*unit+11,cy+dy+7,tag,21.5,cl,'bold')
label(43,661,'91% fewer stops in the proposed frame alone',27,aqua,'bold',limit=714)
end('This DNA pattern is consistent with protein coding.',
    'We found no matching RNA in the available sample. Translation remains untested.')

head(4,'EXPLORATORY TEST','Where did 68 bp come from?')
label(43,188,'In 58 of 200 ciliate training arrays, three adjacent units',24,sub,limit=714)
label(43,220,'spanned 68 bases, the spacing of the fungal repeat.',24,sub,limit=714)
label(43,282,'Fungal array rank after retraining',27,main,'bold')
label(43,318,'Each dot is one retrained model. Rank 1 is best.',21,sub)
left=68;step=131.5
for j,name in enumerate(['1','10','100','1,000','10,000','100,000']):
    x=left+step*j
    rule(x,348,x,565,faint,1.3)
    label(x,596,name,19,sub,'demi','center')
def xrank(v):
    return left+math.log10(v)*step
for k,n in Counter(ranks).items():
    for j in range(n):
        dot(xrank(k),550-23*j,7.1,aqua)
dropx=xrank(drop)
dot(dropx,550,10,gold)
rule(dropx,534,dropx,450,gold,1.5)
label(739,392,f'{drop:,}',37,gold,'bold','right')
label(739,426,'Excluding those 58',21,gold,'demi','right')
label(205,383,'Median rank 2.5',29,aqua,'bold')
label(205,417,'20 matched random sets',20.5,aqua,'demi')
rule(200,431,134,482,aqua,1.5)
label(400,647,'Rank among 267,774 windows  ·  logarithmic scale',21,sub,'demi','center')
end('Every refit left out 58 arrays and 276 training windows.',
    'Those 58 arrays may share other traits that affected the result.')
c.save()
with pymupdf.open(PDF) as doc:
    assert len(doc)==4
    for page,name in zip(doc,SLUGS):
        page.get_pixmap(matrix=pymupdf.Matrix(2,2),alpha=False).save(OUT/(name+'.png'))
        if os.environ.get('GG_PREVIEW'):
            page.get_pixmap(matrix=pymupdf.Matrix(.75,.75),alpha=False).save(Path(os.environ['GG_PREVIEW'])/(name+'.png'))

with pymupdf.open(PDF) as doc, pymupdf.open(OUT/'05-Epistylis.pdf') as last:
    doc.insert_pdf(last)
    combined=doc.tobytes(garbage=4,deflate=True,no_new_id=True)
PDF.write_bytes(combined)
print(PDF)
