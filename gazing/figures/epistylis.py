"""Draw the E-045 figure. No raw sequences or read alignments are bundled."""
import os,csv,sys,hashlib
from pathlib import Path
import pymupdf
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfmetrics import registerFont,stringWidth
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'analysis'))
from epistylis import LENGTHS,CONTIG,rev,load_fasta,PANEL
PDF=HERE/'05-Epistylis.pdf'
ref=load_fasta(HERE.parent/'work/Epistylis_hentscheli_genome.fasta')
zoom=rev(ref[CONTIG][5146:5212])
assert hashlib.sha256(zoom.encode()).hexdigest()==PANEL
with (HERE.parent/'results/e045.tsv').open() as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
depth=[list(map(int,r['probe_depth_1_to_83'].split(','))) for r in rows]
assert all(len(a)==83 for a in depth)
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
head(5,'E-045   /   CONJECTURE III.1','55 tiny exons, 83 joined bases')
x=label(43,182,'Epistylis hentscheli',24,main,'italic')
label(x+13,182,'·   Match to Anthropic’s Supplementary Fig. 9g',21,sub,limit=740-x)
label(43,231,'Genomic DNA',23,main,'bold')
label(757,231,'tig00000571   /   5,262 to 4,052   /   minus strand',18,sub,'med','right',limit=500)
# Actual positions in transcript orientation. Widen the retained ticks for legibility.
scale=714/1211
rect(43,258,714,6,'#536580')
offset=0
for i,n in enumerate(LENGTHS):
    offset+=n
    if i==55: break
    length=2-i%2
    rect(43+(offset+length/2)*scale-1.8,246,3.6,30,gold if length==2 else aqua)
    offset+=length
assert offset==1211
lo=43+50*scale;hi=43+116*scale
outline(lo-3,240,hi-lo+6,42,main,1.6)
rule(lo-3,282,45,328,dim,1.1);rule(hi+3,282,755,328,dim,1.1)
rect(442,284,324,30,ink)
for u,base in enumerate('ACGT'):
    rect(139+u*43,298,12,12,palette[base]);label(155+u*43,310,base,15,sub,'demi')
label(757,310,'66 bp from the published example',18.5,sub,'demi','right',limit=304)
d=714/66
for i,b in enumerate(zoom):
    rect(43+d*i+.4,334,d-.8,20,palette[b])
for i,n in [(0,1),(21,2),(43,1),(64,2)]:
    x=43+i*d
    outline(x-1,332,d*n+2,24,main,1.8)
    label(x+d*n/2,385,zoom[i:i+n],21,main,'bold','center')
for i in [11,33,54]:
    label(43+i*d,381,'20 bp intron',16.5,dim,'med','center')
label(43,436,'Predicted RNA',23,main,'bold')
for x,v,b in [(405,aqua,'1 nt exon'),(560,gold,'2 nt exon')]:
    rect(x,420,15,15,v);label(x+25,435,b,19,sub,'demi')
dx=660/83; x0=97
idx=0
for i in range(55):
    n=2-i%2
    rect(x0+dx*idx,454,dx*n-1.4,21,gold if n==2 else aqua)
    idx+=n
label(43,471,"5'–3'",16,dim,'demi')
label(43,517,'RNA-seq support',23,main,'bold')
label(757,517,'Read IDs covering each base by exact 30-nt matches',17.5,sub,'med','right',limit=485)
for j in [0,35,70]:
    yy=639-j*1.43
    rule(x0,yy,757,yy,faint,1)
    label(x0-12,yy+5,j,16,dim,'med','right')
for i,(a,b) in enumerate(zip(*depth)):
    x=x0+i*dx
    rect(x,639-a*1.43,dx-.3,a*1.43,blue)
    rect(x,639-(a+b)*1.43,dx-.3,b*1.43,coral)
for x,cl,r in zip([97,440],[blue,coral],rows):
    rect(x,658,13,13,cl)
    label(x+22,671,r['run']+'  ·  '+r['supporting_ids']+' IDs',17.5,sub,'demi')
end('16 reads span all 83 bases, with 15 distinct read sequences.',
    '15 reads came from E. hentscheli and one from a genus-only sample.')
c.save()
with pymupdf.open(PDF) as doc:
    doc[0].get_pixmap(matrix=pymupdf.Matrix(2,2)).save(HERE/'05-Epistylis.png')
