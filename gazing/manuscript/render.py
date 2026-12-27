"""Typeset this manuscript and draw the quantitative panels from derived tables."""
import csv
import html
from pathlib import Path
import re

import pymupdf
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

HERE = Path(__file__).resolve().parent
BYLINE = (HERE / 'Genome-Grid.md').read_text().split('\n\n')[1].strip()
DATA = HERE.parent / 'results'
W,H=595.276,841.89
X=44
WIDTH=W-2*X
ink='#142C40'
text='#171D21'
teal='#00766F'
navy='#284970'
accent='#BB5224'
muted='#496277'
light='#D4E1E7'
pale='#EFF6F7'
gray='#EDF1F5'
white='#FFFFFF'
fontpath=Path('/System/Library/Fonts/Supplemental')
for key,local,alternate,base in [('S','Arial','LiberationSans','Helvetica'),('R','Times New Roman','LiberationSerif','Times')]:
    for suffix,variant,alt,fallback in [('', '', 'Regular', 'Roman'),('B',' Bold','Bold','Bold'),('I',' Italic','Italic','Italic'),('BI',' Bold Italic','BoldItalic','BoldItalic')]:
        path = fontpath/(local+variant+'.ttf')
        if not path.exists():
            path=Path('/usr/share/fonts/truetype/liberation2')/(alternate+'-'+alt+'.ttf')
        if path.exists(): pdfmetrics.registerFont(TTFont(key+suffix,str(path)))
        else:
            name=base+'-'+fallback if base=='Times' else base+('' if not suffix else '-'+fallback.replace('Italic','Oblique'))
            pdfmetrics.registerFont(pdfmetrics.Font(key+suffix,name,'WinAnsiEncoding'))
    pdfmetrics.registerFontFamily(key,normal=key,bold=key+'B',italic=key+'I',boldItalic=key+'BI')


def read(name):
    with (DATA/name).open() as f: return list(csv.DictReader(f,delimiter='\t'))


def label(c,x,y,s,size=9,font='S',color=ink,align='left'):
    c.setFillColor(HexColor(color))
    c.setFont(font,size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,y,s)


def rect(c,x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.rect(x,y,w,h,fill=1,stroke=0)


def line(c,x1,y1,x2,y2,color=light,lw=.65):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(lw)
    c.line(x1,y1,x2,y2)


def markup(s):
    s=re.sub(r'\[([^\]]+)\]\((?!https?:)[^)]*\)',r'\1',s)
    s=html.escape(s,quote=False)
    s=re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)',r'<a href="\2" color="#134F71">\1</a>',s)
    s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
    return re.sub(r'\*([^*]+?)\*',r'<i>\1</i>',s)


def para(s,face='R',size=10.5,leading=14.6,color=text,align=0):
    return Paragraph(markup(s),ParagraphStyle('b',fontName=face,fontSize=size,leading=leading,
                           textColor=HexColor(color),alignment=align,spaceAfter=0,splitLongWords=0))


def epistylis(c):
    # Local coordinates, 518 x 214 pt. E-045 contains 56 distinct intron spans.
    runs=read('e045.tsv')
    depth=[[int(z) for z in r['probe_depth_1_to_83'].split(',')] for r in runs]
    label(c,0,199,'A    Genomic DNA',10,'SB')
    label(c,WIDTH,199,'tig00000571   /   minus strand   /   1,211 bp',9,'S',muted,'right')
    a,b=40,WIDTH-5
    def x(t): return a+(b-a)*t/1211
    rect(c,x(50),172,x(116)-x(50),20,'#F9DEC9')
    line(c,a,182,b,182,muted,1)
    pos=0
    sizes=[2,1]*27+[2]
    for i,n in enumerate([27,21]+[20]*54):
        pos+=n
        if i<55:
            rect(c,x(pos)-.8,176,1.6,12,navy)
            pos+=sizes[i]
    assert pos==1211
    label(c,0,179,'5,262',8.5,'S',muted)
    label(c,b,163,'4,052',8.5,'S',muted,'right')
    line(c,x(80),173,x(80),165,accent)
    label(c,x(80)+4,162,'66 nt matching Supplementary Fig. 9g',8.5,'SB',accent)
    label(c,0,141,'B    Predicted internal exons',10,'SB')
    label(c,WIDTH,141,'55 exons   /   83 nt after joining',9,'S',muted,'right')
    dx=(b-a)/83
    i=0
    for n in sizes:
        rect(c,a+i*dx,119,n*dx-.55,12,teal if n==2 else navy)
        i+=n
    label(c,0,122,'5′',8.5,'SB',muted)
    label(c,0,98,'C    Read IDs supporting exact probes',10,'SB')
    for xx,color,word in [(274,teal,'SRR38064071'),(394,accent,'SRR6486645')]:
        rect(c,xx,99,8,7,color)
        label(c,xx+12,98,word,8.5,'S',muted)
    for t in [0,20,40,60]:
        line(c,a,25+t,b,25+t)
        label(c,a-7,22+t,str(t),8,'S',muted,'right')
    for row,color in zip(depth,[teal,accent]):
        path=c.beginPath()
        for i,z in enumerate(row):
            if i==0: path.moveTo(a,25+z)
            else: path.lineTo(a+dx*i,25+z)
            path.lineTo(a+dx*(i+1),25+z)
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(1.8)
        c.drawPath(path)
    for j in [1,20,40,60,83]:
        label(c,a+(j-.5)*dx,13,str(j),8,'S',muted,'center')
    label(c,(a+b)/2,1,'Position in the predicted join (nt)',8.5,'SB',muted,'center')


def spacing(c):
    rows=read('spacing68-features.tsv')
    assert [int(r['bp']) for r in rows]==list(range(2,129))
    a,b=36,WIDTH-6
    def x(p): return a+(p-2)*(b-a)/126
    for title,y,key,low,high,ticks in [
            ('A    Learned coefficient',128,'weight',-0.55,1.28,[-.5,0,.5,1]),
            ('B    Contribution at the fungal peak',28,'score_contribution',-4,15,[-4,0,4,8,12])]:
        label(c,0,y+73,title,10,'SB')
        vals=[float(r[key]) for r in rows]
        assert min(vals)>=low and max(vals)<=high,(min(vals),max(vals))
        def m(v):return y+65*(v-low)/(high-low)
        for t in ticks:
            line(c,a-2,m(t),b+2,m(t),muted if t==0 else light)
            label(c,a-7,m(t)-2.5,f'{t:g}',8,'S',muted,'right')
        for p,v in enumerate(vals,2):
            col=accent if p==68 else (teal if p in (22,43) else '#69869E')
            rect(c,x(p)-1.14,min(m(0),m(v)),2.28,abs(m(v)-m(0)),col)
        for p in (22,43,68):
            v=vals[p-2]
            if key=='weight' or p==68:
                label(c,x(p)+3.5,m(v)-2,f'{p} bp',8.5,'SB',accent if p==68 else teal)
    for p in [2,16,32,48,64,80,96,112,128]:
        label(c,x(p),15,str(p),8,'S',muted,'center')
    label(c,(a+b)/2,2,'Graph spacing (bp)',8.5,'SB',muted,'center')


def human(c):
    rows=read('human-traces.tsv')
    curves=[('DNA','Direct DNA',navy,[4,2]),('audio','Music',accent,[]),('shuffled','Shuffled music','#637983',[1,2])]
    for j, (field,word,col,dash) in enumerate(curves):
        x=89+j*104
        c.setDash(dash)
        line(c,x,170,x+18,170,col,1.75)
        c.setDash([])
        label(c,x+22,167,word,9.3,'S',ink)
    rect(c,399,166,15,7,teal)
    label(c,418,167,'Coding centres',9.3,'S',ink)
    for side,(chrom,title) in enumerate([('chr21','A    Chromosome 21   /   OLIG2'),('chr20','B    Chromosome 20')]):
        samples=[r for r in rows if r['chr']==chrom]
        assert [int(r['offset_bp']) for r in samples]==list(range(-1024,1025,32))
        assert samples[32]['cds']==('1' if side==0 else '0')
        a=side*(WIDTH/2+6)+32
        width=WIDTH/2-48
        y=51
        height=83
        label(c,a-21,146,title,10.6,'SB')
        for tick in (0,.5,1):
            line(c,a,y+tick*height,a+width,y+tick*height)
            label(c,a-7,y+tick*height-2.8,f'{tick:g}',8.6,'S',muted,'right')
        for tick in (-1024,-512,0,512,1024):
            xx=a+width*(tick+1024)/2048
            label(c,xx,27,format(tick,',').replace('-','−'),8,'S',muted,'center')
            if not tick:line(c,xx,y,xx,y+height,light,1)
        rect(c,a,39,width,6,'#E7ECEE')
        for i,r in enumerate(samples):
            if int(r['cds']):rect(c,a+max(0,i-.5)*width/64,39,width/64,6,teal)
        for field,_,col,dash in reversed(curves):
            path=c.beginPath()
            for i,r in enumerate(samples):
                (path.lineTo if i else path.moveTo)(a+i*width/64,y+height*float(r[field]))
            c.setStrokeColor(HexColor(col))
            c.setLineWidth(1.2 if field=='shuffled' else 1.65)
            c.setDash(dash)
            c.drawPath(path)
            c.setDash([])
    label(c,0,167,'Coding score',9.3,'SB')
    label(c,WIDTH/2,6,'Distance from the highest musical score (bp)',9.6,'SB',muted,'center')


def retrieval(c):
    ledger=read('ciliate-loci.tsv')
    methods=['DNA graph','Music graph','Structural rule']
    for tag,name,offset in [('E','A    Epistylis hentscheli',2),('C','B    Campanella sinica',WIDTH/2+10)]:
        candidates=[r for r in ledger if r['key'].startswith(tag+'-')]
        chosen=[]
        for r in sorted(candidates,key=lambda r:(-int(r['units']),r['record'],int(r['start0']))):
            if all(r['record']!=q['record'] or int(r['start0'])>=int(q['end0'])+1000 or int(q['start0'])>=int(r['end0'])+1000 for q in chosen):chosen.append(r)
            if len(chosen)==100:break
        lists=[[r for r in candidates if r[k]] for k in ['DNA_graph_rank','echo_rank']]+[chosen]
        label(c,offset,143,name,10.7,'SB')
        x=offset+74; scale=(WIDTH/2-98)/100
        for t in range(0,101,25):
            xx=x+t*scale
            line(c,xx,50,xx,130,light)
            label(c,xx,37,str(t),8.6,'S',muted,'center')
        for j,(method,hits) in enumerate(zip(methods,lists)):
            y=111-j*27
            tot=sum(int(r['RNA_words'])>0 for r in hits)
            raw=sum(int(r['raw_words'])>0 for r in hits)
            label(c,offset,y+3,method,9.4,'S')
            rect(c,x,y,tot*scale,13,'#93CCC4')
            rect(c,x,y,raw*scale,13,teal)
            label(c,x+scale*tot+4,y+2.6,str(tot),9.3,'SB',ink)
    label(c,WIDTH/2,21,'RNA-supported loci per 100 calls',9.6,'SB',muted,'center')
    for x,col,name in [(129,teal,'Raw reads'),(238,'#93CCC4','Assembled RNA only')]:
        rect(c,x,1,15,9,col)
        label(c,x+20,1,name,9.4,'S',ink)


def graphical(c):
    # 650 x 260 pt, a 5:2 landscape graphic. The example sequence is synthetic.
    import json,math
    params=json.loads((HERE.parent/'model/models.json').read_text())['kernels']['echo28']
    example='ACGGTCCTAGAT'
    code='TCAG'
    base=['#3C5B94','#B44B26','#007667','#774F91']
    rect(c,0,0,650,260,'#F2F6F8')
    rect(c,335,0,315,260,'#E6EFF2')
    label(c,17,233,'One sequence, two signals',16,'SB',ink)
    label(c,351,233,'Does the ranking change?',16,'SB',ink)
    label(c,17,207,'DNA',13.5,'SB',ink)
    label(c,17,102,'DNA Keys',13.5,'SB',ink)
    label(c,91,102,'28% feedback',12,'S',muted)
    label(c,91,207,'Base present',12,'S',muted)
    data=[]
    for i,char in enumerate(example):
        signals=[sum(params[j%4][code.index(example[j])][i-j][k] for j in range(i+1)) for k in range(8)]
        data.append([math.hypot(signals[2*k],signals[2*k+1]) for k in range(4)])
    m=max(map(max,data))
    for idx,ch in enumerate(example):
        x=91+18.4*idx
        label(c,x+8,186,ch,12.5,'SB',ink,'center')
        for j,a in enumerate('ATGC'):
            k=code.index(a)
            for y,val in [(169-14*j,1. if ch==a else 0.),(78-14*j,data[idx][k]/m)]:
                rect(c,x,y,16,12,white)
                if val>0.02:
                    # Blend against white explicitly so a graphics state reset
                    # cannot flatten every visible magnitude to a binary cell.
                    rgb=HexColor(base[k]).rgb()
                    tint='#'+''.join(f'{round(255*(1-(1-z)*val)):02x}' for z in rgb)
                    rect(c,x,y,16,12,tint)
    for j,a in enumerate('ATGC'):
        label(c,75,169-14*j,a,12,'SB',base[code.index(a)],'right')
        label(c,75,78-14*j,['C4','E4','G4','A4'][j],12,'SB',base[code.index(a)],'right')
    label(c,17,12,'Example sequence. Darker cells are stronger.',12,'S',muted)
    for y in (218,120):line(c,350,y,632,y,'#B2C9D1',.9)
    label(c,351,197,'Human coding sequence',14,'SB')
    label(c,351,179,'Area under the ROC curve',12,'S',muted)
    label(c,351,94,'Ciliate microexon arrays',14,'SB')
    label(c,351,76,'RNA-supported loci per 100 calls',12,'S',muted)
    stats={r['model']:float(r['auc']) for r in read('human-pilot.tsv') if r['task']=='cds' and r['group']=='test'}
    e=[r for r in read('ciliate-loci.tsv') if r['key'].startswith('E-') and int(r['RNA_words'])]
    for y,txt,num,col in [(154,'Direct DNA',f"{stats['dna']:.3f}",navy),(130,'Music, 28% feedback',f"{stats['audio']:.3f}",teal),
        (50,'DNA graph',str(sum(bool(r['DNA_graph_rank']) for r in e)),navy),(26,'Music graph, 75% feedback',str(sum(bool(r['echo_rank']) for r in e)),teal)]:
        label(c,351,y,txt,13,'S',col)
        label(c,623,y,num,16,'SB',col,'right')
    label(c,351,7,'Epistylis hentscheli, 22 bp spacing',12,'SI',muted)


PANELS={'human':(human,WIDTH,180),'retrieval':(retrieval,WIDTH,157),
        'e045':(epistylis,WIDTH,214),'spacing':(spacing,WIDTH,212),
        'graphical_abstract':(graphical,650,260)}


def export_panels():
    from io import BytesIO
    for name,(draw,w,h) in PANELS.items():
        buf=BytesIO()
        c=Canvas(buf,pagesize=(w,h),invariant=1)
        c.setTitle(name.replace('_',' ').capitalize())
        c.setAuthor(BYLINE)
        draw(c)
        c.showPage()
        c.save()
        if name=='graphical_abstract':
            (HERE/'graphical_abstract.pdf').write_bytes(buf.getvalue())
        with pymupdf.open(stream=buf.getvalue(),filetype='pdf') as d:
            pix=d[0].get_pixmap(matrix=pymupdf.Matrix(5,5))
            pix.set_dpi(360,360)
            pix.save(HERE/(name+'.png'))


def table(c,block,y):
    source=[[s.strip() for s in line.strip('|').split('|')] for line in block.splitlines()]
    n=len(source[0])
    widths={2:[.76,.24],3:[.56,.22,.22],4:[.30,.37,.15,.18],5:[.32,.26,.14,.13,.15],6:[.305,.125,.152,.12,.134,.164]}[n]
    if 'Peak-matched' in block:widths=[.52,.2,.28]
    if 'Merged regions' in block:widths=[.52,.18,.30]
    widths=[WIDTH*t for t in widths]
    line(c,X,y,X+WIDTH,y,ink,1)
    for i,row in enumerate([source[0]]+source[2:]):
        ps=[para(s,'SB' if not i else 'R',9.7 if n>4 else 10.9,11.7 if n>4 else 12.7,ink,0 if source[1][k][-1]!=':' else 2) for k,s in enumerate(row)]
        h=max(p.wrap(w-10,400)[1] for p,w in zip(ps,widths))+(6 if n<5 else 5)
        a=X
        for p,w in zip(ps,widths):
            p.drawOn(c,a+5,y-(h+p.height)/2+.3)
            a+=w
        y-=h
        if i==0:line(c,X,y,X+WIDTH,y,ink,.6)
    line(c,X,y,X+WIDTH,y,ink,.8)
    return y


def page(c,body,n,total,sz,gap,supp=False,preview=False):
    y=H-52
    label(c,X,H-29,'GENOME GRID    /    '+('SUPPLEMENTARY DATA' if supp else 'RESEARCH ARTICLE'),8.6,'SB',navy)
    label(c,W-X,H-29,'DNA sonification and feature detection',9.2,'RI',muted,'right')
    line(c,X,H-37,W-X,H-37,navy,.85)
    line(c,X,36,W-X,36,muted,.55)
    label(c,X,22,'Unreviewed research manuscript     •     26 December 2026',8.5,'S',muted)
    label(c,W-X,22,('S' if supp else '')+str(n)+'   /   '+str(total),9,'SB',navy,'right')
    for block in body.strip().split('\n\n'):
        s=block.strip()
        if not s:continue
        space=gap
        if s.startswith('!['):
            fn,w,h=PANELS[s.rsplit('(',1)[-1].split('.')[0]]
            c.saveState()
            c.translate(X,y-h*WIDTH/w)
            c.scale(WIDTH/w,WIDTH/w)
            fn(c)
            c.restoreState()
            y-=h*WIDTH/w+gap
            continue
        if s.startswith('|'):
            y=table(c,s,y)-gap-1
            continue
        if s.startswith('#'):
            level,txt=s.split(' ',1)
            if level=='#':p=para(txt,'SB',23.5,26.0,ink)
            elif level=='##':p=para(txt,'SB',14.0,16.6,navy)
            else:p=para(txt,'RB',sz+1.1,sz+3,ink)
            if not preview:
                dest=f'section-{n}-{int(y)}'
                c.bookmarkHorizontalAbsolute(dest,y+8)
                c.addOutlineEntry(txt,dest,level=0)
            space=gap*.57
        elif s==BYLINE:
            p=para(s,'SB',12.8,14.6,ink)
            space=4
        elif s.startswith('Genome Grid project'):
            p=para(s,'S',9.4,12,muted)
        elif s.startswith(('**Figure','**Table')):
            p=para(s,'R',10.8,12.5,ink)
            if s.startswith('**Table'):space=5
        elif re.match(r'^\d+\. ',s):
            p=para(s,'R',11.7,14.1,text)
            p.style.leftIndent=19
            p.style.firstLineIndent=-19
            space=9
        else:
            p=para(s,'R',sz,sz*1.176,text,4)
        height=p.wrap(WIDTH,800)[1]
        y-=height
        p.drawOn(c,X,y)
        y-=space
    c.showPage()
    return y+space


def typeset(name,supp):
    from io import BytesIO
    source=HERE/(name+'.md')
    pages=source.read_text().split('<!-- page -->')
    buf=BytesIO()
    out=Canvas(buf,pagesize=(W,H),invariant=1)
    out.setTitle(source.read_text().splitlines()[0].strip('# '))
    assert BYLINE in pages[0].split('\n\n'), f'Check the byline in {source.name}'
    out.setAuthor(BYLINE)
    out.setSubject('Can musical representations of DNA help locate genomic features?')
    for idx,part in enumerate(pages,1):
        for i in range(36):
            size=12.35-.055*i
            gap=max(5.0,10-.26*i)
            scratch=Canvas(BytesIO(),pagesize=(W,H))
            y=page(scratch,part,idx,len(pages),size,gap,supp,True)
            if y>55:break
        print(name,idx,'font',round(size,2),'bottom',round(y,2))
        assert y>=50, (name,idx,y)
        page(out,part,idx,len(pages),size,gap,supp)
    out.save()
    source.with_suffix('.pdf').write_bytes(buf.getvalue())


if __name__=='__main__':
    export_panels()
    typeset('Genome-Grid',False)
    typeset('Supplementary-Data',True)
