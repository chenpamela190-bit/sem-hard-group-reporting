"""Structured editable OMML for the manuscript's displayed equations."""
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

def run(text,normal=False):
    a=OxmlElement('m:r');pr=OxmlElement('m:rPr')
    if normal:
        sty=OxmlElement('m:sty');sty.set(qn('m:val'),'p');pr.append(sty)
        nor=OxmlElement('m:nor');nor.set(qn('m:val'),'1');pr.append(nor)
    a.append(pr);t=OxmlElement('m:t');t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=text;a.append(t)
    return a

def put(parent,parts):
    if not isinstance(parts,(list,tuple)):parts=[parts]
    for p in parts:parent.append(run(p) if isinstance(p,str) else p)
    return parent

def sub(base,index):
    a=OxmlElement('m:sSub');put(OxmlElement('m:e'),[]) # reserve explicit children
    e=put(OxmlElement('m:e'),base);s=put(OxmlElement('m:sub'),index);a.extend([e,s]);return a
def sup(base,index):
    a=OxmlElement('m:sSup');a.extend([put(OxmlElement('m:e'),base),put(OxmlElement('m:sup'),index)]);return a
def both(base,index,power):
    a=OxmlElement('m:sSubSup');a.extend([put(OxmlElement('m:e'),base),put(OxmlElement('m:sub'),index),put(OxmlElement('m:sup'),power)]);return a
def frac(top,bottom):
    a=OxmlElement('m:f');a.extend([put(OxmlElement('m:num'),top),put(OxmlElement('m:den'),bottom)]);return a
def summ(index,upper,body):
    a=OxmlElement('m:nary');pr=OxmlElement('m:naryPr');ch=OxmlElement('m:chr');ch.set(qn('m:val'),'∑');pr.append(ch)
    loc=OxmlElement('m:limLoc');loc.set(qn('m:val'),'undOvr');pr.append(loc);a.append(pr)
    a.extend([put(OxmlElement('m:sub'),index),put(OxmlElement('m:sup'),upper),put(OxmlElement('m:e'),body)]);return a
def absolute(body):
    a=OxmlElement('m:d');pr=OxmlElement('m:dPr')
    for name in ['begChr','endChr']:
        ch=OxmlElement('m:'+name);ch.set(qn('m:val'),'|');pr.append(ch)
    a.append(pr);a.append(put(OxmlElement('m:e'),body));return a
def bar(body):
    a=OxmlElement('m:bar');pr=OxmlElement('m:barPr');pos=OxmlElement('m:pos');pos.set(qn('m:val'),'top');pr.append(pos);a.append(pr);a.append(put(OxmlElement('m:e'),body));return a
def maxop(index):return sub(run('max',True),index)
def meanvar(letter,power='H'):return both(letter,'kj',power)
def pi(power='H'):return both('π','k',power)
def delta_mu():return ['Δ',sub('μ','kj')]
def gap_scaled():return frac(absolute(delta_mu()),sub('s','j'))
def andtext():return run('     and     ',True)

def equation(text):
    if text.startswith('πᴴ'):
        expr=[pi(),' = ',frac('1','N'),summ('i=1','N',sub('h','ik')),andtext(),pi('W'),' = ',frac('1','N'),summ('i=1','N',sub('p','ik'))]
    elif text.startswith('μᴴ'):
        def mu(power,weight):return [meanvar('μ',power),' = ',frac(summ('i=1','N',[sub(weight,'ik'),sub('x','ij')]),summ('i=1','N',sub(weight,'ik')))]
        expr=mu('H','h')+[andtext()]+mu('W','p')
    elif text.startswith('Δπ'):
        expr=['Δ',sub('π','k'),' = ',pi(),' − ',pi('W'),andtext()]+delta_mu()+[' = ',meanvar('μ','H'),' − ',meanvar('μ','W')]
    elif text.startswith('P ='):
        expr=['P = ',maxop('k'),absolute(['Δ',sub('π','k')]),andtext(),sub('P',run('rel',True)),' = ',maxop('k'),frac(absolute(['Δ',sub('π','k')]),pi('W'))]
    elif text.startswith('M ='):
        expr=['M = ',frac('1','KJ'),summ('k=1','K',summ('j=1','J',gap_scaled())),andtext(),sub('M',run('max',True)),' = ',maxop('kj'),gap_scaled()]
    elif text.startswith('B(q,m)'):
        body=[sub('q','k'),sup(['(',frac([sub('m','kj'),' − ',sub(bar('x'),'j')],sub('s','j')),')'],'2')]
        expr=['B(q,m) = ',frac('1','J'),summ('j=1','J',summ('k=1','K',body))]
    elif text.startswith('S_abs'):
        expr=[sub('S',run('abs',True)),' = ',sup('B','H'),' − ',sup('B','W'),andtext(),sub('S',run('rel',True)),' = ',frac([sup('B','H'),' − ',sup('B','W')],sup('B','W'))]
    elif text.startswith('P ≤'):
        expr=['P ≤ U = ',frac('1','N'),summ('i=1','N',['(1 − ',maxop('k'),sub('p','ik'),')'])]
    elif text.startswith('|Δμ'):
        expr=[gap_scaled(),' ≤ ',frac([maxop('i'),sub('x','ij'),' − ',sub(run('min',True),'i'),sub('x','ij')],sub('s','j')),sub(run('TV',True),'k')]
    elif text.startswith('Tᴴ'):
        expr=[sup('T','H'),' − ',sup('T','0'),' = (',sup('T','H'),' − ',sup('T','W'),') + (',sup('T','W'),' − ',sup('T','0'),')']
    else:raise ValueError('Unknown equation: '+text)
    return put(OxmlElement('m:oMath'),expr)

def clean_styles(d):
    for name in ['Normal','Title','Title Char','Heading 1','Heading 1 Char','Heading 2','Heading 2 Char','Caption']:
        try:style=d.styles[name]
        except KeyError:continue
        for el in list(style.element.iter()):
            if el.tag==qn('w:pBdr'):
                el.getparent().remove(el);continue
            if el.tag==qn('w:color'):
                el.set(qn('w:val'),'000000')
                for attr in ['themeColor','themeShade','themeTint']:
                    el.attrib.pop(qn('w:'+attr),None)
            if el.tag==qn('w:rFonts'):
                for attr in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:
                    el.attrib.pop(qn('w:'+attr),None)
