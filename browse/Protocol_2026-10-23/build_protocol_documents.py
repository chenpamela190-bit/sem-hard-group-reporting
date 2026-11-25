from pathlib import Path
import sys,re,json,importlib.util,hashlib
from docx.oxml import OxmlElement
from docx.shared import Pt,Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
B=Path(__file__).resolve().parent
import document_style as style
from docx_math import put,sub,sup,both,frac,run
cfg=json.loads((B/'analysis_specification.json').read_text())
core=[['Pair','K / J / N','LCA C','Proportions','Profiles','Gaussian d / LCA d']]
for s in [v for v in cfg['scenario_design'] if v['id'].startswith('G') and int(v['id'][1:])<=8]:
 c=next(v for v in cfg['scenario_design'] if v['id']=='C'+s['id'][1:])
 p='Equal' if len(set(round(x,8) for x in s['pi']))==1 else 'Rare '+str(s['pi'][0])
 core.append([s['id']+' / '+c['id'],f"{s['K']} / {s['J']} / {s['N']:,}",str(c['categories']),p,s['shape'].capitalize(),f"{s['minimum_mahalanobis_separation_per_sqrt_J']:.2f} / {c['amplitude']:.2f}"])
policies=[['Policy','Permission to report the complete hard-summary vector'],['P0','Whenever hard summaries are defined; direct fallback if unavailable.'],['P1','Normalized entropy at least .80.'],['P2','AvePP at least .70 for each of components 1 and K.'],['P3','P1 and P2, plus maximum prevalence discrepancy across all classes at most .02.'],['P4','All three observed primary discrepancies within the fixed benchmark tolerances.'],['P5','Inferential global adequacy for the fixed tolerances; evaluated only in the 8 nested configurations.'],['P6','Always direct fitted summaries; reference.'],['P3_plus','P3 plus the P4 profile and contrast checks; secondary ablation.']]
budget=[['Stage','Fixed scope','Limit or decision'],['Pilot','12 configurations × 25 = 300 datasets; 20 designated datasets with up to 999 refits each.','12 CPU hours; starts and B chosen once.'],['Basic validation','24 configurations × 500 = 12,000 datasets.','120 total CPU hours; maximum 4 workers.'],['Nested inference','8 fixed configurations × 500 = 4,000 datasets.','B = 199, 499 or 999 if projection fits; otherwise withhold inference.'],['Monte Carlo contrasts','2,000 stratified paired resamples of saved losses.','No new model fitting; fixed co-primary outcomes.'],['Completion','One LPA and one LCA empirical illustration.','Fixed selection criteria; retain small or negative findings.']]
stress=[['ID','Generator and sample','Fitted model'],['G09','G03 proportions/means/covariance; standardized independent t5 errors transformed by the covariance Cholesky factor; N = 800.','Gaussian EEE, K = 3'],['G10','G06 Gaussian generator with correlation .30; N = 800.','Gaussian EII, K = 4'],['G11','One continuous N(0,1) factor; J = 12, N = 1200; loadings equally spaced .50 to .80.','Gaussian EII, K = 3'],['G12','Same continuous factor construction; J = 9, N = 800.','Gaussian EII, K = 4'],['C09','C03 with local dependence for pairs (1,2), (4,5), (7,8); N = 800.','Local independence, K = 3'],['C10','K = 4, J = 6, three categories, rare proportions, pattern amplitude 1.25; pairs (1,2), (3,4), (5,6); N = 400.','Local independence, K = 4'],['C11','Binary indicators with a continuous N(0,1) trait; J = 12, N = 1200; intercepts as core and loadings .70 to 1.30.','Local independence, K = 3'],['C12','Three-category softmax indicators with that continuous trait; J = 9, N = 800; core category scores/intercepts.','Local independence, K = 3']]
tables={'core':(core,[.85,1.15,.65,.95,1.10,2.00]),'policies':(policies,[.9,5.8]),'budget':(budget,[1.12,3.2,2.38]),'stress':(stress,[.58,4.47,1.65])}
inline={
 'T_s':lambda:[sub('T','s')], 'D0':lambda:[sub('D','0')], 'c0':lambda:[sub('c','0')], 'cR':lambda:[sub('c','R')],
 'p_k(x)':lambda:[sub('p','k'),'(x)'], 'q_k':lambda:[sub('q','k')], 'pi_k':lambda:[sub('π','k')],
 'a_j':lambda:[sub('a','j')], 'eta_kj':lambda:[sub('η','kj')], 'S_kj':lambda:[sub('S','kj')], 'rho_kr,u':lambda:[sub('ρ','kru')], 'rho_ks,v':lambda:[sub('ρ','ksv')],
 'p_ik':lambda:[sub('p','ik')], 'mu0_K1':lambda:[sub('μ','0,K1')], 'mu0_11':lambda:[sub('μ','0,11')], 's_N':lambda:[sub('s','N')], 's0':lambda:[sub('s','0')],
 'C^J':lambda:[sup('C','J')], 'K!':lambda:['K!'],
}
inline.update({f'10^{n}':lambda n=n:[sup('10',str(n))] for n in [-4,-6,-7,-8,-9,-12,8]})
inline.update({'pi_1':lambda:[sub('π','1')],'w_c':lambda:[sub('w','c')],'v_c':lambda:[sub('v','c')], '(j/J)^2':lambda:[sup('(j/J)','2')], 'J^e':lambda:[sup('J','e')], '(cR minus c0)^2':lambda:[sup(['(',sub('c','R'),' − ',sub('c','0'),')'],'2')]})
pat=re.compile('|'.join(re.escape(k) for k in sorted(inline,key=len,reverse=True)))
def paragraph(d,t,refs=False):
 p=d.add_paragraph();start=0
 if refs:
  p.paragraph_format.left_indent=Inches(.25);p.paragraph_format.first_line_indent=Inches(-.25)
  journals=['Social Psychological and Personality Science','Journal of Statistical Software','Statistics in Medicine','The R Journal']
  j=next((j for j in journals if j in t),None)
  if j:
   before,mid,after=t.partition(j);p.add_run(before);p.add_run(mid).italic=True;p.add_run(after);return p
 for m in pat.finditer(t):
  p.add_run(t[start:m.start()]);p._p.append(put(OxmlElement('m:oMath'),inline[m.group()]()));start=m.end()
 p.add_run(t[start:]);return p

def equations(d,key):
 assert key=='truth'
 eqs=[
  [sub('T','π,k'),' = ',sub('q','k'),' − ',sub('π','0k')],
  [sub('T','μ,kj'),' = ',frac([sub('E','0'),'[',sub('X','j'),' | A(X)=k] − ',sub('μ','0kj')],sub('s','0j'))],
  [sub('T','ρ,kjc'),' = ',sub('Pr','0'),'(',sub('X','j'),'=c | A(X)=k) − ',sub('ρ','0kjc')],
  [sub('D','0'),' = ',sub(run('max',True),'s∈S'),frac(['|',sub('T','s'),'|'],sub('τ','s'))],
 ]
 for eq in eqs:
  p=d.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.space_after=Pt(5);p.paragraph_format.keep_together=True
  p._p.append(put(OxmlElement('m:oMath'),eq))

def build(source,target,title):
 d=style.new_doc(memo=True);d.core_properties.title=title
 d.styles['Normal'].font.size=Pt(11.5);d.styles['Normal'].paragraph_format.line_spacing=1.10
 if source=='technical_specification.md':
  d.styles['Normal'].font.size=Pt(11);d.styles['Normal'].paragraph_format.line_spacing=1.08;d.styles['Normal'].paragraph_format.space_after=Pt(6)
 refs=False
 for block in (B/source).read_text().strip().split('\n\n'):
  if block.startswith('# '):d.add_paragraph(block[2:],style='Title')
  elif block.startswith('## '):
   name=block[3:];d.add_paragraph(name,style='Heading 1');refs=name=='References'
   if refs:d.paragraphs[-1].paragraph_format.page_break_before=True
  elif block.startswith('{{table:'):
   key=re.fullmatch(r'\{\{table:(.+)\}\}',block)[1];rows,widths=tables[key];style.table(d,rows,widths)
  elif block.startswith('{{eq:'):equations(d,re.fullmatch(r'\{\{eq:(.+)\}\}',block)[1])
  else:
   assert '{{' not in block
   paragraph(d,block,refs)
 d.save(B/target)
 print(target,len(d.paragraphs),'paragraphs',len(d.tables),'tables')
 return B/target
if __name__=='__main__':
 paths=[build('protocol.md','HADI_Prospective_Analysis_Protocol.docx','HADI prospective analysis protocol'),build('technical_specification.md','HADI_Technical_Specification.docx','HADI simulation technical specification')]
 from zipfile import ZipFile
 from lxml import etree
 for f in paths:
  with ZipFile(f) as z:
   xml=z.read('word/document.xml');r=etree.fromstring(xml);text=' '.join(r.xpath('//*[local-name()="t"]/text()'))
   assert not any(x in text for x in ['{{','TODO','PLACEHOLDER','[CITE'])
   assert len(r.xpath('//*[local-name()="oMath"]'))>0
 print('Both DOCX structures verified.')
