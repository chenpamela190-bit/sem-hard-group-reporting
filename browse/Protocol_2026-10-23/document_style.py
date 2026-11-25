"""Portable Word styles for the prospective HADI protocol."""
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx_math import clean_styles

def new_doc(memo=False):
    d=Document();sec=d.sections[0]
    sec.page_width=Inches(8.5);sec.page_height=Inches(11)
    sec.top_margin=sec.bottom_margin=Inches(.85)
    sec.left_margin=sec.right_margin=Inches(.9)
    for name in ['Normal','Title','Heading 1','Heading 2','Caption']:
        st=d.styles[name];st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0)
        st.paragraph_format.page_break_before=False
        st.paragraph_format.first_line_indent=Inches(0)
    n=d.styles['Normal'];n.font.size=Pt(11.5 if memo else 12)
    n.paragraph_format.line_spacing=1.12 if memo else 1.18
    n.paragraph_format.space_after=Pt(7)
    n.paragraph_format.widow_control=True
    d.styles['Title'].font.size=Pt(16);d.styles['Title'].font.bold=True
    d.styles['Title'].paragraph_format.space_after=Pt(12)
    d.styles['Title'].paragraph_format.keep_with_next=True
    for name,size in [('Heading 1',12),('Heading 2',11.5)]:
        st=d.styles[name];st.font.size=Pt(size);st.font.bold=True
        st.paragraph_format.keep_with_next=True
        st.paragraph_format.space_before=Pt(10);st.paragraph_format.space_after=Pt(5)
    foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    r=foot.add_run();r.font.size=Pt(9)
    fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');r._r.addnext(fld)
    clean_styles(d)
    d.core_properties.author='';d.core_properties.last_modified_by=''
    d.core_properties.title='HADI framework revision' if not memo else 'HADI revision decisions and completion plan'
    d.core_properties.comments=''
    return d

def table(d,rows,widths):
    tab=d.add_table(rows=1,cols=len(rows[0]));tab.autofit=False
    for col,w in zip(tab.columns,widths):col.width=Inches(w)
    for i,row in enumerate(rows):
        cells=tab.rows[0].cells if i==0 else tab.add_row().cells
        for j,value in enumerate(row):
            c=cells[j];c.width=Inches(widths[j]);c.text=value;c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            tcpr=c._tc.get_or_add_tcPr();m=OxmlElement('w:tcMar')
            for side,v in [('top','65'),('bottom','65'),('left','85'),('right','85')]:
                x=OxmlElement('w:'+side);x.set(qn('w:w'),v);x.set(qn('w:type'),'dxa');m.append(x)
            tcpr.append(m)
            if i==0:
                sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E8EDF1');tcpr.append(sh)
            for p in c.paragraphs:
                p.paragraph_format.space_after=Pt(2);p.paragraph_format.space_before=Pt(2);p.paragraph_format.line_spacing=1.05
                for r in p.runs:r.font.size=Pt(10);r.bold=i==0
        pr=tab.rows[i]._tr.get_or_add_trPr();pr.append(OxmlElement('w:cantSplit'))
    repeat=OxmlElement('w:tblHeader');tab.rows[0]._tr.get_or_add_trPr().append(repeat)
    borders=OxmlElement('w:tblBorders')
    for k in ['top','bottom','left','right','insideH','insideV']:
        x=OxmlElement('w:'+k);x.set(qn('w:val'),'single');x.set(qn('w:color'),'D9D9D9');x.set(qn('w:sz'),'4');borders.append(x)
    tab._tbl.tblPr.append(borders)
    d.add_paragraph().paragraph_format.space_after=Pt(2)

