"""Lay out the exported report (docx) in manuscript style. Usage: build_report.py in.docx out.docx"""
import copy, sys, zipfile, shutil, tempfile, os
import docx
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH as AL
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph
from docx.text.run import Run
from lxml import etree
src, out = sys.argv[1], sys.argv[2]
d = docx.Document(src); F = 'Times New Roman'
for s in d.sections: s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(0.75)
def setfont(run, size=None, bold=None, italic=None):
    run.font.name = F
    rpr = run._r.get_or_add_rPr(); rf = rpr.find(qn('w:rFonts'))
    if rf is None: rf = OxmlElement('w:rFonts'); rpr.insert(0, rf)
    for a in ('w:ascii', 'w:hAnsi', 'w:eastAsia', 'w:cs'): rf.set(qn(a), F)
    if size: run.font.size = Pt(size)
    if bold is not None: run.font.bold = bold
    if italic is not None: run.font.italic = italic
for st in d.styles:
    try:
        if st.font is not None: st.font.name = F
    except Exception: pass
txt = lambda p: p.text.strip()
for p in list(d.paragraphs):                      # drop the date / @mention line
    if len(txt(p)) < 40 and '2026' in txt(p) and '·' in txt(p) and '02-718' not in txt(p): p._p.getparent().remove(p._p)
ps = d.paragraphs                                 # Table 1 block after 'Characteristics to note'
cap1 = next(p for p in ps if txt(p).startswith('Table 1.')); note = next(p for p in ps if txt(p).startswith('R = responders'))
char = next(p for p in ps if txt(p).startswith('Characteristics to note'))
for el in (note._p, d.tables[0]._tbl, cap1._p): char._p.addnext(el)
CAP = ('Table 1.', 'Table 2.', 'Table 3.', 'Figure 1.', 'Figure 2.', 'R = responders')
in_refs = False
for i, p in enumerate(d.paragraphs):
    t = txt(p); pf = p.paragraph_format; has_img = bool(p._p.findall('.//' + qn('w:drawing')))
    if i == 0:
        pf.alignment = AL.CENTER; pf.space_after = Pt(6)
        for r in p.runs: setfont(r, 15, True)
    elif t.startswith('02-718'):
        pf.alignment = AL.CENTER; pf.space_after = Pt(2)
        for r in p.runs: r.text = ''
        p.runs[0].text = 'Po-Kuan (Jimmy) Lee and Ziyi (Ivy) Huang'; setfont(p.runs[0], 11.5)
        q = copy.deepcopy(p._p); p._p.addnext(q); qp = Paragraph(q, p._parent)
        qp.runs[0].text = '02-718 Computational Medicine, Fall 2026 · Group 8 · Carnegie Mellon University'; setfont(qp.runs[0], 10, italic=True); qp.paragraph_format.space_after = Pt(12)
    elif 'heading' in p.style.name.lower():
        in_refs = in_refs or t == 'References'
        pf.alignment = AL.LEFT; pf.space_before = Pt(10); pf.space_after = Pt(4); pf.keep_with_next = True
        pf.page_break_before = (t == 'References')
        for r in p.runs: setfont(r, 12.5, True)
    elif has_img:
        pf.alignment = AL.CENTER; pf.space_before = Pt(4); pf.space_after = Pt(2); pf.keep_with_next = True
    elif t.startswith(CAP):
        pf.alignment = AL.JUSTIFY if t.startswith('Figure') else AL.LEFT
        pf.space_after = Pt(4) if t.startswith('Table') else Pt(8); pf.keep_with_next = t.startswith('Table')
        if t.startswith('R = responders'): pf.space_before = Pt(3)
        for r in p.runs: setfont(r, 9.5, italic=False)
        lab = t.split('.')[0] + '.'
        if t.startswith(('Table', 'Figure')) and p.runs and p.runs[0].text.startswith(lab):
            r0 = p.runs[0]; rest = r0.text[len(lab):]; r0.text = lab; r0.font.bold = True
            nr = copy.deepcopy(r0._r); r0._r.addnext(nr); n = Run(nr, p); n.text = rest; n.font.bold = False
    else:
        pf.alignment = AL.LEFT if in_refs else AL.JUSTIFY; pf.line_spacing = 1.08; pf.space_after = Pt(2 if in_refs else 5)
        for r in p.runs: setfont(r, 9.5 if in_refs else 11)
for k, wd in ((0, 6.6), (1, 6.9)):
    sh = d.inline_shapes[k]; rr = sh.height / sh.width; sh.width = Inches(wd); sh.height = int(Inches(wd) * rr)
def border(el, name, sz):
    b = OxmlElement('w:' + name); b.set(qn('w:val'), 'single' if sz else 'nil'); b.set(qn('w:sz'), str(sz)); b.set(qn('w:space'), '0'); b.set(qn('w:color'), '000000'); el.append(b)
WIDTHS = [[1.25, 0.85, 1.75, 0.75, 2.4], [0.8, 1.9, 0.5, 0.75, 0.8, 0.8, 0.65, 0.7], [1.5, 1.4, 1.35, 1.35, 1.4]]
for t, widths in zip(d.tables, WIDTHS):
    t.autofit = False; tblPr = t._tbl.tblPr
    w = tblPr.find(qn('w:tblW')); w.set(qn('w:w'), str(int(sum(widths) * 1440))); w.set(qn('w:type'), 'dxa')
    for gc, wd in zip(t._tbl.tblGrid.findall(qn('w:gridCol')), widths): gc.set(qn('w:w'), str(int(wd * 1440)))
    for e in tblPr.findall(qn('w:tblBorders')): tblPr.remove(e)
    tb = OxmlElement('w:tblBorders')
    for nm, sz in (('top', 12), ('left', 0), ('bottom', 12), ('right', 0), ('insideH', 0), ('insideV', 0)): border(tb, nm, sz)
    tblPr.append(tb)
    for ri, row in enumerate(t.rows):
        row._tr.get_or_add_trPr().insert(0, OxmlElement('w:cantSplit'))
        for c, wd in zip(row.cells, widths):
            c.width = Inches(wd); tcPr = c._tc.get_or_add_tcPr()
            for e in tcPr.findall(qn('w:tcBorders')) + tcPr.findall(qn('w:shd')): tcPr.remove(e)
            tcb = OxmlElement('w:tcBorders')
            if ri == 0: border(tcb, 'top', 12); border(tcb, 'bottom', 6)
            elif ri == len(t.rows) - 1: border(tcb, 'bottom', 12)
            for nm in ('left', 'right'): border(tcb, nm, 0)
            tcPr.append(tcb)
            for p in c.paragraphs:
                p.paragraph_format.alignment = AL.LEFT; p.paragraph_format.space_before = Pt(2); p.paragraph_format.space_after = Pt(2)
                p.paragraph_format.keep_with_next = ri < len(t.rows) - 1
                for r in p.runs: setfont(r, 9.5, bold=True if ri == 0 else None)
    nxt = t._tbl.getnext()                        # breathing room after each table
    if nxt is not None and nxt.tag == qn('w:p'): Paragraph(nxt, t._parent).paragraph_format.space_before = Pt(8)
for s in d.sections:
    fp = s.footer.paragraphs[0]; fp.alignment = AL.CENTER
    for r in list(fp.runs): r._r.getparent().remove(r._r)
    run = fp.add_run()
    for tp, tx in (('begin', None), (None, 'PAGE'), ('end', None)):
        if tp: fc = OxmlElement('w:fldChar'); fc.set(qn('w:fldCharType'), tp); run._r.append(fc)
        else: it = OxmlElement('w:instrText'); it.text = tx; run._r.append(it)
    setfont(run, 9.5)
tmp = out + '.tmp.docx'; d.save(tmp)
# repair element order in styles.xml (the exporter writes pBdr/shd out of schema order)
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
order = ['pStyle','keepNext','keepLines','pageBreakBefore','framePr','widowControl','numPr','suppressLineNumbers','pBdr','shd','tabs','suppressAutoHyphens','kinsoku','wordWrap','overflowPunct','topLinePunct','autoSpaceDE','autoSpaceDN','bidi','adjustRightInd','snapToGrid','spacing','ind','contextualSpacing','mirrorIndents','suppressOverlap','jc','textDirection','textAlignment','textboxTightWrap','outlineLvl','divId','cnfStyle','rPr','sectPr','pPrChange']
zin = zipfile.ZipFile(tmp); zout = zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED)
for it in zin.infolist():
    if it.filename.endswith('/'): continue
    data = zin.read(it.filename)
    if it.filename == 'word/styles.xml':
        root = etree.fromstring(data)
        for pPr in root.iter(W + 'pPr'):
            for k in sorted(list(pPr), key=lambda e: order.index(etree.QName(e).localname) if etree.QName(e).localname in order else 99): pPr.append(k)
        data = etree.tostring(root, xml_declaration=True, encoding='UTF-8', standalone=True)
    zout.writestr(it, data)
zout.close(); os.remove(tmp)
