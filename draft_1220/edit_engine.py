"""Edit engine for the manuscript: replaces a span of a paragraph given in a linear notation and keeps the inline
equations as objects. Changed or added text is highlighted in yellow.

Linear notation of a paragraph: plain text of ordinary runs, {mK} for the K-th inline equation of the paragraph,
{xJ} for any other element (fields, breaks, drawings).
Replacement notation: plain text (not highlighted), «text» (highlighted), {mK} (equation K of the same paragraph, which
must lie inside the replaced span), {P<i>.mK} (copy of equation K of paragraph i of the untouched document),
{S:base|sub} (new symbol with a subscript), {V:x} (new single symbol)."""
import zipfile, copy, re
from lxml import etree

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'; M = 'http://schemas.openxmlformats.org/officeDocument/2006/math'
XS = '{http://www.w3.org/XML/1998/namespace}space'
q = lambda t: '{%s}%s' % (W, t); qm = lambda t: '{%s}%s' % (M, t)


class Doc:
    def __init__(self, path):
        self.zi = zipfile.ZipFile(path); self.root = etree.fromstring(self.zi.read('word/document.xml'))
        self.pristine = copy.deepcopy(self.root)
        self.paras = list(self.root.iter(q('p'))); self.pparas = list(self.pristine.iter(q('p')))
        self.log = []
        for p in self.paras:                       # spell-check marks and page-break hints carry no content
            for e in list(p.iter(q('proofErr'))) + list(p.iter(q('lastRenderedPageBreak'))): e.getparent().remove(e)
            for r in [c for c in p if c.tag == q('r')]:          # a run that mixes tabs and text becomes one run per piece
                kids = [k for k in r if k.tag != q('rPr')]
                if len(kids) > 1 and any(k.tag == q('t') for k in kids) and any(k.tag != q('t') for k in kids):
                    rpr = r.find(q('rPr')); prev = r
                    for k in kids[1:]:
                        r.remove(k); nr = etree.Element(q('r'))
                        for an, av in r.attrib.items(): nr.set(an, av)
                        if rpr is not None: nr.append(copy.deepcopy(rpr))
                        nr.append(k); prev.addnext(nr); prev = nr

    @staticmethod
    def is_text_run(c):
        return c.tag == q('r') and all(k.tag in (q('rPr'), q('t')) for k in c) and c.find(q('t')) is not None

    def items(self, p):
        out = []; km = kx = 0
        for c in p:
            if c.tag == q('pPr'): continue
            if self.is_text_run(c): out.append(['t', c, ''.join(t.text or '' for t in c.findall(q('t')))])
            elif c.tag == qm('oMath'): out.append(['m', c, '{m%d}' % km]); km += 1
            else: out.append(['x', c, '{x%d}' % kx]); kx += 1
        return out

    def lin(self, i): return ''.join(it[2] for it in self.items(self.paras[i]))

    def pmath(self, i, k):
        ms = [c for c in self.pparas[i] if c.tag == qm('oMath')]; return copy.deepcopy(ms[k])

    def new_sub(self, base, sub):
        m = self.pmath(126, 2); ts = list(m.iter(qm('t'))); assert [t.text for t in ts] == ['N', 'mix']
        ts[0].text = base; ts[1].text = sub; return m

    def new_var(self, x):
        m = self.pmath(118, 0); ts = list(m.iter(qm('t'))); assert [t.text for t in ts] == ['n']; ts[0].text = x; return m

    @staticmethod
    def sig(run):
        rpr = run.find(q('rPr'))
        if rpr is None: return ()
        return tuple(sorted(etree.QName(c).localname + '=' + (c.get(q('val')) or '') for c in rpr
                            if etree.QName(c).localname in ('b', 'i', 'vertAlign', 'u', 'strike', 'highlight', 'color')))

    def mkrun(self, base, text, hl):
        r = etree.Element(q('r')); rpr = base.find(q('rPr'))
        if rpr is not None: r.append(copy.deepcopy(rpr))
        if hl:
            rp = r.find(q('rPr'))
            if rp is None: rp = etree.SubElement(r, q('rPr'))
            for h in rp.findall(q('highlight')): rp.remove(h)
            h = etree.Element(q('highlight')); h.set(q('val'), 'yellow')
            # schema order: highlight comes after color/sz-related elements are tolerated by Word; place before vertAlign if any
            after = ('u', 'effect', 'bdr', 'shd', 'fitText', 'vertAlign', 'rtl', 'cs', 'em', 'lang', 'eastAsianLayout', 'specVanish', 'oMath')
            nxt = [c for c in rp if etree.QName(c).localname in after]     # schema order of w:rPr: highlight precedes these
            if nxt: nxt[0].addprevious(h)
            else: rp.append(h)
        t = etree.SubElement(r, q('t')); t.text = text; t.set(XS, 'preserve'); return r

    def edit(self, i, old, new, allow_mixed=False):
        p = self.paras[i]; its = self.items(p); S = ''.join(it[2] for it in its)
        assert S.count(old) == 1, ('not unique / not found', i, old[:60], S.count(old))
        a = S.find(old); b = a + len(old)
        # split the text runs at the two boundaries
        def split_at(pos):
            off = 0
            for it in self.items(p):
                L = len(it[2])
                if off < pos < off + L:
                    assert it[0] == 't', ('boundary inside an object', i, old[:40])
                    run = it[1]; txt = it[2]; k = pos - off
                    r2 = copy.deepcopy(run)
                    for r_, s_ in ((run, txt[:k]), (r2, txt[k:])):
                        ts = r_.findall(q('t'))
                        for extra in ts[1:]: r_.remove(extra)
                        ts[0].text = s_; ts[0].set(XS, 'preserve')
                    run.addnext(r2); return
                off += L
        split_at(a); split_at(b)
        its = self.items(p); off = 0; span = []
        for it in its:
            L = len(it[2])
            if off >= a and off + L <= b and L > 0: span.append(it)
            off += L
        assert ''.join(it[2] for it in span) == old, (i, old[:40])
        assert all(it[0] != 'x' for it in span), ('span contains a non-text object', i, old[:40])
        truns = [it[1] for it in span if it[0] == 't']
        sigs = {self.sig(r) for r in truns}
        if len(sigs) > 1 and not allow_mixed: raise AssertionError(('mixed run formatting in span', i, old[:50], sigs))
        if truns: base = truns[0]
        else:
            allr = [it[1] for it in its if it[0] == 't' and self.sig(it[1]) == ()]; base = allr[0]
        maths = {it[2]: it[1] for it in span if it[0] == 'm'}
        anchor = span[0][1]; parent = anchor.getparent(); pos = parent.index(anchor)
        for it in span: parent.remove(it[1])
        # build the replacement
        toks = re.split(r'(\{[^{}]*\})', new); hl = False; els = []
        for tk in toks:
            if not tk: continue
            if tk.startswith('{') and tk.endswith('}'):
                body = tk[1:-1]
                if re.fullmatch(r'm\d+', body):
                    assert tk in maths, ('equation not in the replaced span', i, tk); els.append(maths.pop(tk))
                elif re.fullmatch(r'P\d+\.m\d+', body):
                    pi, mk = body[1:].split('.m'); els.append(self.pmath(int(pi), int(mk)))
                elif body.startswith('S:'):
                    bs, sb = body[2:].split('|'); els.append(self.new_sub(bs, sb))
                elif body.startswith('V:'): els.append(self.new_var(body[2:]))
                else: raise AssertionError(('unknown token', tk))
                continue
            for part in re.split(r'([«»])', tk):
                if part == '«': hl = True
                elif part == '»': hl = False
                elif part: els.append(self.mkrun(base, part, hl))
        for k, e in enumerate(els): parent.insert(pos + k, e)
        self.log.append((i, old, new, [k for k in maths]))

    def append(self, i, text):
        """Append highlighted plain text (not bold) to the end of paragraph i."""
        p = self.paras[i]; runs = [c for c in p if self.is_text_run(c)]; r = self.mkrun(runs[-1], text, True)
        rp = r.find(q('rPr'))
        for tag in ('b', 'bCs'):
            for e in rp.findall(q(tag)): rp.remove(e)
        p.append(r); self.log.append((i, '', '«' + text + '»', []))

    def save(self, out):
        x = etree.tostring(self.root, xml_declaration=True, encoding='UTF-8', standalone=True)
        zo = zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED)
        for it in self.zi.infolist(): zo.writestr(it, x if it.filename == 'word/document.xml' else self.zi.read(it.filename))
        zo.close()
