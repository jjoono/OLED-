"""EndNote preparation for Manuscript_v4_edited_clean.docx.
1) OE_references.ris: the 49 references as an importable library file (order = reference number).
2) Manuscript_v4_endnote.docx: numbered citations replaced by EndNote temporary citations {Author, Year} and the typed
   reference list removed, so that EndNote (output style "Optics Express") rebuilds citations and bibliography.
Full author lists: looked up on Crossref / OpenAIRE (2026-12-20) where the manuscript gives "et al."; otherwise as typed.
Run from draft_1220/:  python3 make_endnote.py"""
import re, zipfile
from edit_engine import Doc, q
A = {  # full author lists for the entries that end with "et al." in the manuscript
 1: 'Reineke, Sebastian; Lindner, Frank; Schwartz, Gregor; Seidler, Nico; Walzer, Karsten; Lüssem, Björn; Leo, Karl',
 2: 'Hong, Gloria; Gan, Xuemin; Leonhardt, Céline; Zhang, Zhen; Seibert, Jasmin; Busch, Jasmin M.; Bräse, Stefan',
 3: 'Adachi, Chihaya; Baldo, Marc A.; Thompson, Mark E.; Forrest, Stephen R.',
 5: 'Schmidt, Tobias D.; Lampe, Thomas; Sylvinson M. R., Daniel; Djurovich, Peter I.; Thompson, Mark E.; Brütting, Wolfgang',
 6: 'Fu, Yan; Liu, Hao; Tang, Ben Zhong; Zhao, Zujin',
 7: 'Brütting, Wolfgang; Frischeisen, Jörg; Schmidt, Tobias D.; Scholz, Bert J.; Mayr, Christian',
 9: 'Hobson, P. A.; Wedge, S.; Wasey, J. A. E.; Sage, I.; Barnes, W. L.',
 10: 'Frischeisen, Jörg; Niu, Quan; Abdellah, Alaa; Kinzel, Jörg B.; Gehlhaar, Robert; Scarpa, Giuseppe; Adachi, Chihaya; Lugli, Paolo; Brütting, Wolfgang',
 12: 'Qu, Yue; Kim, Jongchan; Coburn, Caleb; Forrest, Stephen R.',
 13: 'Song, Jinouk; Kim, Kwon-Hyeon; Kim, Eunhye; Moon, Chang-Ki; Kim, Yun-Hi; Kim, Jang-Joo; Yoo, Seunghyup',
 14: 'Koo, Won Hoe; Jeong, Soon Moon; Araoka, Fumito; Ishikawa, Ken; Nishimura, Suzushi; Toyooka, Takehiro; Takezoe, Hideo',
 20: 'Schnitzer, I.; Yablonovitch, E.; Caneau, C.; Gmitter, T. J.; Scherer, A.',
 25: 'Eisenlohr, Johannes; Tucher, Nico; Höhn, Oliver; Hauser, Hubert; Peters, Marius; Kiefel, Peter; Goldschmidt, Jan Christoph; Bläsi, Benedikt',
 26: 'Kovačič, Milan; Samigullina, Dinara; Bouchard, Felix; Krč, Janez; Lipovšek, Benjamin; Soldera, Marcos; Lasagni, Andrés Fabián; Reineke, Sebastian; Topič, Marko',
 29: 'Mellor, A.; Tobías, I.; Martí, A.; Mendes, M. J.; Luque, A.',
 38: 'Wiesmann, Christopher; Bergenek, Krister; Linder, Norbert; Schwarz, Ulrich T.',
 43: 'Moon, Chang-Ki; Kim, Sei-Yong; Lee, Jeong-Hwan; Kim, Jang-Joo',
 44: 'Mladenovski, Saso; Hofmann, Simone; Reineke, Sebastian; Penninck, Lieven; Verschueren, Thomas; Neyts, Kristiaan',
 49: 'Ulbrich, C.; Fahr, S.; Üpping, J.; Peters, M.; Kirchartz, T.; Rockstuhl, C.; Wehrspohn, R.; Gombert, A.; Lederer, F.; Rau, U.'}
DOI = {1: '10.1038/nature08003', 2: '10.1002/adma.202005630', 5: '10.1103/PhysRevApplied.8.037001', 7: '10.1002/pssa.201228320', 10: '10.1364/OE.19.0000A7',
       11: '10.1063/1.1435422', 12: '10.1021/acsphotonics.8b00255', 13: '10.1038/s41467-018-05671-x', 14: '10.1038/nphoton.2010.7', 20: '10.1063/1.110575',
       25: '10.1364/OE.23.00A502', 26: '10.1364/OE.428021', 29: '10.1002/pip.1086', 34: '10.1109/JDT.2013.2240373', 35: '10.1063/1.339189',
       37: '10.1149/2.0271801jss', 38: '10.1002/lpor.200810053', 43: '10.1364/OE.23.00A279', 44: '10.1063/1.3576114', 47: '10.1364/OL.39.003058', 49: '10.1002/pssa.200880457'}
SPECIAL = {28: 'THES', 31: 'BOOK', 33: 'RPRT', 48: 'PAT'}
d = Doc('Manuscript_v4_edited_clean.docx'); txt = [d.lin(i) for i in range(len(d.paras))]
h = [i for i, t in enumerate(txt) if t.strip() == 'References'][0]
refs = {}
for i in range(h + 1, len(txt)):
    m = re.match(r'^(\d+)\.(?:\{x\d+\})?\s*(.*\S)\s*$', txt[i])
    if m: refs[int(m.group(1))] = (i, m.group(2))
assert sorted(refs) == list(range(1, 50)), sorted(refs)

def inv(name):                                   # "S. R. Forrest" -> "Forrest, S. R."
    name = name.strip(); parts = name.split(' ')
    k = max(j for j, p_ in enumerate(parts) if p_.endswith('.')) + 1 if any(p_.endswith('.') for p_ in parts) else len(parts) - 1
    return ' '.join(parts[k:]) + ', ' + ' '.join(parts[:k])
REC = {}; ris = []
for n in range(1, 50):
    s = refs[n][1]; ty = SPECIAL.get(n, 'JOUR')
    if n == 31: au, title, rest = s.split(', Markov')[0], 'Markov Chains and Mixing Times', ''
    else:
        m = re.match(r'^(.*?), "(.*?),?" (.*)$', s); assert m, s; au, title, rest = m.groups()
    year = re.findall(r'\((?:[A-Za-z ,]*?)?(\d{4})\)', s)[-1] if n != 48 else '2009'
    if n in A: authors = [a.strip() for a in A[n].split(';')]
    else:
        au = au.replace(', et al.', '').replace(', and ', ', ').replace(' and ', ', '); authors = [inv(a) for a in au.split(', ') if a.strip()]
    REC[n] = (authors[0].split(',')[0], year)
    L = ['TY  - ' + ty] + ['AU  - ' + a for a in authors] + ['TI  - ' + title, 'PY  - ' + year]
    if ty == 'JOUR':
        m = re.match(r'^(.*?) (\d+), (\S+?)(?:–(\S+))? \(\d{4}\)\.?$', rest)
        if n == 22: L += ['JO  - arXiv', 'SP  - arXiv:2610.12065']
        else:
            assert m, (n, rest); L += ['JO  - ' + m.group(1), 'J2  - ' + m.group(1), 'VL  - ' + m.group(2), 'SP  - ' + m.group(3)] + (['EP  - ' + m.group(4)] if m.group(4) else [])
    elif n == 28: L += ['PB  - Stanford University', 'M3  - Ph.D. thesis']
    elif n == 31: L += ['ET  - 2nd', 'PB  - American Mathematical Society']
    elif n == 33: L += ['PB  - National Bureau of Standards', 'T2  - NBS Technical Note', 'SN  - 439']
    elif n == 48: L += ['M1  - 7,631,991', 'CY  - U.S.', 'DA  - 2009/12/15']
    if n in DOI: L.append('DO  - ' + DOI[n])
    L += ['LB  - %d' % n, 'ER  - ', '']; ris += L
assert len(set(REC.values())) == 49, 'author-year not unique'
open('OE_references.ris', 'w', encoding='utf-8-sig').write('\r\n'.join(ris))
# ---- citations -> temporary citations
def expand(c):
    out = []
    for part in c.strip('[]').replace(' ', '').split(','):
        if '–' in part or '-' in part:
            a, b = re.split('[–-]', part); out += list(range(int(a), int(b) + 1))
        else: out.append(int(part))
    return out
nc = 0
for i in range(h):
    for c in sorted(set(re.findall(r'\[[0-9,–\-\s]+\]', txt[i]))):
        rep = '⟦' + '; '.join('%s, %s' % REC[n] for n in expand(c)) + '⟧'
        while c in d.lin(i):                      # one occurrence at a time; widen the context to the left until it is unique
            S = d.lin(i); k = S.find(c); j = k
            while S.count(S[j:k + len(c)]) > 1 or S[j:k].count('{') != S[j:k].count('}'): j -= 1
            d.edit(i, S[j:k + len(c)], S[j:k] + rep, allow_mixed=True); nc += 1
for n in range(1, 50):
    p = d.paras[refs[n][0]]; p.getparent().remove(p)
d.save('_tmp.docx')
zi = zipfile.ZipFile('_tmp.docx'); zo = zipfile.ZipFile('Manuscript_v4_endnote.docx', 'w', zipfile.ZIP_DEFLATED)
for it in zi.infolist():
    b = zi.read(it.filename)
    if it.filename == 'word/document.xml': b = b.decode().replace('⟦', '{').replace('⟧', '}').replace('<w:highlight w:val="yellow"/>', '').encode()
    zo.writestr(it, b)
zo.close(); import os; os.remove('_tmp.docx'); print(nc, 'citations converted;', len(REC), 'records')
for n in (3, 17, 22, 28, 31, 33, 36, 48): print(n, REC[n])
