"""Korean draft of Supplement 1 for the manuscript of 2026-12-20 (draft_1220/Manuscript_v2.docx).
The text follows the redrawn figures of the main text, has no figure of its own (the pass-resolved angular
distribution is the figure of Ref. [22] and is not reused), keeps only the numbers that the argument needs, and replaces the
tables of results by two short tables (device stacks, structure library). Numbers are Python results (selectivity/,
labdev/) and are to be re-checked against the author's recalculation.
Run from draft_1220/:  python3 build_supplement_ko.py   ->  Supplement_v1_KO.docx
Inline notation in the strings below: *x* italic, _{x} subscript, ^{x} superscript, **x** bold."""
import re
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

LATIN, KOREAN = 'Times New Roman', '맑은 고딕'
doc = Document()
for s in doc.sections:
    s.left_margin = s.right_margin = Cm(2.5); s.top_margin = s.bottom_margin = Cm(2.5)
st = doc.styles['Normal']; st.font.name = LATIN; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'), KOREAN)
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.25

TOK = re.compile(r'(\*\*[^*]+\*\*|\*[^*]+\*|_\{[^{}]*\}|\^\{[^{}]*\})')


def runs(par, text, size=None, bold=False, sub=False, sup=False):
    for tk in TOK.split(text):
        if not tk: continue
        if tk.startswith('**'): r = par.add_run(tk[2:-2]); r.bold = True
        elif tk.startswith('*'): r = par.add_run(tk[1:-1]); r.italic = True; r.bold = bold
        elif tk.startswith('_{'): runs(par, tk[2:-1], size, bold, sub=True); continue
        elif tk.startswith('^{'): runs(par, tk[2:-1], size, bold, sup=True); continue
        else: r = par.add_run(tk); r.bold = bold
        r.font.name = LATIN; r._element.rPr.rFonts.set(qn('w:eastAsia'), KOREAN)
        if size: r.font.size = Pt(size)
        if sub: r.font.subscript = True
        if sup: r.font.superscript = True


def P(text, align=WD_ALIGN_PARAGRAPH.JUSTIFY, size=None, bold=False, after=None, keep=False):
    p = doc.add_paragraph(); p.alignment = align; runs(p, text, size, bold)
    if after is not None: p.paragraph_format.space_after = Pt(after)
    if keep: p.paragraph_format.keep_with_next = True
    return p


def H(text):
    p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(14); p.paragraph_format.space_after = Pt(6); p.paragraph_format.keep_with_next = True
    runs(p, text, 12, True); return p


def EQ(text, num):
    p = doc.add_paragraph(); p.paragraph_format.tab_stops.add_tab_stop(Cm(8.0), WD_TAB_ALIGNMENT.CENTER); p.paragraph_format.tab_stops.add_tab_stop(Cm(16.0), WD_TAB_ALIGNMENT.RIGHT)
    runs(p, '\t' + text + '\t(' + num + ')'); return p


def T(header, rows, widths):
    t = doc.add_table(rows=1 + len(rows), cols=len(header)); t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.autofit = False
    for j, h in enumerate(header):
        c = t.rows[0].cells[j]; c.width = Cm(widths[j]); c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; runs(c.paragraphs[0], h, 10, True)
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = t.rows[i + 1].cells[j]; c.width = Cm(widths[j]); c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER if j else WD_ALIGN_PARAGRAPH.LEFT; runs(c.paragraphs[0], v, 10)
    for r_i, row in enumerate(t.rows):                         # three horizontal rules only (top, below the header, bottom)
        for c in row.cells:
            c.paragraphs[0].paragraph_format.space_after = Pt(2); c.paragraphs[0].paragraph_format.space_before = Pt(2); c.paragraphs[0].paragraph_format.line_spacing = 1.0
            b = OxmlElement('w:tcBorders')
            for side in ('top', 'bottom', 'left', 'right'):
                e = OxmlElement('w:' + side); on = (side == 'top' and r_i in (0, 1)) or (side == 'bottom' and r_i == len(t.rows) - 1)
                e.set(qn('w:val'), 'single' if on else 'nil'); e.set(qn('w:sz'), '8' if (side == 'top' and r_i == 0) or side == 'bottom' else '4'); e.set(qn('w:space'), '0'); e.set(qn('w:color'), '000000'); b.append(e)
            c._tc.get_or_add_tcPr().append(b)
    for g, wd in zip(t._tbl.tblGrid.findall(qn('w:gridCol')), widths): g.set(qn('w:w'), str(int(wd / 2.54 * 1440)))   # column widths
    for row in t.rows[:-1]:                                                                                     # keep the table on one page
        for c in row.cells: c.paragraphs[0].paragraph_format.keep_with_next = True
    doc.add_paragraph().paragraph_format.space_after = Pt(2); return t


# ----------------------------------------------------------------------------------------------------------- title
P('**보충 자료 1: 유기발광다이오드의 광추출에서 각도 혼합이 갖는 상반성 한계**', WD_ALIGN_PARAGRAPH.LEFT, 14, after=8)
P('이 보충 자료에서는 모델의 세부 사항(S1절), 소자와 구조(S2절), 축약 모델의 정확도와 한계(S3절), 혼합 위치에 관한 추가 결과(S4절), 에텐듀 한계와 상한(S5절), 제작한 소자(S6절)를 다룬다. 본문의 참고문헌은 “본문 참고문헌 [*n*]”으로 인용하였고, S가 붙지 않은 식과 그림의 번호는 본문의 것이다.')

# ----------------------------------------------------------------------------------------------------------- S1
H('S1. 모델의 세부 사항')
P('**각도 범위.** 90°에 가까운 각도에는 에텐듀가 거의 없지만, 이 범위의 빛이 *λ*_{2}를 좌우할 수 있다. 따라서 *λ*_{2}, *N*_{mix}, *p*_{∞}는 *θ* < 85°의 범위에서 계산하였고, 나머지 양은 전체 각도 범위에서 계산하였다. 이때 제외되는 에텐듀는 전체의 1% 미만이다. 한편 *ξ*는 이 범위에 따라 달라지며, 반구형 MLA의 경우 85°까지 계산하면 0.47이고 전체 범위에서는 0.31이다. 반면 축약 모델의 오차는 이 범위에 의존하지 않았다.')
P('**완전 혼합에서의 탈출 확률.** 식 (4)를 *θ*_{*i*}에 대해 더하면, 균일한 복사휘도로 입사한 빛이 처음 반사된 뒤의 분포 *q*를 얻는다.', keep=True)
EQ('*q*(*θ*) = *g*(*θ*)[1 − *B*_{T}(*θ*)]/(1 − *p*)', 'S1')
P('이 분포는 구조가 빛을 어떻게 섞는지와 무관하다. 여기에 *B*_{T}를 곱해 더하면 식 (5)의 탈출 확률이 된다.', keep=True)
EQ('*p*_{mix} = Σ_{*θ*} *q* *B*_{T} = (*p* − ⟨*B*_{T}^{2}⟩)/(1 − *p*) = *p* − *σ*_{*p*}^{2}/(1 − *p*)', 'S2')
P('여기서 ⟨·⟩는 *g*(*θ*)로 가중한 평균이고, *σ*_{*p*}^{2} = ⟨*B*_{T}^{2}⟩ − *p*^{2}을 이용하였다. 완전 혼합에서는 되돌아온 빛이 패스마다 *u* = *q* *R*_{LED}의 분포로 다시 입사한다. 따라서 식 (2)의 급수는 등비급수가 되고, 그 합이 식 (7)이다.')
P('식 (7)은 완전 혼합의 기준값이며 상한이 아니라는 점에 유의해야 한다. *B*_{T}(*θ*)가 같더라도 식 (4)를 만족하는 반사 행렬은 여러 개 있을 수 있기 때문이다. 실제로 물결 표면 두 개에서는 *η*_{sta}가 *η*_{mix}보다 조금 높았으며, 그 차이는 0.4 pp 이내였다.')
P('**두 번째 패스.** 균일한 복사휘도와 각도에 무관한 소자 반사율을 가정하면, 38개 구조 모두에서 두 번째 패스의 탈출 확률은 *p*_{mix}와 일치하였다. 실제 소자에서는 기판으로 전달되는 빛의 각도 분포와 *R*_{LED}(*θ*)가 이 가정과 다르므로 두 값이 정확히 같지는 않다. 예를 들어 Al 소자의 반구형 MLA에서 두 번째 패스의 탈출 확률은 0.93*p*이고, *p*_{mix}는 0.90*p*이다.')
P('**수치 검증.** 광선의 수, 구조의 무작위 구현, 슈퍼셀의 크기, 각도 구간의 폭, 그리고 광선 추적으로 얻은 행렬의 대칭화 여부를 바꾸어도 *η*_{sta}의 변화는 0.4 pp 미만이었다. 두 편광을 따로 계산한 경우에도 완전 혼합의 이득은 같은 범위 안에서 일치하였다.')

# ----------------------------------------------------------------------------------------------------------- S2
H('S2. 소자와 구조')
P('**소자.** 계산에 사용한 세 가지 소자 스택을 표 S1에 정리하였다. 세 소자의 발광층은 모두 TCTA:B3PyMPM:Ir(dmppy-ph)_{2}tmd (25 nm)이고, 기판은 유리(*n* = 1.51)이다. 저손실 소자는 본문 참고문헌 [22]의 구조를 따른다.')
P('**표 S1.** 계산에 사용한 소자 스택과 *λ* = 550 nm에서의 왕복 손실', WD_ALIGN_PARAGRAPH.LEFT, 10, after=3, keep=True)
T(['소자', '음극', 'B3PyMPM', '정공수송층', 'ITO', '*A*′'],
  [['Al', 'Al 100 nm', '61.3 nm', 'TCTA 10 nm / TAPC 97.5 nm', '150 nm', '0.167'],
   ['Ag', 'Ag 100 nm', '61.3 nm', 'TCTA 10 nm / TAPC 97.5 nm', '150 nm', '0.044'],
   ['저손실', 'Ag 100 nm', '200 nm', 'TAPC 180 nm', '50 nm', '0.026']], [2.0, 2.4, 2.2, 5.2, 1.8, 1.6])
P('**구조.** 구조 라이브러리는 표 S2의 38개 구조로 이루어져 있다. MLA와 물결 표면은 기판과 굴절률이 같은 매질과 공기 사이의 높이 분포로 정의하였다. 육각 배열 MLA는 S5절의 최적화에서 얻은 반구형 렌즈와 자유형 렌즈로, 전체 EQE 또는 특정 각도 범위의 EQE를 목표로 최적화한 것이다. 랜덤 MLA는 6 × 6 슈퍼셀 안에서 렌즈의 모양, 높이, 위치 가운데 하나를 무작위로 바꾼 것이다. 물결 표면은 가우스 상관을 가지는 높이 분포이고, 산란층은 평면 계면 아래에 놓인 흡수가 없는 Henyey–Greenstein(HG) 층이다.')
P('**표 S2.** 구조 라이브러리', WD_ALIGN_PARAGRAPH.LEFT, 10, after=3, keep=True)
T(['종류', '개수', '바꾼 변수'],
  [['평면 계면', '1', '–'],
   ['HG 산란층', '6', '*g*_{HG} (0–0.9), *τ*∗ (0.25–4)'],
   ['반구형 MLA (육각 배열)', '5', '최적화 목표 (전체 EQE, 네 각도 범위의 EQE)'],
   ['자유형 MLA (육각 배열)', '4', '최적화 목표 (전체 EQE, 세 각도 범위의 EQE)'],
   ['랜덤 MLA', '17', '렌즈의 모양 (6), 높이 (3), 위치 (8)'],
   ['물결 표면', '5', 'rms 기울기 (0.2–1.5)']], [5.0, 1.6, 8.6])
P('**본문 그림에 사용한 구조.** 그림 1(c), 1(e), 1(f)의 물결 표면은 rms 기울기가 1.0인 구조이고, 랜덤 MLA는 렌즈의 모양을 가장 크게 무작위화한 구조이다. 그림 1(d)와 1(f)의 산란층은 *g*_{HG} = 0.8, *τ*∗ = 1인 층이다. 그림 5(a)와 5(b)의 산란층은 *g*_{HG} = 0.8인 층이고, 랜덤 MLA는 렌즈 모양의 무작위도가 0.2인 구조이다. 이 그림들의 반구형 MLA와 자유형 MLA는 전체 EQE를 목표로 최적화한 구조이다.')

# ----------------------------------------------------------------------------------------------------------- S3
H('S3. 축약 모델의 정확도와 한계')
P('**파장과 방위각.** 그림 3(a)와 3(b)는 *λ* = 550 nm에서의 결과이다. 500 nm와 600 nm를 포함한 342개의 경우(38개 구조, 세 소자, 세 파장)에서도 축약 모델의 오차는 같은 수준이었다. 또한 방위각 평균을 하지 않은 다중 패스 광선 추적의 결과는 식 (2)의 급수와 0.6 pp 이내에서 일치하였다.')
P('**추가한 구조.** 모델을 확정한 뒤에 21개의 구조를 추가하였다[그림 3(c)]. 곡면 구조는 구면 캡, 범프, 고리 모양의 물결이고, 각진 구조는 원뿔, 피라미드, 프리즘 격자이다.')
P('**가약 행렬.** 옆면의 각도가 45°인 원뿔, 피라미드, 프리즘은 수직에 가깝게 입사한 빛을 같은 각도 범위로 되돌려 보낸다. 이 경우 *M*은 가약 행렬이고 *λ*_{2} = 1이 되어, 축약 모델은 빛이 전혀 섞이지 않는다고 예측하며, 그 결과 오차가 가장 크다[그림 3(c)].')
P('**느린 모드.** 옆면의 각도가 60°인 원뿔에서는 *λ*_{2}가 1에 가깝지만, 이 느린 모드에 실리는 빛은 적다. 이를 확인하기 위해, 처음 되돌아온 빛이 정상 분포에서 벗어난 부분을 *M*의 고유모드로 전개하고 그 비중으로 고윳값을 평균한 유효 고윳값을 정의하였다.', keep=True)
EQ('*λ*_{eff} = Σ_{*j* ≥ 2} *a*_{*j*}^{2} *λ*_{*j*} / Σ_{*j* ≥ 2} *a*_{*j*}^{2}', 'S3')
P('여기서 *a*_{*j*}는 *j*번째 고유모드의 전개 계수이다. *m* = 1 − *λ*_{eff}로 두면 이 구조의 오차는 14 pp에서 1 pp 미만으로 줄어든다. 그러나 이 경우 라이브러리 구조의 최대 오차는 오히려 커졌고, *λ*_{2}와 *λ*_{eff}의 차이로 오차를 미리 예측할 수도 없었다. 따라서 본문에서는 *λ*_{2}를 그대로 사용하였다.')
P('**특정 방향으로의 반사.** 각진 구조는 반사한 빛을 *g*(1 − *B*_{T})에 비례하게 퍼뜨리지 않고 몇 개의 방향으로 보낸다. 옆면의 각도가 30°인 원뿔이 그 예로, *λ*_{2}와 *λ*_{eff}가 거의 같은데도 오차가 남는다.')

# ----------------------------------------------------------------------------------------------------------- S4
H('S4. 혼합 위치에 관한 추가 결과')
P('**소자에서의 혼합.** 소자의 반사 행렬 *D*(*θ*_{*i*}, *θ*_{*r*})는 에너지 보존에 의해 각 행의 합이 *R*_{LED}(*θ*_{*i*})이어야 하고, 상반성에 의해 *g*(*θ*_{*i*})*D*(*θ*_{*i*}, *θ*_{*r*}) = *g*(*θ*_{*r*})*D*(*θ*_{*r*}, *θ*_{*i*})를 만족해야 한다. 반사된 빛의 분포가 입사각에 의존하지 않는 완전 혼합에서 이 두 조건을 만족하는 행렬은 식 (9) 하나뿐이다. 본 연구의 세 소자에서는 *R*_{LED}와 *B*_{T}의 상관이 약하여, 모든 구조에서 *p*_{D}와 *p*의 차이가 0.01 미만이었다. 반대의 예로, 얇은 Ag 음극(20 nm)을 가지는 전면 발광 소자는 미세공진기 효과가 강해서 탈출 원뿔 안에서 흡수가 가장 크다. 이 경우 *p*_{D}는 *p*보다 약 11% 낮으며, 소자에서의 혼합도 불이익을 받는다.')
P('**산란층.** 평면 계면 아래에 최적의 산란층(*g*_{HG} = 0.9, *τ*∗ = 0.5)을 두면, 평면 계면과 이상적 혼합층 사이의 *η*_{sta} 차이 가운데 Al 소자에서는 92%, Ag 소자에서는 97%, 저손실 소자에서는 99%가 회복된다. 한편 반구형 MLA 아래에 얇은 산란층을 두면 *η*_{sta}가 변하지 않았고, 두꺼운 산란층을 두면 *η*_{sta}가 감소하였다.')
P('**파장.** 탈출 계면에서의 완전 혼합이 큰 이득을 주는 것은, 소자가 구조의 *B*_{T}(*θ*)가 낮은 각도로 빛을 보내는 경우뿐이다. 예를 들어 *λ* = 500 nm에서 반구형 MLA의 첫 패스 탈출 확률은 Al 소자에서 0.36, Ag 소자에서 0.33으로 *p*(0.42)보다 낮다. 이때에는 완전 혼합의 이득이 크며(본문 4.2절), 가장 좋은 랜덤 MLA는 이 가운데 절반 이상을 실제로 얻는다. 반면 스펙트럼 전체로 가중하면 이 이득은 세 소자 모두에서 약 2 pp 이하이다.')
P('**렌즈의 무작위화.** 렌즈의 모양을 무작위화하는 효과는 축약 모델을 이용하여 두 부분으로 나눌 수 있다. Al 소자(*λ* = 550 nm)에서 렌즈의 모양을 가장 크게 무작위화한 경우, 혼합이 빨라지는 효과만으로는 *η*_{sta}가 약 1 pp 증가하지만, *B*_{T}(*θ*)가 달라지는 효과만으로는 약 2 pp 감소한다. 후자는 *σ*_{*p*}^{2}이 커져서 *p*_{mix}가 0.38에서 0.36으로 낮아지기 때문이다. 그 결과 전체 급수로 계산한 *η*_{sta}는 약 1 pp 감소한다. 반면 *λ* = 500 nm에서는 혼합이 빨라지는 효과가 더 커서 *η*_{sta}가 증가한다(본문 4.4절).')
P('**굴절률이 다른 매질과 광 포획.** 그림 2(e)의 기호는 광선 추적으로 얻은 탈출 계면을 같은 슬랩에 적용한 결과이다. *n*_{slab} = 1.51에서 반구형 MLA와 기울기가 큰 물결 표면의 효율은 뒷면 반사체에서 빛을 섞는 경우와 3 pp 이내로 가까웠고, 기울기가 작은 물결 표면의 효율은 이보다 낮았다. 또한 같은 계면을 약하게 흡수하는 슬랩의 앞면에 두고, 손실이 없는 뒷면 반사체와 수직에 가까운 입사광을 가정하여 광 포획을 계산하였다. 이 경우 앞면에서 반사된 빛을 완전히 섞더라도 광 경로의 증가는 램버시안 뒷면 반사체를 사용한 경우를 넘지 못하였으며, 이는 굴절률 3.5까지 마찬가지였다.')

# ----------------------------------------------------------------------------------------------------------- S5
H('S5. 에텐듀 한계와 상한')
P('**에텐듀 한계.** 수동 구조가 한 번의 패스에서 투과시킬 수 있는 빛의 양은, 기판 안에서 복사휘도가 높은 각도부터 탈출 원뿔의 에텐듀를 채웠을 때의 값을 넘을 수 없다(본문 참고문헌 [46,47]). 이 한계는 균일한 복사휘도에서 1/*n*^{2} = 0.439이고, Al 소자(*λ* = 550 nm)의 첫 패스 분포에서는 0.540이다.')
P('**상한의 계산.** 그림 5(c)의 상한은 0 ≤ *B*_{T}(*θ*) ≤ 1과 Σ_{*θ*} *g* *B*_{T} ≤ 1/*n*^{2}의 조건에서 *B*_{T}(*θ*)를 수치적으로 최적화하여 얻었다. 각도에 무관한 경우에는 *B*_{T} = 1/*n*^{2}로 두었다. 각도 선택적인 경우에는 식 (7)을 최대화하였고, 이상적 혼합층과 결합한 경우에는 되돌아온 빛이 패스마다 *g*에 비례하게 분포한다고 두고 같은 급수를 최대화하였다. 왕복 손실은 Al 소자의 1 − *R*_{LED}(*θ*)에 모든 각도에서 같은 배수를 곱하여 바꾸었다. 여기서 *B*_{T}(*θ*)는 자유롭게 정할 수 있다고 가정한 것이며, 특정 구조를 뜻하지 않는다. Al 소자에서 최적의 *B*_{T}(*θ*)가 주는 첫 패스 탈출 확률은 탈출 계면에서 섞는 경우 0.48이고, 이상적 혼합층과 결합한 경우에는 에텐듀 한계인 0.54에 이른다.')
P('**자유형 렌즈의 최적화.** 13개의 변수(렌즈 단면의 스플라인, 높이, 두 수송층의 두께)를 가지는 축대칭 자유형 렌즈와 3개의 변수를 가지는 반구형 렌즈를 각각 최적화하여 비교하였다. 계산에는 제작한 소자로 검증한 광선 추적을 사용하였다(본문 참고문헌 [17,18]). 가장 좋은 자유형 렌즈의 전체 EQE는 가장 좋은 반구형 렌즈보다 1.3% 높았고, 네 번의 독립적인 탐색에서 이 차이는 0.5–1.3%였다.')

# ----------------------------------------------------------------------------------------------------------- S6
H('S6. 제작한 소자')
P('**소자와 렌즈.** 녹색 소자의 목표 구조는 ITO (150 nm)/TAPC (105 nm)/TCTA (10 nm)/TCTA:B3PyMPM:Ir(ppy)_{2}acac (25 nm)/B3PyMPM (42 nm)/LiF (1 nm)/Al (100 nm)이다. 자유형 렌즈의 모양은 두 발광체에서 서로 다르다. 주황 소자에는 높이가 반지름의 약 2.5배인 렌즈를 사용하였고, 녹색 소자에는 반지름이 10.2 µm이고 높이가 14 µm인 컵 모양의 렌즈를 사용하였다.')
P('**측정 배치.** 소자는 기판과 같은 크기의 보조 Al 반사판을 소자 뒤쪽(빛이 나가는 면의 반대쪽)에 약 70 µm의 공기층을 두고 놓은 상태에서 측정하였다. 따라서 Al 음극이 없는 영역을 지나 뒤쪽으로 빠져나간 빛은 이 반사판에서 반사되어 기판으로 되돌아온다.')
P('**광선 추적.** 그림 6의 계산 결과는 실제 소자의 배치를 반영한 광선 추적으로 얻었다. 이 계산에는 화소, Al로 덮인 영역, 덮이지 않은 영역 각각의 반사율과 방위각을 구분한 렌즈의 BSDF를 사용하였고, 결과는 렌즈 격자의 방향과 측정 배치에 대해 평균하였다. Al로 덮이지 않은 영역의 반사율에는 공기층과 보조 반사판의 반사를 포함하였다. 보조 반사판을 포함하지 않으면 MLA 소자의 각도 인자가 측정값보다 낮게 계산되며, 그 차이는 자유형 MLA에서 가장 컸다.')
P('**녹색 소자의 두께.** 녹색 소자를 증착할 당시에는 유기층의 툴링 팩터가 정확하지 않았으므로, 실제 두께가 목표한 값과 다를 수 있다. 실제로 목표 두께로 계산한 각도 분포는 MLA가 없는 소자의 측정 결과보다 좁았다. 이에 B3PyMPM의 증착량이 목표보다 많았다고 보고, 그 배수를 MLA가 없는 소자의 각도 분포에 맞추어 정하였다. 그 결과 B3PyMPM 층의 두께는 60 nm이고, B3PyMPM을 절반 포함하는 발광층의 두께는 30 nm이다. 이 값을 MLA 소자의 계산에도 그대로 사용하였다. 한편 이 각도 분포는 TAPC의 두께에는 민감하지 않았으므로, TAPC는 목표한 두께를 그대로 사용하였다. 주황 소자의 계산에는 목표한 두께를 사용하였다.')
P('**측정값.** 그림 6(a)–6(d)의 측정값은 같은 종류의 소자들에 대한 평균이다. 녹색 MLA 소자의 각도 분포는 60°까지만 나타내었다. 70°와 80°는 측정하지 않았거나 미광이 의심되어 제외하였으며, 각도 인자와 전체 EQE를 계산할 때에는 이 두 각도에 광선 추적의 값을 사용하였다. 소자 사이의 차이와 반복 측정 사이의 차이는 주로 시료 정렬의 작은 어긋남에서 생긴다.')

doc.save('Supplement_v1_KO.docx'); print('saved')
