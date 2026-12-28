# 독감 항원 변화 분석 앱
# 2026 솔버톤 - 김지후 원예성 윤진수 맹찬우

import urllib.request
from collections import Counter

import pandas as pd
import streamlit as st

URL = "https://raw.githubusercontent.com/jihu091019/flu-antigen-app/main/h3n2_ha_2010_2024.fasta"

# 연도 -> NCBI 번호
BY_YEAR = {
    2010: "AJK01108.1", 2011: "WDV23571.1", 2012: "XOT79872.1",
    2013: "WCF71160.1", 2014: "WCF70965.1", 2015: "QLF80427.1",
    2016: "WCF71352.1", 2017: "YDI83964.1", 2018: "YDI84984.1",
    2019: "YFQ94595.1", 2020: "XZO10144.1", 2021: "XZO11125.1",
    2022: "YHH43568.1", 2023: "XOA27459.1", 2024: "XOA27347.1",
}

# 아미노산 -> (극성, 전하), 한글 이름
PROPS = {
    "G": ("비극성", "중성", "글라이신"),  "A": ("비극성", "중성", "알라닌"),
    "V": ("비극성", "중성", "발린"),      "L": ("비극성", "중성", "류신"),
    "I": ("비극성", "중성", "아이소류신"), "M": ("비극성", "중성", "메싸이오닌"),
    "F": ("비극성", "중성", "페닐알라닌"), "W": ("비극성", "중성", "트립토판"),
    "P": ("비극성", "중성", "프롤린"),
    "S": ("극성", "중성", "세린"),        "T": ("극성", "중성", "트레오닌"),
    "C": ("극성", "중성", "시스테인"),    "Y": ("극성", "중성", "타이로신"),
    "N": ("극성", "중성", "아스파라진"),  "Q": ("극성", "중성", "글루타민"),
    "D": ("극성", "음전하", "아스파트산"), "E": ("극성", "음전하", "글루탐산"),
    "K": ("극성", "양전하", "라이신"),    "R": ("극성", "양전하", "아르지닌"),
    "H": ("극성", "양전하", "히스티딘"),
}

SIGNAL = 16  # 신호펩타이드 길이. 파일 위치 = H3 번호 + 16

# 교내 설문 (2026.12, 또래 학생 19명 / 고2 15명·고1 3명·고3 1명)
SURVEY = [
    {
        "q": "독감 등 예방주사를 맞고도 그 질병에 걸려본 경험이 있나요?",
        "a": ("있다", 12, 63.2), "b": ("없다", 7, 36.8), "key": False,
    },
    {
        "q": "독감, 고위험군 대상 코로나19 등의 질병은 왜 매년 예방주사를 맞아야 하는지 알고 있나요?",
        "a": ("모른다", 13, 68.4), "b": ("안다", 6, 31.6), "key": True,
    },
    {
        "q": "매년 맞아야 하는 예방 접종 때문에 불편함, 귀찮음 등을 느껴보신 적 있나요?",
        "a": ("있다", 15, 78.9), "b": ("없다", 4, 21.1), "key": False,
    },
]


@st.cache_data
def load_seqs():
    """깃허브에서 FASTA를 받아 {번호: 서열} 로 만든다."""
    urllib.request.urlretrieve(URL, "h3n2.fasta")
    seqs, name = {}, None
    for line in open("h3n2.fasta"):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        else:
            seqs[name] += line
    return seqs


def changed_positions(seqs, y1, y2):
    """두 연도 사이에 바뀐 H3 위치를 돌려준다. X는 건너뛴다."""
    p, q = seqs[BY_YEAR[y1]], seqs[BY_YEAR[y2]]
    out = []
    for i in range(SIGNAL, len(p)):
        a, b = p[i], q[i]
        if a == "X" or b == "X" or a == b:
            continue
        out.append((i + 1 - SIGNAL, a, b))
    return out


def comparable_count(seqs):
    """모든 해에서 빠짐없이 비교되는 자리 수."""
    L = len(next(iter(seqs.values())))
    n = 0
    for i in range(SIGNAL, L):
        if all(seqs[a][i] != "X" for a in BY_YEAR.values()):
            n += 1
    return n


st.set_page_config(page_title="독감 항원 변화 분석 앱", page_icon="🧬")
st.title("🧬 독감 항원 변화 분석 앱")
st.caption("Influenza A H3N2 HA 단백질 · 2010~2024년 · NCBI Virus")

seqs = load_seqs()
YEARS = sorted(BY_YEAR)

tab0, tab1, tab2, tab3, tab4 = st.tabs(
    ["문제", "① 연도별 서열 비교", "② 화학적 성질 변화",
     "③ 변이 경향성 예측", "④ 무엇으로 바뀔까"]
)


# ──────────────────────────── 문제 ────────────────────────────
with tab0:
    st.subheader("왜 이 앱을 만들었나")
    st.write(
        "생명과학에서 항원과 항체, 백신의 원리는 배우지만 "
        "**독감 백신을 왜 해마다 다시 맞아야 하는지**는 교과서에 나오지 않는다. "
        "그래서 또래 학생 19명에게 물어봤다."
    )
    st.caption("2026년 12월 · 고등학교 2학년 15명, 1학년 3명, 3학년 1명")

    for item in SURVEY:
        la, na, pa = item["a"]
        lb, nb, pb = item["b"]
        color = "#e05263" if item["key"] else "#9aa0a6"
        st.markdown(f"**{item['q']}**")
        st.markdown(
            f"""
<div style="display:flex;height:34px;border-radius:6px;overflow:hidden;margin:4px 0 2px 0">
  <div style="width:{pa}%;background:{color};color:#fff;display:flex;align-items:center;
              justify-content:center;font-weight:700;font-size:14px">{la} {na}명 ({pa}%)</div>
  <div style="width:{pb}%;background:#e8eaed;color:#5f6368;display:flex;align-items:center;
              justify-content:center;font-size:14px">{lb} {nb}명 ({pb}%)</div>
</div>
""",
            unsafe_allow_html=True,
        )
        st.write("")

    st.error(
        "**19명 중 13명(68.4%)이 매년 맞아야 하는 이유를 설명하지 못했다.**  \n"
        "고위험군이 코로나19 백신을 주기적으로 맞아야 하는 것도 같은 이유다."
    )

    st.markdown("#### 그래서 이 앱은")
    st.write(
        "항원이 **조금씩 바뀌어서** 작년 항체가 잘 알아보지 못한다는 것이 그 이유다. "
        "그런데 그 '조금씩 바뀐다'를 실제 자료로 본 사람은 거의 없다. "
        "바이러스 서열은 공개돼 있지만 학생이 직접 열어볼 방법이 없기 때문이다."
    )
    c1, c2, c3 = st.columns(3)
    c1.info("**①** 두 연도의 서열을 비교해\n\n**바뀐 자리**를 찾는다")
    c2.info("**②** 바뀐 자리의\n\n**화학적 성질 변화**를 본다")
    c3.info("**③** 과거 자료로\n\n**다음 변이를 예측**하고 채점한다")
    st.caption("자료: NCBI Virus · Influenza A H3N2 HA 단백질 · 2010~2024년")


# ──────────────────────────── 기능 ① ────────────────────────────
with tab1:
    st.subheader("두 연도의 아미노산 서열 비교")

    c1, c2 = st.columns(2)
    y1 = c1.selectbox("첫 번째 연도", YEARS, index=YEARS.index(2010))
    y2 = c2.selectbox("두 번째 연도", YEARS, index=YEARS.index(2024))

    if y1 == y2:
        st.warning("서로 다른 두 연도를 골라주세요.")
    else:
        diff = changed_positions(seqs, y1, y2)
        st.success(f"**{y1}년과 {y2}년 사이에 {len(diff)}곳**이 달라졌습니다.")

        # 서열을 보여주고 달라진 자리를 분홍색으로 칠한다
        with st.expander("서열에서 직접 보기 (달라진 자리는 분홍색)"):
            changed = {p for p, _, _ in diff}
            start = st.number_input(
                "몇 번부터 볼까요 (H3 번호)", 1, 550, 120, step=20
            )
            width = 60
            a = seqs[BY_YEAR[y1]]
            b = seqs[BY_YEAR[y2]]

            def paint(seq, lo, hi):
                out = []
                for pos in range(lo, hi + 1):
                    ch = seq[pos + SIGNAL - 1]
                    if pos in changed:
                        out.append(
                            f"<span style='background:#ffc9d6;font-weight:700'>{ch}</span>"
                        )
                    else:
                        out.append(ch)
                return "".join(out)

            hi = min(start + width - 1, 550)
            st.markdown(f"**{y1}년** (H3 {start}~{hi})", unsafe_allow_html=True)
            st.markdown(
                f"<div style='font-family:monospace;font-size:20px;letter-spacing:2px'>{paint(a, start, hi)}</div>",
                unsafe_allow_html=True,
            )
            st.markdown(f"**{y2}년** (H3 {start}~{hi})", unsafe_allow_html=True)
            st.markdown(
                f"<div style='font-family:monospace;font-size:20px;letter-spacing:2px'>{paint(b, start, hi)}</div>",
                unsafe_allow_html=True,
            )

        st.dataframe(
            pd.DataFrame(
                [{"H3 위치": p, f"{y1}년": x, f"{y2}년": y} for p, x, y in diff]
            ),
            hide_index=True,
        )


# ──────────────────────────── 기능 ② ────────────────────────────
with tab2:
    st.subheader("바뀐 자리의 화학적 성질 변화")
    st.caption(
        "아미노산 곁사슬의 극성과 전하가 바뀌면 항원·항체 사이의 분자 간 힘이 달라집니다."
    )

    with st.expander("성질 범례 — 아미노산 20종이 어떻게 나뉘나"):
        st.markdown(
            """
<div style="display:flex;flex-wrap:wrap;gap:8px;margin-bottom:10px">
  <span style="background:#d9c7f0;color:#3a2a55;padding:5px 12px;border-radius:14px;font-size:14px">
    <b>극성</b> 물과 잘 상호작용</span>
  <span style="background:#c5dcf5;color:#1c3a57;padding:5px 12px;border-radius:14px;font-size:14px">
    <b>비극성</b> 물과 잘 상호작용 안 함</span>
  <span style="background:#c8e6c9;color:#1b5e20;padding:5px 12px;border-radius:14px;font-size:14px">
    <b>양전하</b> (+)</span>
  <span style="background:#ffe0b2;color:#7a4f01;padding:5px 12px;border-radius:14px;font-size:14px">
    <b>음전하</b> (−)</span>
</div>
""",
            unsafe_allow_html=True,
        )
        groups = {}
        for aa, (pol, chg, kor) in PROPS.items():
            groups.setdefault((pol, chg), []).append(f"{aa} {kor}")
        order = [("비극성","중성"),("극성","중성"),("극성","양전하"),("극성","음전하")]
        bg = {("비극성","중성"):"#c5dcf5", ("극성","중성"):"#d9c7f0",
              ("극성","양전하"):"#c8e6c9", ("극성","음전하"):"#ffe0b2"}
        fg = {("비극성","중성"):"#1c3a57", ("극성","중성"):"#3a2a55",
              ("극성","양전하"):"#1b5e20", ("극성","음전하"):"#7a4f01"}
        for key in order:
            chips = "".join(
                f"<span style='background:{bg[key]};color:{fg[key]};padding:3px 9px;"
                f"border-radius:10px;margin:2px;display:inline-block;font-size:13px'>{c}</span>"
                for c in groups[key]
            )
            st.markdown(
                f"**{key[0]} · {key[1]}** ({len(groups[key])}종)<br>{chips}",
                unsafe_allow_html=True,
            )
        st.caption(
            "곁사슬에 -OH, -NH₂, -COOH처럼 산소나 질소가 있으면 "
            "전기음성도 차이로 결합이 극성을 띠고, 탄화수소만 있으면 비극성이 된다."
        )

    c1, c2 = st.columns(2)
    y3 = c1.selectbox("첫 번째 연도 ", YEARS, index=YEARS.index(2010), key="y3")
    y4 = c2.selectbox("두 번째 연도 ", YEARS, index=YEARS.index(2024), key="y4")

    if y3 == y4:
        st.warning("서로 다른 두 연도를 골라주세요.")
    else:
        rows, n_prop, n_flip = [], 0, 0
        for pos, x, y in changed_positions(seqs, y3, y4):
            px, cx, nx = PROPS[x]
            py, cy, ny = PROPS[y]
            prop_changed = (px, cx) != (py, cy)
            flipped = {cx, cy} == {"양전하", "음전하"}
            n_prop += prop_changed
            n_flip += flipped
            rows.append(
                {
                    "H3 위치": pos,
                    "이전": f"{x} ({nx}, {px}, {cx})",
                    "이후": f"{y} ({ny}, {py}, {cy})",
                    "성질 변화": "O" if prop_changed else "-",
                    "전하 뒤집힘": "★" if flipped else "",
                }
            )

        m1, m2, m3 = st.columns(3)
        m1.metric("바뀐 자리", f"{len(rows)}곳")
        m2.metric("성질까지 바뀐 곳", f"{n_prop}곳")
        m3.metric("전하가 뒤집힌 곳", f"{n_flip}곳")

        only_changed = st.checkbox("성질이 바뀐 자리만 보기", value=False)
        table = [r for r in rows if r["성질 변화"] == "O"] if only_changed else rows
        st.dataframe(pd.DataFrame(table), hide_index=True)

        if n_flip:
            st.info(
                "★ 표시는 양전하 ↔ 음전하로 뒤집힌 자리입니다. "
                "항체와의 정전기적 인력이 반발력으로 바뀌어 결합이 약해질 수 있습니다."
            )


# ──────────────────────────── 기능 ③ ────────────────────────────
with tab3:
    st.subheader("과거 자료로 다음 변이 위치 예측하기")
    st.caption(
        "학습 구간으로 예측하고, 남겨둔 채점 구간으로 맞혀봅니다. "
        "답을 미리 보지 않기 위해 두 구간을 나눕니다."
    )

    c1, c2 = st.columns(2)
    split = c1.selectbox(
        "학습 구간 마지막 해", YEARS[2:-1], index=YEARS[2:-1].index(2021)
    )
    topk = c2.slider("예측할 자리 수", 1, 61, 5)

    learn_years = [y for y in YEARS if y <= split]
    test_years = [y for y in YEARS if y >= split]

    # 학습: 한 해씩 비교해서 몇 번 바뀌었는지 센다
    freq = Counter()
    for a, b in zip(learn_years, learn_years[1:]):
        for pos, _, _ in changed_positions(seqs, a, b):
            freq[pos] += 1

    # 채점: 남겨둔 구간에서 실제로 바뀐 자리
    actual = set()
    for a, b in zip(test_years, test_years[1:]):
        for pos, _, _ in changed_positions(seqs, a, b):
            actual.add(pos)

    N = comparable_count(seqs)
    predicted = [p for p, _ in freq.most_common(topk)]
    hit = len([p for p in predicted if p in actual])
    hit_all = len(set(freq) & actual)
    expected = len(actual) * topk / N if N else 0
    expected_all = len(actual) * len(freq) / N if N else 0

    st.write(
        f"학습 **{learn_years[0]}~{learn_years[-1]}년** "
        f"({len(learn_years)-1}번 비교) → "
        f"채점 **{test_years[0]}~{test_years[-1]}년** "
        f"({len(test_years)-1}번 비교)"
    )

    m1, m2, m3 = st.columns(3)
    m1.metric("학습 구간에서 바뀐 자리", f"{len(freq)}곳")
    m2.metric("채점 구간에서 바뀐 자리", f"{len(actual)}곳")
    m3.metric("비교 가능한 자리", f"{N}곳")

    st.markdown(f"#### 예측한 {topk}곳")
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "H3 위치": p,
                    "학습 구간에서 바뀐 횟수": freq[p],
                    "채점 결과": "O 맞음" if p in actual else "X 틀림",
                }
                for p in predicted
            ]
        ),
        hide_index=True,
    )

    st.markdown("#### 채점")
    r1, r2 = st.columns(2)
    r1.metric(f"예측 {topk}곳 중 적중", f"{hit}곳", f"우연히 맞을 기대값 {expected:.2f}곳")
    r2.metric(
        f"학습 구간 {len(freq)}곳 전체로 넓히면",
        f"{hit_all}곳",
        f"우연히 맞을 기대값 {expected_all:.2f}곳",
    )

    st.markdown("##### 우연과 비교하면")
    st.write(
        f"비교 가능한 {N}곳 중 채점 구간에서 실제로 바뀐 자리가 {len(actual)}곳입니다. "
        f"따라서 아무 자리나 하나 찍으면 맞을 확률이 **{len(actual)/N*100:.1f}%** 입니다."
    )
    if expected:
        st.write(
            f"- {topk}곳을 찍으면 우연히 **{expected:.2f}곳** 맞습니다. "
            f"실제로는 **{hit}곳** 맞혔습니다."
            + (f" (우연의 **{hit/expected:.1f}배**)" if hit else " 기대값 자체가 1곳보다 작아 이 결과로는 판단하기 어렵습니다.")
        )
    if expected_all:
        st.write(
            f"- {len(freq)}곳으로 넓히면 우연히 **{expected_all:.2f}곳** 맞습니다. "
            f"실제로는 **{hit_all}곳** 맞혔습니다."
            + (f" (우연의 **{hit_all/expected_all:.1f}배**)" if hit_all else "")
        )

    st.info(
        "**일치 기준** — 예측한 위치에서 아미노산이 다른 것으로 바뀌면 일치로 봅니다. "
        "어떤 아미노산으로 바뀌는지는 예측 대상이 아닙니다."
    )

    st.markdown("---")
    st.markdown("#### 자료 하나만 빼면 어떻게 될까")
    st.write(
        "연도당 서열을 **하나씩만** 골랐기 때문에, 그해에 하필 유별난 서열을 고르면 "
        "결과 전체가 흔들린다. 2012년 자료 하나만 빼고 다시 계산해 보면 이렇다."
    )

    years_no12 = [y for y in learn_years if y != 2012]
    freq_no12 = Counter()
    for a, b in zip(years_no12, years_no12[1:]):
        for pos, _, _ in changed_positions(seqs, a, b):
            freq_no12[pos] += 1

    with_12 = [p for p, _ in freq.most_common(5)]
    without_12 = [p for p, _ in freq_no12.most_common(5)]
    moved = [p for p in with_12 if p not in without_12]

    cc1, cc2 = st.columns(2)
    cc1.markdown("**2012년 포함** (지금 쓰는 자료)")
    cc1.dataframe(
        pd.DataFrame([{"순위": i+1, "H3 위치": p, "바뀐 횟수": freq[p]}
                      for i, p in enumerate(with_12)]),
        hide_index=True,
    )
    cc2.markdown("**2012년 제외**")
    cc2.dataframe(
        pd.DataFrame([{"순위": i+1, "H3 위치": p, "바뀐 횟수": freq_no12[p]}
                      for i, p in enumerate(without_12)]),
        hide_index=True,
    )

    st.warning(
        f"**상위 5곳 중 {len(moved)}곳이 바뀐다.** "
        f"({', '.join(str(p) + '번' for p in moved)} → "
        f"{', '.join(str(p) + '번' for p in without_12 if p not in with_12)})  \n"
        "2012년 서열은 앞뒤 연도와 달랐다가 다음 해에 되돌아오는 자리가 많다. "
        "그래서 그 자리들의 '바뀐 횟수'가 두 번씩 부풀려진다."
    )
    st.caption(
        "결과가 마음에 들지 않는다고 자료를 빼는 것은 검증 원칙에 어긋나므로 "
        "2012년을 포함한 값을 사용한다. 이 비교는 연도당 서열 하나가 "
        "얼마나 불안정한지 보여주는 근거로 쓴다."
    )

    with st.expander("이 앱의 한계"):
        st.markdown(
            """
- 한 해에 서열을 **하나만** 골라 대표성이 약합니다. 2012년 자료 하나만 빼도 빈도 상위 5곳 중 3곳이 바뀝니다.
- **미국 분리주**만 사용했습니다.
- 한 해만 바뀌었다 되돌아온 자리가 **25곳** 있는데, 실제 변이가 아니라 서열 선택에 따른 착시로 보입니다.
- 2021년 H3 186번처럼 **X(판독 불가)** 가 있는 자리는 비교에서 제외했습니다.
"""
        )


# ──────────────────────────── 기능 ④ ────────────────────────────
with tab4:
    st.subheader("바뀐다면, 무엇으로 바뀔까")
    st.write(
        "③에서 본 것은 **어느 자리가** 바뀔지였다. 이번에는 다른 질문이다. "
        "그 자리가 바뀐다면 **어떤 아미노산으로** 바뀔까?"
    )

    YEARS_ALL = sorted(BY_YEAR)
    L_YEARS = [y for y in YEARS_ALL if y <= 2021]
    T_YEARS = [y for y in YEARS_ALL if y >= 2021]

    def seen_at(pos):
        """학습 구간(2010~2021)에서 그 자리에 나온 아미노산"""
        i = pos + SIGNAL - 1
        return {seqs[BY_YEAR[y]][i] for y in L_YEARS} - {"X"}

    # 채점: 2021~2024에 일어난 모든 변화
    events = []
    for a, b in zip(T_YEARS, T_YEARS[1:]):
        for pos, x, y in changed_positions(seqs, a, b):
            events.append((a, b, pos, x, y))

    rows, hit = [], 0
    for a, b, pos, x, y in events:
        pool = seen_at(pos)
        ok = y in pool
        hit += ok
        rows.append({
            "연도": f"{a}→{b}",
            "H3 위치": pos,
            "변화": f"{x} → {y}",
            "학습 구간에 나온 것": " ".join(sorted(pool)),
            "결과": "O 맞음" if ok else "X 처음 보는 것",
        })

    rate = hit / len(events) * 100 if events else 0
    avg_pool = sum(len(seen_at(p)) for _, _, p, _, _ in events) / len(events)
    chance = (avg_pool - 1) / 19 * 100

    m1, m2, m3 = st.columns(3)
    m1.metric("채점 구간의 변화", f"{len(events)}건")
    m2.metric("과거에 본 것으로 바뀜", f"{hit}건", f"{rate:.0f}%")
    m3.metric("우연히 맞을 확률", f"약 {chance:.0f}%")

    st.success(
        f"**{len(events)}건 중 {hit}건({rate:.0f}%)**이 그 자리에서 **이미 나온 적 있는** "
        f"아미노산으로 바뀌었다. 자리마다 과거에 나온 종류가 평균 {avg_pool:.1f}종뿐이므로, "
        f"20종 중 아무거나 찍었다면 약 {chance:.0f}%였을 것이다."
    )
    st.info(
        "**어디가 바뀔지는 어려웠지만, 바뀐다면 무엇으로 바뀔지는 잘 맞았다.** "
        "한 자리가 받아들일 수 있는 곁사슬의 크기와 성질이 정해져 있어서, "
        "정해진 몇 종류 사이에서만 오가기 때문으로 보인다."
    )

    st.dataframe(pd.DataFrame(rows), hide_index=True)

    st.markdown("---")
    st.markdown("#### 자리 하나를 골라서 보기")

    changed_pos = sorted({p for _, _, p, _, _ in events})
    pick = st.selectbox(
        "H3 위치", changed_pos,
        index=changed_pos.index(276) if 276 in changed_pos else 0,
    )

    i = pick + SIGNAL - 1
    hist = [(y, seqs[BY_YEAR[y]][i]) for y in YEARS_ALL]
    chips = []
    for y, aa in hist:
        edge = "2px solid #e05263" if y >= 2022 else "1px solid #44474a"
        if aa == "X":
            body = "<span style='opacity:.5'>X</span>"
        else:
            pol, chg, kor = PROPS[aa]
            body = f"<b>{aa}</b>"
        chips.append(
            f"<div style='display:inline-block;text-align:center;margin:3px;"
            f"padding:6px 10px;border:{edge};border-radius:8px;min-width:46px'>"
            f"<div style='font-size:11px;opacity:.65'>{y}</div>"
            f"<div style='font-size:19px'>{body}</div></div>"
        )
    st.markdown("".join(chips), unsafe_allow_html=True)
    st.caption("빨간 테두리가 채점 구간(2022~2024)")

    pool = seen_at(pick)
    st.markdown(f"**H3 {pick}번에 학습 구간에서 나온 아미노산 {len(pool)}종**")
    for aa in sorted(pool):
        pol, chg, kor = PROPS[aa]
        st.write(f"- **{aa}** {kor} — {pol}, {chg}")

    after = [y for _, _, p, _, y in events if p == pick]
    if after:
        st.write(
            f"채점 구간에서는 **{', '.join(after)}** 로 바뀌었다. "
            + ("모두 과거에 나온 것이다." if all(a in pool for a in after)
               else "이 중 일부는 학습 구간에 없던 것이다.")
        )
