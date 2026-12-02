"""indel 변이에 따른 아미노산 서열 변화를 시각화한다.

입력: translate_catalog.py가 만든 indel_protein_changes.csv, catalog_translated.csv
출력 (figures/):
  1_protein_length.png       변이별 정상 대비 단백질 길이·보존 구간 막대 그래프
  2_alignment_frameshift.png frameshift·개시 코돈 소실 변이의 변화 지점 서열 정렬
  2_alignment_inframe.png    in-frame 결실 변이의 변화 지점 서열 정렬
  alignments/*.png           변이별 서열 정렬 (개별 파일)
  3_domain_lollipop.png      UniProt 도메인 지도 위 변이 위치
  domain_hits.csv            변이가 놓인/잃게 되는 도메인 표

사용: python catalog_analysis/visualize.py
"""

import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

from domains import domains_for

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"

# ------------------------------------------------------------------ 스타일
SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e4e3df"
TRACK = "#ecebe7"

BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
CLASS_COLOR = {"Pathogenic": BLUE, "VUS": ORANGE, "Benign": AQUA}  # 범주 순서 고정
CLASS_LABEL = {"Pathogenic": "Pathogenic (병원성)", "VUS": "VUS (불확실)", "Benign": "Benign (양성)"}
CLASS_ORDER = ["Pathogenic", "VUS", "Benign"]

AA_GROUPS = [  # (이름, 아미노산, 색) - 범주 순서 고정
    ("소수성 AVLIMFW", "AVLIMFW", BLUE),
    ("양전하 KRH", "KRH", ORANGE),
    ("음전하 DE", "DE", AQUA),
    ("극성 STNQYC", "STNQYC", YELLOW),
    ("특수 GP", "GP", MAGENTA),
]

plt.rcParams.update({
    "font.family": "Malgun Gothic",
    "axes.unicode_minus": False,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "text.color": TEXT,
    "axes.labelcolor": TEXT_2,
    "xtick.color": TEXT_2,
    "ytick.color": TEXT,
    "axes.edgecolor": GRID,
    "font.size": 9,
})


def tint(hex_color, amount=0.55):
    """색을 흰색 쪽으로 섞어 글자가 잘 읽히는 배경색으로 만든다."""
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    mix = lambda c: round(c + (255 - c) * amount)
    return f"#{mix(r):02x}{mix(g):02x}{mix(b):02x}"


AA_COLOR = {aa: tint(color) for _, aas, color in AA_GROUPS for aa in aas}


# ------------------------------------------------------------------ 데이터
def load_variants():
    with open(HERE / "catalog_translated.csv", encoding="utf-8-sig", newline="") as f:
        seqs = {r["ID"]: r for r in csv.DictReader(f)}
    with open(HERE / "indel_protein_changes.csv", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    unknown = sorted({r["분류"] for r in rows} - set(CLASS_ORDER))
    if unknown:
        raise SystemExit(f"오류: 카탈로그 '분류' 열은 {', '.join(CLASS_ORDER)} 중 하나여야 함 "
                         f"(지원하지 않는 값: {', '.join(unknown)})")

    variants = []
    for r in rows:
        acc = r["변이(HGVS)"].split(":")[0]
        no = int(r["번호"])
        wt = seqs[f"WT|{acc}"]["Protein_To_Stop"]
        mut_row = seqs.get(f"MUT{no:02d}|{r['변이(HGVS)']}")
        mut = mut_row["Protein_To_Stop"] if mut_row else None
        p = r["계산된 단백질 변화"]
        c = r["변이(HGVS)"].split(":c.")[1]

        if r["번역 여부"] == "번역 안 함":
            kind = "intron"
        elif p.startswith("p.(=)"):
            kind = "utr5" if c.startswith("-") else "utr3"
        elif p.startswith("p.Met1?"):
            kind = "start_loss"
        elif "fs" in p:
            kind = "frameshift"
        elif p.endswith("Ter"):
            kind = "nonsense"
        elif p.endswith("del"):
            kind = "inframe_del"
        else:
            kind = "inframe_other"

        first = int(r["첫 변화 위치(aa)"]) if r["첫 변화 위치(aa)"] else None
        if kind == "intron":  # 인트론 변이는 인접 엑손 염기의 코돈 위치(근사)
            base = int(re.match(r"(\d+)", c).group(1))
            first = (base + 2) // 3
        variants.append({
            "no": no, "cls": r["분류"], "gene": r["유전자"], "hgvs": r["변이(HGVS)"],
            "c": c, "p": p, "kind": kind, "wt": wt, "mut": mut, "first": first,
            "mut_has_stop": bool(mut_row) and "종결 코돈 없음" not in mut_row["Warnings"],
            "acc": acc, "effect": r["카탈로그 영향"],
        })
    return variants


def short_p(v):
    if v["kind"] == "intron":
        return f"c.{v['c']} (인트론)"
    if v["kind"] in ("utr5", "utr3"):
        return f"c.{v['c']} ({'5′' if v['kind'] == 'utr5' else '3′'}UTR)"
    if v["kind"] == "start_loss":
        return "p.Met1? (개시 코돈 소실)"
    return v["p"]


def ordered(variants):
    return sorted(variants, key=lambda v: (CLASS_ORDER.index(v["cls"]), v["no"]))


# ------------------------------------------------------------------ 1. 길이 막대
def plot_lengths(variants):
    vs = ordered(variants)
    entries = []  # 분류 제목 줄 + 변이 줄
    for c in CLASS_ORDER:
        members = [("var", v) for v in vs if v["cls"] == c]
        if members:  # 변이가 없는 분류는 제목 줄도 생략
            entries += [("header", c)] + members
    n = len(entries)
    fig, ax = plt.subplots(figsize=(11, 0.34 * n + 1.6))
    bar_h = 0.56
    gap = 0.25  # 세그먼트 사이 2px 정도의 표면색 간격 (% 단위)

    y_labels = []
    for row, (etype, v) in enumerate(entries):
        y = n - 1 - row
        if etype == "header":
            ax.axhline(y - 0.45, color=TEXT_2, lw=0.6, xmin=-0.45, clip_on=False)
            ax.text(-0.46, y - 0.1, CLASS_LABEL[v], transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=9.5, fontweight="bold", color=TEXT)
            y_labels.append("")
            continue
        wt_len = len(v["wt"])
        ax.add_patch(Rectangle((0, y - bar_h / 2), 100, bar_h, color=TRACK, lw=0))  # 정상 길이 바탕
        note = ""
        if v["kind"] == "intron":
            ax.add_patch(Rectangle((0, y - bar_h / 2), 100, bar_h, facecolor="none",
                                   edgecolor=MUTED, hatch="////", lw=0))
            note = "인트론 변이 · 번역으로 예측 불가"
        elif v["kind"] in ("utr5", "utr3"):
            ax.add_patch(Rectangle((0, y - bar_h / 2), 100, bar_h, color=BLUE, lw=0))
            note = f"{wt_len} aa · 변화 없음"
        else:
            mut = v["mut"]
            i = v["first"] - 1
            if v["kind"] == "start_loss":
                ab = len(mut) / wt_len * 100
                ax.add_patch(Rectangle((0, y - bar_h / 2), ab, bar_h, color=ORANGE, lw=0))
                note = f"{wt_len} → {len(mut)} aa · 다른 틀에서 개시"
            elif v["kind"] in ("frameshift", "nonsense"):
                keep = i / wt_len * 100
                ab = (len(mut) - i) / wt_len * 100
                ax.add_patch(Rectangle((0, y - bar_h / 2), max(keep - gap, 0), bar_h, color=BLUE, lw=0))
                if ab > 0:
                    ax.add_patch(Rectangle((keep, y - bar_h / 2), ab, bar_h, color=ORANGE, lw=0))
                note = f"{wt_len} → {len(mut)} aa · 정상 {i / wt_len:.1%} 보존"
            else:  # in-frame 결실
                d = wt_len - len(mut)
                s = i / wt_len * 100
                e = (i + d) / wt_len * 100
                ax.add_patch(Rectangle((0, y - bar_h / 2), max(s - gap, 0), bar_h, color=BLUE, lw=0))
                ax.add_patch(Rectangle((e + gap, y - bar_h / 2), 100 - e - gap, bar_h, color=BLUE, lw=0))
                ax.plot([(s + e) / 2], [y + bar_h / 2 + 0.12], marker="v", ms=6,
                        color=TEXT, mec=SURFACE, mew=1, clip_on=False)
                note = f"{wt_len} → {len(mut)} aa · {d} aa 결실 ({v['first']}번)"
        ax.text(101.5, y, note, va="center", fontsize=8, color=TEXT_2)
        y_labels.append(f"{v['gene']}  {short_p(v)}")

    ax.set_yticks(range(n))
    ax.set_yticklabels(list(reversed(y_labels)), fontsize=8)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.8, n - 0.2)
    ax.set_xlabel("정상 단백질 길이 대비 위치 (%)")
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)

    handles = [
        Patch(color=BLUE, label="정상과 같은 서열"),
        Patch(color=ORANGE, label="frameshift 등으로 바뀐 서열"),
        Patch(color=TRACK, label="잃어버린 부분 (정상 길이)"),
        Line2D([], [], marker="v", ls="", color=TEXT, label="in-frame 결실 위치"),
        Patch(facecolor="none", edgecolor=MUTED, hatch="////", label="번역으로 예측 불가"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5,
              frameon=False, fontsize=8, handlelength=1.4)
    fig.suptitle("indel 변이에 따른 단백질 길이 변화 (정상 = 100%)", x=0.02, ha="left",
                 fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout(rect=(0.0, 0, 0.86, 0.985))
    out = FIG_DIR / "1_protein_length.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


# ------------------------------------------------------------------ 2. 서열 정렬
WINDOW_BEFORE, WINDOW = 10, 40


def alignment_rows(v):
    """(정상 행, 변이 행, 시작 위치 1-based)를 같은 길이 문자열 목록으로."""
    wt, mut = v["wt"] + "*", v["mut"] + ("*" if v["mut_has_stop"] else "")
    i = v["first"] - 1
    if v["kind"] == "start_loss":
        start = 0
        return list(wt[:WINDOW]), list(mut[:WINDOW].ljust(WINDOW)), 1
    start = max(0, i - WINDOW_BEFORE)
    w = list(wt[start:start + WINDOW].ljust(WINDOW))
    if v["kind"] == "inframe_del":
        d = len(v["wt"]) - len(v["mut"])
        m = []
        for k in range(WINDOW):
            pos = start + k
            if pos >= len(wt):
                m.append(" ")
            elif i <= pos < i + d:
                m.append("-")
            else:
                src = pos if pos < i else pos - d
                m.append(mut[src] if src < len(mut) else " ")
    else:
        m = list(mut[start:start + WINDOW].ljust(WINDOW))
    return w, m, start + 1


def draw_alignment(ax, v):
    w, m, start = alignment_rows(v)
    for row, (seq, label) in enumerate([(w, "정상"), (m, "변이")]):
        y = 1 - row
        for k, aa in enumerate(seq):
            if aa == " ":
                continue
            if aa == "*":
                fc, tc = TEXT, SURFACE
            elif aa == "-":
                fc, tc = SURFACE, MUTED
            else:
                fc, tc = AA_COLOR.get(aa, TRACK), TEXT
            differs = row == 1 and aa != w[k]
            ax.add_patch(Rectangle((k + 0.06, y + 0.08), 0.88, 0.84, facecolor=fc,
                                   edgecolor=TEXT if differs else "none", lw=1.3 if differs else 0))
            ax.text(k + 0.5, y + 0.5, aa, ha="center", va="center", fontsize=7.5,
                    color=tc, fontweight="bold" if differs else "normal", family="Consolas")
        ax.text(-0.4, y + 0.5, label, ha="right", va="center", fontsize=8, color=TEXT_2)
    # 정상 단백질 번호 눈금 (10단위)
    for k in range(WINDOW):
        pos = start + k
        if pos % 10 == 0 and pos <= len(v["wt"]) + 1:
            ax.text(k + 0.5, 2.12, str(pos), ha="center", va="bottom", fontsize=6.5, color=MUTED)
    ax.set_xlim(-0.2, WINDOW)
    ax.set_ylim(0, 2.6)
    ax.axis("off")
    kind = {"frameshift": "frameshift", "nonsense": "nonsense", "inframe_del": "in-frame 결실",
            "start_loss": "개시 코돈 소실"}.get(v["kind"], v["kind"])
    detail = f"{len(v['wt'])} → {len(v['mut'])} aa"
    ax.set_title(f"{v['gene']}  {v['p']}   ·   {kind}   ·   {detail}   ·   {v['cls']}",
                 loc="left", fontsize=9, color=TEXT, pad=2)


def aa_legend(fig, y):
    handles = [Patch(facecolor=tint(c), edgecolor="none", label=name) for name, _, c in AA_GROUPS]
    handles += [Patch(facecolor=TEXT, label="* 종결"),
                Patch(facecolor=SURFACE, edgecolor=TEXT, lw=1.3, label="정상과 다른 아미노산"),
                Patch(facecolor=SURFACE, edgecolor=GRID, label="- 결실")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, y), ncol=8,
               frameon=False, fontsize=7.5, handlelength=1.2, columnspacing=1.2)


def plot_alignments(variants):
    changed = [v for v in ordered(variants)
               if v["kind"] in ("frameshift", "nonsense", "inframe_del", "start_loss")]
    (FIG_DIR / "alignments").mkdir(parents=True, exist_ok=True)
    for v in changed:
        fig, ax = plt.subplots(figsize=(10, 1.25))
        draw_alignment(ax, v)
        aa_legend(fig, 0.02)
        fig.subplots_adjust(left=0.06, right=0.99, top=0.82, bottom=0.2)
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{v['no']:02d}_{v['gene']}_c.{v['c']}")
        fig.savefig(FIG_DIR / "alignments" / f"{name}.png", dpi=200)
        plt.close(fig)

    outs = []
    groups = [
        ("2_alignment_frameshift.png", "frameshift·개시 코돈 소실: 변화 지점 이후 서열이 완전히 바뀌고 일찍 끝남",
         [v for v in changed if v["kind"] != "inframe_del"]),
        ("2_alignment_inframe.png", "in-frame 결실: 몇 개의 아미노산만 빠지고 나머지 서열은 그대로",
         [v for v in changed if v["kind"] == "inframe_del"]),
    ]
    for fname, title, vs in groups:
        if not vs:  # 해당 종류의 변이가 없으면 그림을 만들지 않음
            continue
        fig, axes = plt.subplots(len(vs), 1, figsize=(10, 0.95 * len(vs) + 0.9), squeeze=False)
        for ax, v in zip(axes[:, 0], vs):
            draw_alignment(ax, v)
        fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="bold", y=0.995)
        top = 1 - 0.55 / (0.95 * len(vs) + 0.9)
        aa_legend(fig, top + 0.012)
        fig.subplots_adjust(left=0.06, right=0.99, top=top - 0.025, bottom=0.01, hspace=0.55)
        fig.savefig(FIG_DIR / fname, dpi=200)
        plt.close(fig)
        outs.append(FIG_DIR / fname)
    return outs


# ------------------------------------------------------------------ 3. 도메인 롤리팝
MARKERS = {"frameshift": "o", "nonsense": "o", "start_loss": "*", "inframe_del": "^",
           "inframe_other": "^", "utr5": "D", "utr3": "D", "intron": "s"}
KIND_LABEL = [("o", "frameshift"), ("^", "in-frame 결실"), ("*", "개시 코돈 소실"),
              ("D", "UTR (단백질 변화 없음)"), ("s", "인트론 (속이 빈 표시, 위치는 근사)")]


def plot_lollipop(variants):
    genes = []
    for v in ordered(variants):
        key = (v["gene"], v["acc"])
        if key not in genes:
            genes.append(key)

    domain_cache = {}
    for g, acc in genes:
        wt = next(v["wt"] for v in variants if v["acc"] == acc)
        domain_cache[(g, acc)] = domains_for(g, wt)

    n = len(genes)
    fig, ax = plt.subplots(figsize=(12, 0.62 * n + 1.6))
    for row, (g, acc) in enumerate(genes):
        y = n - 1 - row
        wt_len = len(next(v["wt"] for v in variants if v["acc"] == acc))
        doms, meta = domain_cache[(g, acc)]
        ax.add_patch(Rectangle((0, y - 0.05), 1, 0.1, color="#c9c8c2", lw=0))  # 단백질 뼈대
        for d in doms:
            x0, x1 = (d["start"] - 1) / wt_len, d["end"] / wt_len
            is_tm = d["name"] == "TM"
            ax.add_patch(FancyBboxPatch((x0, y - 0.17), max(x1 - x0, 0.002), 0.34,
                                        boxstyle="round,pad=0,rounding_size=0.004",
                                        facecolor="#d5d4ce" if is_tm else "#a9b8c9",
                                        edgecolor=SURFACE, lw=0.4))
            if (x1 - x0) > 0.075 and not is_tm:
                label = d["name"].split(";")[0]
                ax.text((x0 + x1) / 2, y, label[:22], ha="center", va="center", fontsize=6.3,
                        color=TEXT)
        ax.text(-0.012, y + 0.02, g, ha="right", va="center", fontsize=9, fontweight="bold")
        ax.text(-0.012, y - 0.26, f"{wt_len} aa · {meta['uniprot'] or '-'}", ha="right",
                va="center", fontsize=6.5, color=MUTED)
        if not doms:
            ax.text(0.5, y - 0.3, "UniProt 도메인 주석 없음", ha="center", va="center",
                    fontsize=6.5, color=MUTED)

        placed = []
        for v in [v for v in variants if v["acc"] == acc]:
            if v["kind"] == "utr5":
                x = -0.004
            elif v["kind"] == "utr3":
                x = 1.004
            else:
                x = (v["first"] - 0.5) / wt_len
            lvl = 0.5 + 0.18 * sum(abs(x - px) < 0.12 for px in placed)
            placed.append(x)
            color = CLASS_COLOR[v["cls"]]
            ax.plot([x, x], [y + 0.17, y + lvl], color=TEXT_2, lw=0.8, zorder=2)
            hollow = v["kind"] == "intron"
            ax.plot([x], [y + lvl], marker=MARKERS[v["kind"]],
                    ms=10 if v["kind"] == "start_loss" else 7,
                    mfc=SURFACE if hollow else color, mec=color if hollow else SURFACE,
                    mew=1.6 if hollow else 1.2, zorder=3, clip_on=False)
            label = short_p(v).replace(" (인트론)", "").replace(" (개시 코돈 소실)", "")
            ha = "right" if x > 0.8 else "left"
            ax.text(x + (-0.008 if ha == "right" else 0.008), y + lvl, label, ha=ha, va="center",
                    fontsize=6.8, color=TEXT_2)

    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.6, n - 0.1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["N-말단", "25%", "50%", "75%", "C-말단"])
    ax.xaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)

    handles = [Line2D([], [], marker="o", ls="", mfc=CLASS_COLOR[c], mec=SURFACE, ms=8,
                      label=CLASS_LABEL[c]) for c in CLASS_ORDER]
    handles += [Line2D([], [], marker=m, ls="", mfc=TEXT_2 if m != "s" else SURFACE, mec=TEXT_2,
                       ms=7, label=l) for m, l in KIND_LABEL]
    handles += [Patch(facecolor="#a9b8c9", label="UniProt 도메인"),
                Patch(facecolor="#d5d4ce", label="막관통(TM)")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=6,
              frameon=False, fontsize=7.5, handlelength=1.2)
    fig.suptitle("단백질 도메인 지도 위 indel 변이 위치 (가로축 = 각 단백질 길이로 정규화)",
                 x=0.02, ha="left", fontsize=12, fontweight="bold", y=0.997)
    fig.tight_layout(rect=(0.06, 0, 1, 0.975))
    out = FIG_DIR / "3_domain_lollipop.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out, domain_cache


def domain_hits(variants, domain_cache):
    rows = []
    for v in variants:
        doms, meta = domain_cache[(v["gene"], v["acc"])]
        wt_len = len(v["wt"])
        hit, lost = [], []
        if v["kind"] in ("utr5", "utr3"):
            where = "UTR (단백질 밖)"
        elif v["kind"] == "intron":
            where = f"인트론 (인접 코돈 ~{v['first']})"
            hit = [d for d in doms if d["start"] <= v["first"] <= d["end"]]
        else:
            i = v["first"]
            if v["kind"] == "inframe_del":
                d_len = wt_len - len(v["mut"])
                span = (i, i + d_len - 1)
                where = f"{span[0]}-{span[1]}" if d_len > 1 else str(i)
                hit = [d for d in doms if d["start"] <= span[1] and d["end"] >= span[0]]
            else:  # frameshift/개시 코돈 소실: 첫 변화 이후 정상 서열 전부 소실
                where = str(i)
                hit = [d for d in doms if d["start"] <= i <= d["end"]]
                lost = [d for d in doms if d["end"] >= i]
        fmt = lambda ds: "; ".join(f"{d['name']} ({d['start']}-{d['end']})" for d in ds)
        if v["kind"] == "inframe_del":
            verdict = "도메인 안 결실" if hit else "도메인 밖 결실"
        elif v["kind"] in ("frameshift", "nonsense", "start_loss"):
            verdict = f"도메인 {len(lost)}개 소실/절단" if doms else "도메인 주석 없음"
        else:
            verdict = "-"
        rows.append({
            "번호": v["no"], "분류": v["cls"], "유전자": v["gene"], "변이(HGVS)": v["hgvs"],
            "계산된 단백질 변화": v["p"], "단백질 위치(aa)": where, "정상 길이(aa)": wt_len,
            "판정": verdict, "변화 지점 도메인": fmt(hit), "소실·절단되는 도메인": fmt(lost),
            "UniProt": meta["uniprot"], "주석 유형": meta["source"], "비고": meta["note"],
        })
    rows.sort(key=lambda r: r["번호"])
    out = FIG_DIR / "domain_hits.csv"
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return out, rows


def main():
    FIG_DIR.mkdir(exist_ok=True)
    variants = load_variants()
    print("1:", plot_lengths(variants))
    for p in plot_alignments(variants):
        print("2:", p)
    out, cache = plot_lollipop(variants)
    print("3:", out)
    out, rows = domain_hits(variants, cache)
    print("표:", out)
    for r in rows:
        if r["판정"] != "-":
            print(f"  {r['번호']:>2} {r['분류']:10} {r['유전자']:7} {r['계산된 단백질 변화']:26} "
                  f"{r['판정']:16} {r['변화 지점 도메인'][:50]}")


if __name__ == "__main__":
    main()
