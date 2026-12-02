"""indel_variant_catalog.csv의 변이를 적용해 정상/돌연변이 단백질을 비교한다.

처리 과정
  1. 카탈로그의 RefSeq 전사체(버전 포함)를 NCBI에서 내려받는다 (data/에 캐시).
  2. HGVS c. 표기를 mRNA 좌표로 바꿔 변이를 적용한다.
       - 코딩/UTR 변이: mRNA에 적용 → 정상 CDS 시작 위치부터 mRNA 끝까지를 번역 입력으로 사용
         (frameshift가 원래 종결 코돈을 지나 3'UTR까지 읽히는 경우도 반영)
       - 인트론 변이(c.345+1del 등): 성숙 mRNA 서열이 바뀌지 않으므로 번역하지 않음
  3. fasta_translate.py --start first-atg 로 정상/돌연변이 서열을 번역한다.
     (개시 코돈이 사라지면 하류의 첫 ATG에서 번역이 시작됨)
  4. 정상과 돌연변이 단백질을 비교해 변화 양상을 CSV로 저장한다.
     정상 단백질은 RefSeq에 기록된 단백질 서열(/translation)과도 대조한다.

사용: python catalog_analysis/translate_catalog.py [indel_variant_catalog.csv]
"""

import csv
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import SeqIO
from Bio.SeqUtils import seq1, seq3

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA_DIR = HERE / "data"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

FASTA_PATH = HERE / "catalog_sequences.fasta"
TRANSLATED_PATH = HERE / "catalog_translated.csv"
OUTPUT_PATH = HERE / "indel_protein_changes.csv"

POS = r"[-*]?\d+(?:[+-]\d+)?"
HGVS_C = re.compile(
    rf"^(?P<acc>N[MR]_\d+\.\d+):c\.(?P<start>{POS})(?:_(?P<end>{POS}))?"
    rf"(?P<kind>del|dup|ins)(?P<ins>[ACGT]*)$"
)
CONTEXT = 6  # 변화 지점 앞뒤로 보여줄 아미노산 수


# ---------------------------------------------------------------- 데이터 준비

def fetch_record(acc):
    DATA_DIR.mkdir(exist_ok=True)
    cache = DATA_DIR / f"{acc}.gb"
    if not cache.exists():
        params = urllib.parse.urlencode(
            {"db": "nuccore", "id": acc, "rettype": "gb", "retmode": "text",
             "tool": "fasta_translate_validation"}
        )
        with urllib.request.urlopen(f"{EFETCH}?{params}", timeout=120) as resp:
            cache.write_bytes(resp.read())
        time.sleep(0.4)  # API 키 없이 초당 3회 이하
    record = SeqIO.read(cache, "genbank")
    if record.id != acc:
        raise ValueError(f"요청한 {acc}와 받은 레코드 {record.id}의 버전이 다름")
    cds = [f for f in record.features if f.type == "CDS"]
    if len(cds) != 1:
        raise ValueError(f"{acc}: CDS feature가 {len(cds)}개")
    cds = cds[0]
    return {
        "mrna": str(record.seq).upper(),
        "cds_start": int(cds.location.start),   # 0-based, A of ATG
        "cds_end": int(cds.location.end),       # 0-based exclusive, 종결 코돈 포함
        "refseq_protein": cds.qualifiers.get("translation", [""])[0],
    }


def to_mrna_index(pos, tx):
    """HGVS c. 좌표 → mRNA 0-based 인덱스. 인트론 좌표면 None."""
    if re.search(r"\d[+-]\d", pos):
        return None
    if pos.startswith("*"):
        return tx["cds_end"] + int(pos[1:]) - 1
    n = int(pos)
    return tx["cds_start"] + n if n < 0 else tx["cds_start"] + n - 1


def apply_variant(tx, m):
    """변이를 mRNA에 적용. 반환: (돌연변이 mRNA, 정상 CDS 시작에 해당하는 위치, 변경 염기)"""
    mrna = tx["mrna"]
    s = to_mrna_index(m["start"], tx)
    e = to_mrna_index(m["end"] or m["start"], tx)
    if m["kind"] == "del":
        mutant, changed = mrna[:s] + mrna[e + 1:], mrna[s:e + 1]
    elif m["kind"] == "dup":
        mutant, changed = mrna[:e + 1] + mrna[s:e + 1] + mrna[e + 1:], mrna[s:e + 1]
    else:  # ins: start와 end 사이(인접한 두 염기)에 삽입
        if e != s + 1:
            raise ValueError("ins는 인접한 두 위치 사이여야 함")
        mutant, changed = mrna[:e] + m["ins"] + mrna[e:], m["ins"]

    # 정상 CDS 시작(A of ATG)이 돌연변이 mRNA에서 놓이는 위치
    cs = tx["cds_start"]
    if m["kind"] == "del" and s <= cs <= e:
        new_cs = s                      # 개시 코돈이 지워짐 → 결실 지점부터
    elif e < cs:
        new_cs = cs + len(mutant) - len(mrna)
    else:
        new_cs = cs
    return mutant, new_cs, changed


# ---------------------------------------------------------------- 단백질 비교

def three(aa):
    return "Ter" if aa == "*" else seq3(aa)


def describe_change(wt, mut, start_shift):
    """정상/돌연변이 단백질(종결 코돈 제외)을 비교해 HGVS 비슷한 표기와 설명을 만든다."""
    if wt == mut:
        return "p.(=)", "변화 없음", None

    if start_shift:  # 개시 코돈 소실 → 하류 ATG에서 개시
        if mut and wt.endswith(mut):
            k = len(wt) - len(mut)
            return (f"p.Met1? (Met{k + 1}에서 재개시)",
                    f"개시 코돈 소실: 같은 틀의 하류 Met{k + 1}에서 번역 시작, N-말단 {k} aa 결손", 0)
        return ("p.Met1?",
                f"개시 코돈 소실: 다른 틀의 하류 ATG에서 번역 시작 (정상과 무관한 {len(mut)} aa)", 0)

    i = 0
    while i < min(len(wt), len(mut)) and wt[i] == mut[i]:
        i += 1
    d = len(wt) - len(mut)

    # in-frame 결실/삽입 (HGVS 3' 규칙에 따라 가장 C-말단 쪽 위치로 이동)
    if d > 0 and wt[:i] + wt[i + d:] == mut:
        while i + d < len(wt) and wt[i] == wt[i + d]:
            i += 1
        a, b = i + 1, i + d
        span = f"{three(wt[a - 1])}{a}" + (f"_{three(wt[b - 1])}{b}" if d > 1 else "")
        return f"p.{span}del", f"in-frame 결실: {d} aa 소실 ({wt[a - 1:b]})", i
    if d < 0 and mut[:i] + mut[i - d:] == wt:
        n = -d
        while i - d < len(mut) and mut[i] == mut[i - d]:
            i += 1
        ins = mut[i:i + n]
        if i >= n and wt[i - n:i] == ins:  # 바로 앞과 같으면 중복
            a, b = i - n + 1, i
            span = f"{three(wt[a - 1])}{a}" + (f"_{three(wt[b - 1])}{b}" if n > 1 else "")
            return f"p.{span}dup", f"in-frame 중복: {n} aa 추가 ({ins})", i
        return (f"p.{three(wt[i - 1])}{i}_{three(wt[i])}{i + 1}ins{''.join(three(x) for x in ins)}",
                f"in-frame 삽입: {n} aa 추가 ({ins})", i)
    return None, None, i


def describe_frameshift(wt, mut, mut_has_stop, i):
    pos = i + 1
    if i >= len(mut):  # 바뀐 첫 코돈이 곧바로 종결 코돈
        return f"p.{three(wt[i])}{pos}Ter", f"nonsense: {pos}번에서 바로 종결 (정상의 {i / len(wt):.1%})"
    new_aa = three(mut[i])
    k = len(mut) - i + 1
    tail = f"fs*{k}" if mut_has_stop else "fs*?"
    note = (f"frameshift: {pos}번부터 비정상 서열 {len(mut) - i} aa 후 "
            + ("종결" if mut_has_stop else "mRNA 끝까지 종결 코돈 없음")
            + f" (정상 서열 {i}/{len(wt)} aa = {i / len(wt):.1%} 보존)")
    return f"p.{three(wt[i])}{pos}{new_aa}{tail}", note


CAT_P = re.compile(r"p\.\(?(?P<aa1>[A-Z][a-z]{2})(?P<p1>\d+)(?:_(?P<aa2>[A-Z][a-z]{2})(?P<p2>\d+))?(?P<rest>.*?)\)?$")


def check_catalog(cat_p, wt, mut, first_change):
    """카탈로그 단백질 표기와 계산 결과를 대조한다."""
    if cat_p in ("", "-"):
        return "해당 없음 (카탈로그에 단백질 표기 없음)"
    m = CAT_P.match(cat_p)
    if not m:
        return f"표기 해석 불가: {cat_p}"
    p1, aa1 = int(m["p1"]), seq1(m["aa1"])
    if p1 > len(wt) or wt[p1 - 1] != aa1:
        return f"불일치: 정상 단백질 {p1}번이 {aa1}가 아님"

    rest = m["rest"]
    if rest == "del":  # 카탈로그 표기대로 정상 단백질에서 지운 결과와 비교
        p2 = int(m["p2"]) if m["p2"] else p1
        if wt[:p1 - 1] + wt[p2:] == mut:
            return "일치"
        return "불일치: 카탈로그 결실을 적용한 서열과 다름"
    if rest.startswith("fs"):
        if first_change == p1 - 1:
            return "일치 (첫 변화 위치)"
        if first_change == 0 and p1 == 1:
            return "일치 (개시 코돈 Met1 소실)"
        return f"불일치: 계산된 첫 변화 위치 {None if first_change is None else first_change + 1}"
    return f"자동 대조 미지원 표기: {cat_p}"


def context(seq, i, has_stop):
    if i is None:
        return ""
    s = seq + ("*" if has_stop else "")
    lo = max(0, i - CONTEXT)
    hi = min(len(s), i + CONTEXT + 1)
    return ("…" if lo > 0 else "") + s[lo:i] + "[" + s[i:hi] + "]" + ("…" if hi < len(s) else "")


# ---------------------------------------------------------------- 메인

def main():
    catalog_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "indel_variant_catalog.csv"
    if not catalog_path.is_file():
        sys.exit(f"오류: 카탈로그 파일을 찾을 수 없음: {catalog_path} (README의 '입력 카탈로그 준비' 참고)")
    try:
        with open(catalog_path, encoding="utf-8-sig", newline="") as f:
            catalog = list(csv.DictReader(f))
    except UnicodeDecodeError:
        sys.exit("오류: 카탈로그가 UTF-8이 아님. Excel에서는 'CSV UTF-8(쉼표로 분리)' 형식으로 저장하세요.")
    required = ["분류", "유전자", "변이(HGVS)", "단백질 변화", "변이 종류", "영향",
                "ClinVar 분류", "ClinVar ID"]
    missing = [c for c in required if c not in (catalog[0] if catalog else {})]
    if missing:
        sys.exit(f"오류: 카탈로그에 필요한 열이 없음: {', '.join(missing)}")
    print(f"카탈로그 {len(catalog)}개 변이: {catalog_path}")

    transcripts = {}
    variants = []
    for n, row in enumerate(catalog, 1):
        hgvs = row["변이(HGVS)"].strip()
        m = HGVS_C.match(hgvs)
        if not m:
            raise ValueError(f"{n}행 HGVS 해석 불가: {hgvs}")
        acc = m["acc"]
        if acc not in transcripts:
            print(f"  RefSeq {acc} 불러오는 중")
            transcripts[acc] = fetch_record(acc)
        variants.append({"no": n, "row": row, "hgvs": hgvs, "m": m, "acc": acc})

    # FASTA 만들기: 전사체마다 정상 1개 + 번역 가능한 변이마다 돌연변이 1개
    fasta = []
    for acc, tx in transcripts.items():
        fasta += [f">WT|{acc} 정상 CDS 시작~mRNA 끝", tx["mrna"][tx["cds_start"]:]]
    for v in variants:
        tx = transcripts[v["acc"]]
        intronic = any(to_mrna_index(p, tx) is None for p in (v["m"]["start"], v["m"]["end"] or v["m"]["start"]))
        v["intronic"] = intronic
        if intronic:
            continue
        mutant, new_cs, changed = apply_variant(tx, v["m"])
        v["changed"] = changed
        v["start_shift"] = new_cs != tx["cds_start"] and to_mrna_index(v["m"]["start"], tx) <= tx["cds_start"] <= to_mrna_index(v["m"]["end"] or v["m"]["start"], tx)
        v["seq_id"] = f"MUT{v['no']:02d}|{v['hgvs']}"
        fasta += [f">{v['seq_id']} {v['row']['유전자']}", mutant[new_cs:]]
    FASTA_PATH.write_text("\n".join(fasta) + "\n", encoding="utf-8")

    # fasta_translate.py로 번역
    cmd = [sys.executable, str(ROOT / "fasta_translate.py"), str(FASTA_PATH),
           "-o", str(TRANSLATED_PATH), "--start", "first-atg"]
    print("실행:", " ".join(Path(c).name if i < 2 else c for i, c in enumerate(cmd)))
    subprocess.run(cmd, check=True)
    with open(TRANSLATED_PATH, encoding="utf-8-sig", newline="") as f:
        translated = {r["ID"]: r for r in csv.DictReader(f)}

    # 정상 단백질을 RefSeq /translation과 대조
    wt_ok = {}
    for acc, tx in transcripts.items():
        wt_ok[acc] = translated[f"WT|{acc}"]["Protein_To_Stop"] == tx["refseq_protein"]

    rows = []
    for v in variants:
        row, acc = v["row"], v["acc"]
        wt_row = translated[f"WT|{acc}"]
        wt = wt_row["Protein_To_Stop"]
        out = {
            "번호": v["no"],
            "분류": row["분류"],
            "유전자": row["유전자"],
            "변이(HGVS)": v["hgvs"],
            "변이 종류": row["변이 종류"],
            "카탈로그 영향": row["영향"],
            "카탈로그 단백질 변화": row["단백질 변화"],
            "ClinVar 분류": row["ClinVar 분류"],
            "ClinVar ID": row["ClinVar ID"],
            "염기 변화(nt)": "",
            "변경 염기": "",
            "번역 여부": "",
            "정상 단백질 길이": len(wt),
            "정상 단백질 = RefSeq": "일치" if wt_ok[acc] else "불일치",
            "변이 단백질 길이": "",
            "길이 변화(aa)": "",
            "정상 서열 보존율": "",
            "계산된 단백질 변화": "",
            "변화 양상": "",
            "첫 변화 위치(aa)": "",
            "정상 서열(변화 지점)": "",
            "변이 서열(변화 지점)": "",
            "카탈로그 대조": "",
            "번역 경고": "",
        }
        if v["intronic"]:
            out.update({
                "번역 여부": "번역 안 함",
                "계산된 단백질 변화": "p.(=) (성숙 mRNA 기준)",
                "변화 양상": "인트론 변이: 성숙 mRNA 서열은 그대로. 스플라이싱 이상은 서열 번역으로 예측할 수 없음",
                "카탈로그 대조": "해당 없음 (인트론)",
            })
            rows.append(out)
            continue

        mut_row = translated[v["seq_id"]]
        mut = mut_row["Protein_To_Stop"]
        mut_has_stop = "종결 코돈 없음" not in mut_row["Warnings"]
        sign = "+" if v["m"]["kind"] in ("dup", "ins") else "-"
        nt = len(v["changed"])

        notation, note, i = describe_change(wt, mut, v["start_shift"])
        if notation is None:
            notation, note = describe_frameshift(wt, mut, mut_has_stop, i)
        elif notation == "p.(=)":
            region = "5'UTR" if v["m"]["start"].startswith("-") else "3'UTR" if v["m"]["start"].startswith("*") else "CDS"
            note = f"{region} 변이: 단백질 서열 변화 없음"

        # 정상 서열 보존율 = (앞쪽 공통 + 뒤쪽 공통 아미노산) / 정상 길이
        #   in-frame indel은 변이 지점 뒤도 그대로 남고, frameshift는 앞쪽만 남는다.
        prefix = 0
        while prefix < min(len(wt), len(mut)) and wt[prefix] == mut[prefix]:
            prefix += 1
        suffix = 0
        while (suffix < min(len(wt), len(mut)) - prefix
               and wt[-1 - suffix] == mut[-1 - suffix]):
            suffix += 1
        retained = prefix + suffix

        out.update({
            "염기 변화(nt)": f"{sign}{nt}",
            "변경 염기": v["changed"] if nt <= 40 else f"{v['changed'][:37]}...",
            "번역 여부": "번역함",
            "변이 단백질 길이": len(mut),
            "길이 변화(aa)": f"{len(mut) - len(wt):+d}",
            "정상 서열 보존율": f"{retained / len(wt):.1%}",
            "계산된 단백질 변화": notation,
            "변화 양상": note,
            "첫 변화 위치(aa)": "" if i is None else i + 1,
            "정상 서열(변화 지점)": context(wt, i, True),
            "변이 서열(변화 지점)": context(mut, i, mut_has_stop) if not v["start_shift"] else context(mut, 0, mut_has_stop),
            "카탈로그 대조": check_catalog(row["단백질 변화"].strip(), wt, mut, i),
            "번역 경고": mut_row["Warnings"],
        })
        rows.append(out)

    with open(OUTPUT_PATH, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    bad_wt = [a for a, ok in wt_ok.items() if not ok]
    mismatches = [r for r in rows if r["카탈로그 대조"].startswith(("불일치", "표기", "자동"))]
    print(f"\n정상 단백질 RefSeq 대조: {len(wt_ok) - len(bad_wt)}/{len(wt_ok)} 일치" + (f" (불일치: {bad_wt})" if bad_wt else ""))
    print(f"카탈로그 단백질 표기 대조 문제: {len(mismatches)}건")
    for r in mismatches:
        print(f"  {r['번호']:>2} {r['유전자']} {r['변이(HGVS)']}: {r['카탈로그 대조']}")
    print(f"결과 저장: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
