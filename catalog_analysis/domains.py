"""UniProt 도메인 주석을 내려받아 RefSeq 단백질 좌표로 옮긴다.

UniProt 정식(canonical) 서열과 카탈로그의 RefSeq 전사체는 아이소폼이 다를 수 있다
(예: TTN, CDKL5, MECP2, RPGR). 그래서 UniProt 좌표를 그대로 쓰지 않고,
도메인 서열을 RefSeq 단백질에서 찾아(정확히 일치 → 없으면 국소 정렬) 좌표를 옮긴다.
"""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import Align

HERE = Path(__file__).resolve().parent
CACHE_DIR = HERE / "data" / "uniprot"
SEARCH = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = ("accession,gene_primary,length,sequence,ft_domain,ft_zn_fing,ft_dna_bind,"
          "ft_transmem,ft_repeat,ft_region")
MIN_IDENTITY = 0.8  # 국소 정렬로 옮길 때 최소 동일성


def fetch_uniprot(gene):
    """사람(9606) 검수(reviewed) 항목 중 유전자 이름이 정확히 같은 것."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache = CACHE_DIR / f"{gene}.json"
    if not cache.exists():
        query = f"(gene_exact:{gene}) AND (organism_id:9606) AND (reviewed:true)"
        params = urllib.parse.urlencode({"query": query, "fields": FIELDS, "format": "json", "size": 5})
        with urllib.request.urlopen(f"{SEARCH}?{params}", timeout=120) as resp:
            cache.write_bytes(resp.read())
        time.sleep(0.2)
    results = json.loads(cache.read_text(encoding="utf-8"))["results"]
    for entry in results:
        if entry.get("genes", [{}])[0].get("geneName", {}).get("value") == gene:
            return entry
    return results[0] if results else None


def pick_features(entry):
    """도메인·징크핑거·DNA 결합·막관통 구간을 우선 사용,
    없으면 반복 구간, 그것도 없으면 'Disordered'가 아닌 영역."""
    feats = entry.get("features", [])
    by_type = {}
    for f in feats:
        by_type.setdefault(f["type"], []).append(f)
    chosen = []
    for t in ("Domain", "Zinc finger", "DNA binding", "Transmembrane"):
        for f in by_type.get(t, []):
            if t == "Transmembrane":
                f = {**f, "description": "TM"}
            elif t == "DNA binding" and not f.get("description"):
                f = {**f, "description": "DNA binding"}
            chosen.append(f)
    source = "Domain"
    if not chosen:
        chosen, source = by_type.get("Repeat", []), "Repeat"
    if not chosen:
        chosen = [f for f in by_type.get("Region", [])
                  if "disordered" not in f.get("description", "").lower()]
        source = "Region"
    out = []
    for f in chosen:
        loc = f["location"]
        s, e = loc["start"].get("value"), loc["end"].get("value")
        if s and e:
            out.append({"name": f.get("description") or f["type"], "start": s, "end": e})
    return out, source


_aligner = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-1,
                                 open_gap_score=-3, extend_gap_score=-1)


def map_feature(segment, protein):
    """UniProt 도메인 서열을 RefSeq 단백질에서 찾아 (start, end) 1-based 반환."""
    idx = protein.find(segment)
    if idx >= 0:
        return idx + 1, idx + len(segment), 1.0
    aln = _aligner.align(segment, protein)[0]
    blocks_q, blocks_t = aln.aligned
    matches = sum(
        sum(a == b for a, b in zip(segment[qs:qe], protein[ts:te]))
        for (qs, qe), (ts, te) in zip(blocks_q, blocks_t)
    )
    identity = matches / len(segment)
    if identity < MIN_IDENTITY:
        return None
    return int(blocks_t[0][0]) + 1, int(blocks_t[-1][1]), identity


def domains_for(gene, protein):
    """RefSeq 단백질 좌표로 옮긴 도메인 목록과 메타 정보."""
    entry = fetch_uniprot(gene)
    if entry is None:
        return [], {"uniprot": "", "source": "", "note": "UniProt 항목 없음"}
    useq = entry["sequence"]["value"]
    feats, source = pick_features(entry)
    mapped, lost = [], 0
    for f in feats:
        hit = map_feature(useq[f["start"] - 1:f["end"]], protein)
        if hit is None:
            lost += 1
            continue
        s, e, ident = hit
        mapped.append({"name": f["name"], "start": s, "end": e, "identity": ident})
    note = "" if len(useq) == len(protein) and useq == protein else \
        f"UniProt 정식 서열({len(useq)} aa)과 RefSeq({len(protein)} aa)가 달라 서열 검색으로 좌표 이동"
    if lost:
        note += f"; RefSeq 아이소폼에 없는 주석 {lost}개 제외"
    return mapped, {"uniprot": entry["primaryAccession"], "source": source,
                    "note": note.strip("; ")}
