# fasta-translate

FASTA 파일의 DNA/RNA 서열을 검증하고 아미노산으로 번역해 CSV로 저장하는 Biopython 스크립트입니다.
실제 공개 indel 돌연변이(ClinVar/문헌, NCBI RefSeq 기반)로 동작을 검증했습니다.

## 설치

Python 3.15 (Windows 11)에서 확인했습니다. 가상환경 사용을 권장합니다.

```bash
python -m venv venv
venv\Scripts\activate          # macOS/Linux: source venv/bin/activate
pip install -r requirements.txt
```

- 검증 스크립트와 카탈로그 분석은 NCBI(RefSeq)와 UniProt에서 데이터를 내려받으므로 인터넷 연결이 필요합니다.
  `validation/`의 RefSeq 6개는 저장소에 포함되어 있어 검증 1·2는 인터넷 없이도 실행됩니다.
- 입력 FASTA·CSV는 UTF-8로 저장해야 합니다 (Excel에서는 "CSV UTF-8(쉼표로 분리)").
- 한글이 아닌 Windows 콘솔에서 Python 3.14 이하를 쓰면 한글 메시지 출력이 실패할 수 있습니다.
  이때는 실행 전에 `set PYTHONUTF8=1`(PowerShell: `$env:PYTHONUTF8=1`)을 설정하세요.

## 사용법

```bash
python fasta_translate.py input.fasta -o result.csv
python fasta_translate.py sample.fasta -o result.csv   # 저장소의 예제로 바로 실행
```

`sample.fasta`에는 정상 CDS, RNA, 개시 코돈 없음, 허용되지 않은 문자, T/U 혼재, 갭·N, 중복 ID 등
검증 규칙을 확인할 수 있는 7개 서열이 들어 있습니다.

| 옵션 | 설명 |
|---|---|
| `-o`, `--output` | 출력 CSV 경로 (기본: `<입력파일명>_translated.csv`) |
| `--start frame1` | 1번 염기부터 서열 끝까지 번역 (기본값, CDS 입력용) |
| `--start first-atg` | 첫 ATG부터 그 틀의 첫 종결 코돈까지 번역 (5'UTR이 있는 mRNA 입력용) |
| `--start longest-orf` | 정방향 3개 틀에서 가장 긴 ORF를 번역 (정체를 모르는 서열용) |
| `--alt-starts` | `first-atg`/`longest-orf`에서 유전 코드의 대체 개시 코돈(GTG, TTG 등)도 찾음 |
| `--table N` | NCBI 유전 코드 번호 (기본 1: 표준, 2: 척추동물 미토콘드리아, 11: 세균) |
| `--strict` | 경고도 오류로 취급해 완전한 CDS만 유효로 인정 |

## 검증 규칙

번역이 불가능한 경우는 **오류**(무효, 번역하지 않음), 번역은 가능하지만 확인이 필요한 경우는 **경고**로 기록합니다.

- 오류: 빈 서열, 허용되지 않은 문자, T와 U 혼재, 3염기 미만, 첫 코돈이 종결 코돈, 개시 코돈을 찾지 못함
- 경고: 길이가 3의 배수가 아님, 개시 코돈 없음 / 대체 개시 코돈으로 시작, 종결 코돈으로 끝나지 않음,
  중간 종결 코돈, 모호 염기 N, 갭 문자 제거, 중복 ID

RNA는 U→T로 바꿔 처리하며, 개시·종결 코돈 목록은 `--table`의 유전 코드를 따릅니다.

## 출력 CSV 열

`ID, Description, Seq_Type, Length, GC_Content, Start_Pos, End_Pos, Is_Valid, Errors, Warnings,
Protein_Full, Protein_To_Stop, Protein_Length`

- `Protein_Full`: 번역 구간 전체 번역 (`*` = 종결 코돈)
- `Protein_To_Stop`: 첫 종결 코돈 직전까지의 단백질
- `Start_Pos`/`End_Pos`: 번역 구간 (1-based, 갭 제거 후 좌표)

## 검증 (`validation/`)

### 1. 실제 indel 돌연변이

NCBI RefSeq에서 CDS를 내려받아 HGVS 표기대로 indel을 적용하고, HGVS p. 표기에서 계산한 단백질 길이와 비교합니다.

| 유전자 | 변이 | 질환 | 종류 |
|---|---|---|---|
| HBB | c.126_129del | 베타지중해빈혈 | −4 nt, frameshift |
| CFTR | c.1521_1523del (ΔF508) | 낭포성 섬유증 | −3 nt, in-frame |
| BRCA1 | c.68_69del (185delAG) | 유전성 유방암 | −2 nt, frameshift |
| BRCA2 | c.5946del (6174delT) | 유전성 유방암 | −1 nt, frameshift |
| HEXA | c.1274_1277dup | 테이-삭스병 | +4 nt, frameshift |
| CCR5 | c.554_585del (Δ32) | HIV 저항성 | −32 nt, frameshift |

```bash
python validation/build_indel_fasta.py      # RefSeq 다운로드 (data/에 캐시) + FASTA 생성
python fasta_translate.py validation/indel_test.fasta -o validation/indel_translated.csv
python validation/compare_results.py        # 결과: 12/12 통과
```

### 2. 개시 코돈으로 시작하지 않는 서열

5'UTR 포함 mRNA, 틀이 어긋난 CDS, CDS 내부 조각, 첫 코돈이 종결 코돈, GTG 시작 등 8가지 경우.

```bash
python validation/build_no_start_fasta.py
python fasta_translate.py validation/no_start_test.fasta -o validation/ns_first-atg_t1.csv --start first-atg
```

위 명령은 결과를 `validation/ns_<모드>_t<유전코드>.csv`로 저장합니다 (저장소에는 포함하지 않음).

## 변이 카탈로그 분석 (`catalog_analysis/`)

ClinVar 등에서 모은 indel 변이 목록(CSV)을 받아, 각 변이를 RefSeq 전사체에 적용하고
`fasta_translate.py`로 번역한 뒤 정상/돌연변이 단백질의 변화 양상을 표와 그림으로 정리합니다.

### 1. 입력 카탈로그 준비

저장소에는 카탈로그 파일이 없으므로 직접 만들어야 합니다. 기본 경로는 저장소 최상위의
`indel_variant_catalog.csv`이며, UTF-8 CSV에 다음 열이 필요합니다.

| 열 | 예시 | 비고 |
|---|---|---|
| `분류` | `Pathogenic` | `Pathogenic` / `VUS` / `Benign` 중 하나 (시각화에서 사용) |
| `유전자` | `BRCA1` | UniProt 도메인 검색에 사용 |
| `변이(HGVS)` | `NM_007294.4:c.68_69del` | 전사체 **버전 포함** |
| `단백질 변화` | `p.Glu23fs` | 계산 결과와 대조. 없으면 `-` |
| `변이 종류`, `영향` | `2bp 결실`, `frameshift` | 결과 표에 그대로 옮김 |
| `ClinVar 분류`, `ClinVar ID` | `Pathogenic`, `17662` | 결과 표에 그대로 옮김 |

지원하는 HGVS 표기: 단백질 코딩 전사체(`NM_`)의 `del`, `dup`, `ins<염기>`.
좌표는 코딩(`c.68`), 5'UTR(`c.-204`), 3'UTR(`c.*772`), 인트론(`c.345+1`)을 모두 받습니다.
치환(`c.68A>G`)과 `delins`는 지원하지 않습니다.

### 2. 번역 및 비교

```bash
python catalog_analysis/translate_catalog.py [카탈로그.csv]
```

1. 카탈로그의 RefSeq 전사체를 NCBI에서 내려받습니다 (`catalog_analysis/data/`에 캐시).
2. 변이를 mRNA 전체(5'UTR + CDS + 3'UTR)에 적용하고, 정상 CDS 시작 위치부터 mRNA 끝까지를
   `fasta_translate.py --start first-atg`로 번역합니다.
   frameshift가 원래 종결 코돈을 지나 3'UTR까지 읽히는 경우와, 개시 코돈이 사라져
   하류 ATG에서 번역이 시작되는 경우도 반영됩니다.
3. 인트론 변이는 성숙 mRNA 서열이 바뀌지 않으므로 번역하지 않습니다 (스플라이싱 영향은 예측 불가).
4. 정상 단백질을 RefSeq에 기록된 단백질 서열과, 계산된 단백질 변화를 카탈로그 표기와 대조해 콘솔에 보고합니다.

결과 파일 (`catalog_analysis/`):

| 파일 | 내용 |
|---|---|
| `indel_protein_changes.csv` | 변이별 정상/변이 단백질 길이, 보존율, 계산된 HGVS p. 표기 (예: `p.Glu23Valfs*17`), 변화 양상 설명, 변화 지점 주변 서열, 카탈로그 대조 결과 |
| `catalog_sequences.fasta` | 번역에 넣은 정상·돌연변이 서열 |
| `catalog_translated.csv` | `fasta_translate.py` 출력 그대로 |

### 3. 시각화

```bash
python catalog_analysis/visualize.py
```

`translate_catalog.py` 결과를 읽어 `catalog_analysis/figures/`에 저장합니다.

| 파일 | 내용 |
|---|---|
| `1_protein_length.png` | 정상 길이를 100%로 한 막대 그래프. 남은 정상 서열 / frameshift로 바뀐 서열 / 잃어버린 부분 / in-frame 결실 위치를 구분 |
| `2_alignment_frameshift.png`, `2_alignment_inframe.png` | 변화 지점의 정상·변이 서열 정렬. 아미노산 성질별 색, 달라진 아미노산 강조 (변이별 개별 그림은 `alignments/`) |
| `3_domain_lollipop.png` | UniProt 도메인 지도 위 변이 위치. 색 = 분류, 모양 = 변이 종류 |
| `domain_hits.csv` | 변이가 놓인 도메인, frameshift로 소실·절단되는 도메인 |

도메인은 UniProt REST API에서 사람(9606) 검수 항목의 Domain / Zinc finger / DNA binding /
Transmembrane 주석을 가져옵니다 (`catalog_analysis/domains.py`). UniProt 정식 서열과 RefSeq
아이소폼이 다르면 도메인 서열을 RefSeq 단백질에서 찾아 좌표를 옮깁니다.

그림의 한글은 Windows의 `Malgun Gothic` 글꼴을 사용합니다. 다른 운영체제에서는
`visualize.py`의 `font.family`를 설치된 한글 글꼴로 바꿔야 합니다.

## 한계

- 기준 서열과 비교하지 않으므로, ΔF508처럼 3의 배수 길이의 in-frame indel은 경고 없이 정상 서열로 처리됩니다.
- `longest-orf`는 정방향 가닥만 검색합니다.
- 카탈로그 분석의 도메인 표는 UniProt의 "Region" 주석(예: APC의 β-catenin 결합 반복,
  RUNX1의 전사 활성화 영역)을 쓰지 않으므로, 이런 기능 영역의 소실은 "소실 도메인"에 잡히지 않습니다.
- 서열 번역은 단백질이 얼마나 바뀌는지를 보여줄 뿐 병원성을 판정하지 않습니다.
