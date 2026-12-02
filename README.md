# 눈덧신토끼 털갈이: 어구티 변화는 조절일까, 피부 구성 변화일까?

![Python](https://img.shields.io/badge/python-3.9+-3776AB?style=flat-square&logo=python&logoColor=white)
![License](https://img.shields.io/badge/license-MIT-blue?style=flat-square)
![Runtime](https://img.shields.io/badge/runtime-%3C1%20min-brightgreen?style=flat-square)

눈덧신토끼(*Lepus americanus*)는 같은 개체가 겨울엔 흰색, 여름엔 갈색으로 털색을 바꿉니다.
기존 연구(Ferreira et al. 2017)는 봄 털갈이 단계별 피부 전사체를 유전자 하나씩 비교해, 털색 유전자 **어구티(ASIP)** 가 흰색 단계에서 높다는 것을 보였습니다.

그런데 털갈이 중인 피부는 모낭이 자라고 멈추면서 **세포 구성 자체가 바뀝니다.**
그래서 어구티 발현이 달라졌을 때, 세포가 조절을 바꾼 건지 어구티를 만드는 세포가 늘어난 건지 구분할 수 없습니다.

이 레포는 같은 공개 데이터를 **유전자 하나가 아니라 세포 유형 표지 유전자 묶음 단위로** 다시 분석해 이 질문에 답합니다.
그리고 털색이 **반대 방향**(갈색 → 흰색)으로 바뀌는 산토끼(*Lepus timidus*)의 가을 털갈이에 같은 분석을 적용해, 어구티가 **털색**을 따르는지 **털갈이 시기**를 따르는지 확인합니다.
마지막으로, 털색을 바꾸지 않는 근연종 **검은꼬리잭토끼**에서 어구티 부위가 들어와 "겨울에도 갈색"인 눈덧신토끼가 생겼는지 **DNA 수준**에서 확인합니다 (확장 2).

## 분석 방법

| 단계 | 내용 |
|---|---|
| 1. 데이터 | 5마리 × 털갈이 3단계(W 흰색, I 중간, B 갈색) = 15샘플, TPM ≥ 1 필터, log2(TPM+1) |
| 2. 품질 확인 | 샘플 간 상관, PCA (원래 값 / 개체 평균 제거 후) |
| 3. 세포 유형 표지 점수 | 멜라닌세포, 진피유두, 모간, 내근초, 표피, 세포분열 표지 유전자의 z-점수 평균 ([`config/marker_sets.tsv`](config/marker_sets.tsv)) |
| 4. 어구티 보정 | 어구티 단계 효과를 각 표지 점수로 보정했을 때 얼마나 남는지 |
| 5. 통계 | 개체 안에서만 단계 라벨을 섞는 **정확 순열검정** (눈덧신토끼 6⁵ = 7,776가지, 산토끼 6⁴ = 1,296가지 전부) |
| 6. 봄·가을 비교 | 두 털갈이를 색 라벨이 아니라 **털갈이 진행 순서(초기·중간·후기)** 로 맞춰 비교 |

- 같은 개체에서 세 단계를 모두 채취한 짝지은 설계라, 모든 비교는 **개체 평균을 뺀 값**으로 합니다.
- 무작위 요소가 없는 정확 검정이라 **어느 컴퓨터에서 돌려도 결과가 같습니다.**
- 원 논문이 발현 차이 유전자로 보고한 유전자(KRT71, RUNX1 등)는 순환 논리를 피하려고 표지 세트에서 뺐습니다.

## 바로 실행 (시연용)

```bash
git clone https://github.com/<아이디>/hare-molt-skin.git
cd hare-molt-skin
pip install -r requirements.txt
python run_all.py            # 분석 전체 (1분 이내)
python scripts/verify.py     # 저장된 기준 결과와 같은지 확인 → "재현 성공"
```

Windows, macOS, Linux 모두 Python만 있으면 됩니다. 인터넷이 없어도 됩니다(분석용 데이터가 레포에 포함).
테스트는 `python tests/test_cases.py` (18개, 결과는 [`docs/test_record.md`](docs/test_record.md)에 자동 기록).

> 과제 제출물 목록과 기록 문서는 [`SUBMISSION.md`](SUBMISSION.md) 에 정리되어 있습니다.

## 실행 설명서 (안내서 표 10)

| 항목 | 내용 |
|---|---|
| 질문과 입력 | 털갈이 중 어구티(ASIP) 변화가 세포 구성 변화로 설명되는가? 입력: 눈덧신토끼 봄 털갈이 15샘플(5마리 × 3단계), 산토끼 가을 털갈이 12샘플(4마리 × 3단계)의 실제 RNA-seq 유전자 발현표 (Dryad 공개 자료). 확장 2: 눈덧신토끼 106마리 어구티 부위 phased VCF, 미토콘드리아 유전체 62개, 잭토끼 유래 조각 1,878개 (Jones et al. 2020 Dryad) |
| 환경 | 기준 실행: Python 3.13, pandas 3.0, numpy 2.5, matplotlib 3.11 (Linux). 내 컴퓨터의 실제 버전은 [`docs/reproducibility.md`](docs/reproducibility.md) 에 기록 |
| 조건 | TPM ≥ 1 인 샘플이 3개 이상인 유전자만 사용, log2(TPM+1), 개체 평균 제거, 표지 세트는 유전자 2개 이상 찾았을 때만 점수 계산, 단계 W(흰색)·I(중간)·B(갈색), 털갈이 진행 순서는 봄 W→I→B / 가을 B→I→W, 유전자 이름은 토끼 Ensembl 우선·마우스 보조. 확장 2: 두 VCF 공통 위치만, 하플로타입 2무리 군집(UPGMA 후 중심 재배정), 흰색 무리 = 기준 패널이 속한 무리, 탐침 블록 잭나이프, 초점 위치 chr4:5,480,355 기준 EHH, 미토콘드리아는 p-거리 + 이웃결합(집토끼로 뿌리) |
| 실행 | 레포 폴더에서 `pip install -r requirements.txt` → `python run_all.py` → `python scripts/verify.py` → `python tests/test_cases.py` |
| 결과 | `results/**/tables/*.csv`(30개), `results/**/figures/*.png`, `results/summary.md`, `results/comparison/summary.md`, `results/agouti_dna/summary.md`, 테스트 기록 `docs/test_record.md` |
| 한계 | 표지 점수는 세포 비율을 직접 잰 값이 아님, "함께 움직인다"는 관찰이지 원인이 아님, 개체 수가 적음(5·4마리), 두 종은 다른 전사체·주석이라 발현값을 직접 비교하지 않음. 확장 2: 개체 털색은 유전자형으로 추정한 값, 어구티 VCF 에 잭토끼 없음, 유입 조각은 한 마리 결과 |

## 주요 결과 (실제 데이터)

1. **개체 차이가 크다.** 원래 값의 PCA에서는 개체가 섞여 있지만, 개체 평균을 빼면 PC1을 따라 흰색 → 중간 → 갈색 순으로 정렬됩니다. 짝지은 설계에서 개체 효과를 빼야 하는 이유입니다.
2. **어구티는 흰색 단계에서 높다.** 평균 TPM 13.7(흰색) vs 1.9(중간) vs 1.6(갈색), 개체 내 정확 순열검정 p = 0.024. 원 논문의 결과를 다른 방법으로 재확인했습니다.
3. **세포 유형 점수 중 단계에 따라 뚜렷이 변하는 것은 세포분열 점수뿐이다** (p = 0.0008, 흰색 단계에서 가장 높음). 멜라닌세포·진피유두·모간 점수는 단계 효과가 유의하지 않았습니다.
4. **어구티 변화는 세포분열 상태와 구분되지 않는다.** 세포분열 점수로 보정하면 어구티 단계 효과의 28%만 남고(p = 0.20), 멜라닌세포(86% 남음)나 진피유두(68% 남음)로 보정하면 대부분 남습니다(p < 0.05).

→ 어구티 발현 변화는 멜라닌세포나 진피유두 세포의 양으로는 설명되지 않고, 모낭주기의 세포분열 상태와 함께 움직입니다. 다만 표지 점수는 세포 비율을 직접 잰 값이 아니므로, 이는 원인이 아니라 "함께 변한다"는 관찰입니다. 표피 세트는 6개 중 2개 유전자만 찾아서 해석하지 않았습니다.

### 확장: 산토끼 가을 털갈이 (갈색 → 흰색)

봄 털갈이에서는 초기 = 흰색이라, "어구티가 털색을 따른다"와 "털갈이 시기를 따른다"를 구분할 수 없습니다.
가을 털갈이는 초기 = 갈색, 후기 = 흰색이라 두 가설의 예측이 갈립니다.

| | 털갈이 초기 | 후기 | 어구티 초기 − 후기 (log2) | p | 어구티 흰색 − 갈색 |
|---|---|---|---|---|---|
| 눈덧신토끼 봄 (5마리) | 흰색 | 갈색 | +2.33 | 0.014 | **+2.33** |
| 산토끼 가을 (4마리) | 갈색 | 흰색 | +1.43 | 0.023 | **−1.43** |

5. **산토끼에서도 어구티는 털갈이 초기에 높다.** 초기(갈색)가 후기(흰색)보다 약 2.7배 높고(p = 0.023), "흰색 − 갈색"은 눈덧신토끼와 **부호가 반대**입니다. 어구티는 털색 라벨이 아니라 **털갈이 진행 시기**를 따라 움직입니다.
6. **세포분열과의 연결은 약하게만 재현된다.** 산토끼의 세포분열 점수는 중간 단계에서 가장 높았고, 초기−후기 차이(p = 0.20)와 어구티와의 개체 내 상관(r = 0.55, p = 0.18)은 같은 방향이지만 유의하지 않았습니다.
7. **민감도 분석.** 원 논문은 한 마리를 제외했지만 어느 개체인지 밝히지 않았습니다. 다른 개체와 상관이 가장 낮은 3112(z = −1.27, 뚜렷한 이상치는 아님)를 빼도 방향은 같았지만(+1.40) 3마리라 유의하지 않았습니다(p = 0.083, 가능한 최소 p 0.0093).

→ **어구티가 털갈이 초기에 높다는 패턴은 반대 방향 털갈이에서도 재현되어, 어구티는 털색보다 털갈이 시기를 따른다는 쪽을 지지합니다.** 다만 "세포분열과 함께 움직인다"는 연결은 가을에서 약해, 두 계절의 모낭주기 진행이 같은지는 더 확인이 필요합니다.

![봄·가을 비교](results/comparison/figures/fig5_season_comparison.png)

### 확장 2: 근연종 어구티 DNA 비교 (교수님 피드백: "어구티가 다른 종에서는 어떤 효과를 내는가")

발현 분석은 "어구티가 털갈이 초기의 스위치"라는 것을 보였습니다. 그렇다면 **겨울에도 갈색인 눈덧신토끼는 이 스위치를 어디서 얻었을까?**
원 연구팀(Jones et al. 2020)이 공개한 작은 파일들(약 1 MB, 레포에 포함)로 세 가지를 확인했습니다. 전체 수치는 [`results/agouti_dna/summary.md`](results/agouti_dna/summary.md).

8. **어구티 부위는 깊게 갈린 두 하플로타입으로 나뉜다.** 106마리의 하플로타입 212개를 털색 정보 없이 차이만으로 나누면, 원 논문이 겨울 흰색 동형접합으로 고른 기준 패널 24마리의 하플로타입이 **100%** 한 무리에 들어갑니다(→ 흰색 무리). 무리 사이 차이는 무리 안 차이의 **4–6배**(0.559 vs 0.088·0.142, 변이 위치당)라, 같은 종 안의 흔한 변이가 아니라 오래 따로 지낸 두 계통입니다.
9. **갈색 대립유전자는 최근에 빠르게 퍼졌다.** 털색과 일치한다고 보고된 위치(ASIP 전사 시작점에서 약 41 kb 위쪽, 조절 부위)에서 같은 하플로타입이 유지되는 거리가 갈색 대립유전자는 **60–76 kb**, 흰색은 **5–7 kb** 입니다(EHH). 선택적 휩쓸림의 흔적입니다.
10. **어구티는 잭토끼에서 들어온 조각 중 상위 0.5% 길이.** 겨울 갈색 개체 유전체의 잭토끼 유래 조각 1,878개 중 어구티 조각(209 kb)은 길이 **9위**, 중앙값(19.6 kb)의 10.7배입니다.
11. **미토콘드리아는 예상과 달랐다.** 처음엔 "미토콘드리아는 종끼리 묶일 것"이라고 예상했지만, 워싱턴·오리건 눈덧신토끼의 상당수가 다른 눈덧신토끼보다 **잭토끼에 훨씬 가까운** 미토콘드리아를 가졌습니다(거리 0.016 vs 0.077; 이전 연구가 보고한 오래전 유입과 같은 결과). 그런데 두 미토콘드리아 계통이 섞인 워싱턴에서, **갈색 대립유전자는 미토콘드리아 계통과 상관없이** 퍼져 있었습니다(보유 비율 92% vs 92%, Fisher p = 1.00).

→ **겨울에도 갈색인 눈덧신토끼는 털색을 바꾸지 않는 근연종 검은꼬리잭토끼에게서 어구티 조절 부위를 받았고, 그 부위만 따로 최근에 강하게 퍼졌습니다.** 같은 어구티 부위가 잭토끼에서는 "1년 내내 갈색", 눈덧신토끼에 들어와서는 "겨울에도 갈색"이라는 다른 결과를 냅니다. 이 분석은 공개 자료의 재분석이며, 기여는 원 논문의 결론을 독립적인 방법(군집·EHH·계통수)으로 다시 확인하고 발현 결과와 연결한 것입니다.

![어구티 하플로타입](results/agouti_dna/figures/fig7_agouti_haplotypes.png)

## 결과 파일

`run_all.py` 를 실행하면 아래 파일이 만들어집니다. 숫자 요약은 [`results/summary.md`](results/summary.md) 에 자동으로 정리됩니다.

| 그림 | 내용 |
|---|---|
| ![](results/figures/fig1_sample_correlation.png) | 샘플 간 상관 (개체별로 묶음) |
| ![](results/figures/fig2_pca.png) | PCA: 개체 평균을 빼면 단계별로 갈라지는지 |
| ![](results/figures/fig3_marker_scores.png) | 세포 유형 표지 점수의 단계별 변화 (회색 선 = 한 마리) |
| ![](results/figures/fig4_asip_adjusted.png) | 어구티 단계 효과가 표지 점수 보정 후 얼마나 남는지 |
| ![](results/comparison/figures/fig5_season_comparison.png) | 봄·가을 털갈이를 진행 순서로 맞춘 비교 (점 색 = 실제 털색) |

| ![](results/agouti_dna/figures/fig7_agouti_haplotypes.png) | 어구티 하플로타입 212개, EHH, 다양성, 개체군별 유전자형 |
| ![](results/agouti_dna/figures/fig8_mtDNA_tree.png) | 미토콘드리아 계통수 + 개체별 어구티 대립유전자, 워싱턴의 계통별 유전자형 |
| ![](results/agouti_dna/figures/fig9_introgression_tracts.png) | 잭토끼 유래 조각 길이 분포와 유전체 위치 |

산토끼 결과는 같은 구성으로 `results/mountain/` (4마리)과 `results/mountain_without_3112/` (3마리)에, 비교는 [`results/comparison/summary.md`](results/comparison/summary.md) 에 있습니다.

| 표 (`results/tables/`, TSV 와 같은 내용의 CSV 도 함께 저장) | 내용 |
|---|---|
| `stage_tests.tsv` | 표지 점수와 어구티의 단계 효과, 정확 p값 |
| `asip_adjusted.tsv` | 보정 변수별 개체 내 상관, 남은 단계 효과 비율, 보정 후 p값 |
| `marker_scores.tsv` | 샘플별 표지 점수 |
| `marker_coverage.tsv` | 표지 유전자 중 실제로 찾은 것 / 없는 것 |
| `pca_coordinates.tsv` | PCA 좌표 |
| `mountain/tables/individual_outlier_check.tsv` | 산토끼 개체별 다른 개체와의 평균 상관 (이상 개체 판단 근거) |
| `comparison/tables/season_comparison.tsv` | 봄·가을 비교 수치 (초기−후기, 흰색−갈색, 세포분열 상관) |
| `agouti_dna/tables/agouti_individuals.tsv` | 106마리의 개체군, 하플로타입 무리, 초점 위치 유전자형 |
| `agouti_dna/tables/agouti_diversity.tsv`, `agouti_sites.tsv` | 무리 안·사이 다양성(잭나이프 SE), 위치별 대립유전자 빈도 |
| `agouti_dna/tables/agouti_ehh*.tsv`, `agouti_focal_concordance.tsv` | EHH 곡선과 범위, 군집 ↔ 초점 위치 일치표 |
| `agouti_dna/tables/mt_*.tsv`, `agouti_dna/mt_tree_nj.nwk` | 미토콘드리아 거리·계통·잭나이프, 계통별 어구티 유전자형과 검정, 계통수(Newick) |
| `agouti_dna/tables/introgression_tracts_summary.tsv` | 유입 조각 수·길이, 어구티 조각 순위 |

## 재현성 확인

- `python scripts/verify.py` : 방금 만든 결과표를 레포의 기준 결과(`results/reference/`)와 비교합니다. 숫자는 상대 오차 10⁻⁶ 까지 같으면 일치로 봅니다.
- `python tests/test_pipeline.py` : 실제 데이터 없이 합성 데이터로 전체 흐름을 검증합니다. 효과를 심어 둔 데이터에서 그 효과만 정확히 찾아내는지, 같은 입력으로 두 번 돌렸을 때 결과가 같은지 확인합니다.

## 데이터 준비 (처음 한 번만)

분석용 데이터(`data/processed/`)는 이미 레포에 들어 있으므로 이 단계는 필요 없습니다. 원자료부터 다시 만들고 싶을 때만 실행하세요.

1. [`data/raw/README.md`](data/raw/README.md) 의 파일을 Dryad에서 내려받아 `data/raw/` 에 둡니다.
2. 실행:

```bash
python scripts/prepare_data.py --tar data/raw/Lep_ame_RSEM.out.genes.results.tar \
    --fasta data/raw/Lep_ame_filtered_skin_transcriptome.fasta \
    --biomart data/raw/biomart_rabbit.tsv data/raw/biomart_mouse.tsv
```

- 샘플 이름에서 개체(A–E)와 단계(W/I/B)를 자동으로 읽습니다. 확실하지 않으면 `data/processed/samples_template.tsv` 를 만들고 멈추니, 채운 뒤 `--samples` 로 다시 실행합니다.
- 유전자 이름은 Trinity 조각 → Ensembl ID(FASTA 헤더) → 유전자 기호(BioMart) 순서로 붙입니다. 처리 기록은 `data/processed/prepare_report.txt` 에 남습니다.

산토끼:

```bash
python scripts/prepare_data.py --tar data/raw/Lep_tim_RSEM_gene_and_isoform_results.tar \
    --blast data/raw/Lep_tim_into_OryCun2.0.blast data/raw/Lep_tim_into_GRCm38.blast \
    --biomart data/raw/biomart_rabbit.tsv data/raw/biomart_mouse.tsv --out data/processed_mountain
```

- 유전자 이름은 BLAST 최고 hit(토끼 우선, 없으면 마우스) → BioMart 로 붙입니다. 이름이 붙은 유전자가 전체 발현의 약 78%를 차지합니다.

3. `python run_all.py` → `python scripts/verify.py --update` 로 기준 결과를 저장하고 커밋합니다.

## 레포 구조

```
hare-molt-skin/
├── run_all.py               # 분석 전체 실행 (두 종 + 비교 + 어구티 DNA)
├── hare/                    # 분석 코드 (data, stats, figures, compare, agouti_dna/_pipeline/_figures)
├── config/marker_sets.tsv   # 세포 유형 표지 유전자
├── config/datasets.tsv      # 데이터셋별 경로와 털갈이 진행 순서
├── config/agouti_panel_origin.tsv # 기준 패널 개체의 출신 개체군과 근거
├── data/processed/          # 눈덧신토끼 분석용 발현표 (커밋됨)
├── data/processed_mountain/ # 산토끼 분석용 발현표 (커밋됨)
├── data/agouti_dna/         # 어구티 VCF·미토콘드리아·유입 조각 (커밋됨, 1 MB)
├── data/raw/                # Dryad 원자료 (커밋 안 함)
├── results/                 # 눈덧신토끼 결과 + mountain/, comparison/, agouti_dna/, reference/
├── scripts/prepare_data.py  # 원자료 → 분석용 데이터
├── scripts/verify.py        # 재현성 확인
├── tests/                   # test_cases.py (제출용 18개), test_pipeline.py (합성 데이터 전체 흐름)
├── docs/                    # 테스트 기록, AI 사용 기록, 생명과학 학습 기록, 재현성 기록
└── SUBMISSION.md            # 제출물 목록과 제출 전 할 일
```

## 한계

- 개체 수가 적어 가능한 가장 작은 p 가 큽니다. 단계 효과 6/6ⁿ, 초기−후기 비교 2/6ⁿ (눈덧신토끼 5마리 0.0008 / 0.0003, 산토끼 4마리 0.0046 / 0.0015, 3마리 0.028 / 0.0093).
- 두 종은 서로 다른 de novo 전사체와 주석 방식(FASTA 헤더 vs BLAST)을 썼으므로, 유전자 발현값을 종 간에 직접 비교하지 않고 같은 분석의 방향과 크기만 비교합니다.
- 어구티는 하나의 유전자를 미리 정해 검정한 것입니다. 원 논문은 전체 유전자에 다중검정 보정을 적용해 산토끼에서 어구티 차이를 유의하게 보지 않았습니다.
- 표지 점수는 세포 비율을 직접 잰 값이 아니라 표지 유전자 발현의 평균입니다.
- 보정 변수도 단계를 따라 변하므로, 보정 후 효과가 줄었다는 것은 "구성 변화와 구분되지 않는다"는 뜻이지 원인을 증명한 것은 아닙니다.
- 유전자 이름은 de novo 전사체를 토끼·마우스 참조에 대응시킨 주석에 의존합니다. 실제로 찾은 표지 유전자는 `marker_coverage.tsv` 에서 확인하세요.
- (확장 2) 개체 털색은 직접 관찰값이 아니라 원 논문처럼 어구티 유전자형으로 추정한 것입니다. 흰색/갈색 이름은 원 논문의 기준 패널로 정했습니다.
- (확장 2) 어구티 VCF 에 잭토끼가 없어 "갈색 하플로타입 = 잭토끼 하플로타입"을 직접 비교하지 못했고, 그 근거는 원 논문의 유입 조각 파일(한 마리)입니다. 기준 패널 중 몬태나 5마리는 개수로 추정했습니다.
- (확장 2) 원 논문 본문은 유입 조각 길이 "중앙값 28,940 bp"라고 적었지만 Dryad 파일로 계산하면 중앙값 19,624 bp, 평균 28,956 bp 입니다.

## 확장 계획

- ~~산토끼 가을 털갈이에서 재현~~ → 완료 (확장 1)
- ~~근연종에서 어구티 효과: 잭토끼 유래 어구티 부위의 DNA 비교~~ → 완료 (확장 2)
1. 마우스 피부·모낭 단일세포 RNA-seq을 참조로 쓰는 본격적인 세포 비율 분해(deconvolution)
2. 가을 털갈이에서 세포분열 점수가 중간 단계에서 가장 높은 이유: 두 계절의 단계 정의가 모낭주기의 같은 시점인지 확인
3. 발현과 DNA 연결: 겨울 갈색(BB)과 흰색(WW) 눈덧신토끼의 털갈이 피부에서 어구티 발현 시기를 직접 비교 (조절 부위 변이가 "스위치 시점"을 바꾸는지)

## 데이터 출처

| 데이터 | 출처 |
|---|---|
| 눈덧신토끼 봄 털갈이 | Ferreira M.S. et al. (2017) The transcriptional landscape of seasonal coat colour moult in the snowshoe hare. *Molecular Ecology*. Dryad doi:[10.5061/dryad.7v1m1](https://doi.org/10.5061/dryad.7v1m1) · SRA SRR5468532–SRR5468561 |
| 근연종 어구티 DNA 비교 | Jones M.R. et al. (2020) The origin and spread of locally adaptive seasonal camouflage in snowshoe hares. *The American Naturalist* 196:316–332. Dryad doi:[10.5061/dryad.8gtht76km](https://doi.org/10.5061/dryad.8gtht76km) (CC0). 배경: Jones et al. (2018) *Science* 360:1355; 미토콘드리아 유입 Cheng et al. (2014) *Mol Ecol*, Melo-Ferreira et al. (2014) *Mol Ecol* |
| ASIP 위치 | Ensembl OryCun2.0, ENSOCUG00000011138 (chr4:5,435,027–5,439,803) |
| 산토끼 가을 털갈이 | Ferreira M.S. et al. (2020) Transcriptomic regulation of seasonal coat color change in hares. *Ecology and Evolution* 10:1180–1192. Dryad doi:[10.5061/dryad.x0k6djhfh](https://doi.org/10.5061/dryad.x0k6djhfh) · SRA PRJNA590529 |

## 라이선스

코드는 [MIT](LICENSE). `data/processed/`, `data/processed_mountain/` 의 발현 데이터는 위 Dryad 자료에서 파생되었으며 Dryad 이용 조건을 따릅니다. `data/agouti_dna/` 는 Jones et al. 2020 Dryad 자료(CC0) 원본입니다.
