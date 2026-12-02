# 근연종 어구티 DNA 비교 자료 (커밋됨, 합계 약 1.1 MB)

출처: Jones M.R., Mills L.S., Jensen J.D., Good J.M. (2020) The origin and spread of locally adaptive seasonal camouflage in snowshoe hares. *The American Naturalist* 196:316–332.
Dryad: https://doi.org/10.5061/dryad.8gtht76km (CC0). 2.78 GB 짜리 `.fa` 는 쓰지 않습니다.

| 파일 | 내용 (Dryad README 요약) |
|---|---|
| `WA.finemap.phased.vcf.gz` | 워싱턴 개체군 + 기준 패널, 어구티 표적 포획 변이 (Beagle 4.1 phasing) |
| `OR.finemap.phased.vcf.gz` | 오리건 개체군 + 기준 패널, 같은 형식 |
| `agouti_finemap_probes.bed` | 어구티 주변 탐침 96개 (100 bp, chr4:5,250,800–5,847,200) |
| `mtDNA_fullassembly.trimmed.fas` | 미토콘드리아 유전체 정렬 62개 × 16,251 bp (눈덧신토끼 56, 검은꼬리잭토끼 5 `_BTJR`, 집토끼 `rabbit`) |
| `WA.introg.tracts.95.bed` | 겨울 갈색 워싱턴 개체 한 마리 유전체의 잭토끼 유래 조각 1,878개 (PhyloNet-HMM, 확률 ≥ 0.95, ≥ 10 kb). 열: 염색체, 시작, 끝, 길이, 다섯째 열(설명 없음) |

좌표는 원 논문이 토끼 참조(OryCun2.0)에 맞춰 만든 눈덧신토끼 의사 참조 유전체 기준입니다. ASIP 위치는 Ensembl OryCun2.0 (chr4:5,435,027–5,439,803, 음성 가닥)을 썼습니다.

## 파일에서 확인한 것

- 두 VCF 에 모두 있는 24마리 = 원 논문의 기준 패널(겨울 흰색 동형접합: 몬태나 5 + 워싱턴·오리건 19). 나머지는 워싱턴 35, 오리건 47 (논문의 TMRCA 분석 표본 수와 같음).
- 합치면 106마리 = 논문의 워싱턴 37, 오리건 64, 몬태나 5.
- 패널 개체의 출신은 파일에 없어 `config/agouti_panel_origin.tsv` 에 근거와 함께 적었습니다 (워싱턴 2마리는 미토콘드리아 파일 이름표, 나머지는 개수로 추정).
- 어구티 VCF 에는 잭토끼가 없습니다.
