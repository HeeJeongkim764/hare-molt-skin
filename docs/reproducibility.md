# 재현성 확인 기록

안내서 13절: "결과 파일이 없는 새 작업 사본에 입력과 코드만 복사하고, 설명서 순서대로 다시 실행한다."

## 방법

```bash
git clone https://github.com/<아이디>/hare-molt-skin.git hare-check   # 또는 폴더를 새 이름으로 복사
cd hare-check
pip install -r requirements.txt
python run_all.py           # 결과를 처음부터 다시 만듦
python scripts/verify.py    # 레포의 기준 결과(results/reference)와 비교
python tests/test_cases.py  # 테스트 13개 → docs/test_record.md
```

`results/` 의 그림·표를 지운 뒤 실행해도 같은 결과가 만들어집니다. `verify.py` 는 17개 결과표를 상대 오차 10⁻⁶ 까지 비교합니다.

## 기록

| 날짜 | 컴퓨터 / 운영체제 | Python | 방법 | verify.py 결과 | 테스트 |
|---|---|---|---|---|---|
| 2026-11-30 | AI 작업 환경 (Linux) | 3.13.18 | 새 폴더에 git clone, results 삭제 후 재실행 | 재현 성공 (17/17) | 13/13 통과 |
| ✏️ | ✏️ 내 컴퓨터 (예: Windows 11) | ✏️ | ✏️ | ✏️ | ✏️ |

✏️ 위 마지막 줄은 내 컴퓨터에서 직접 실행한 뒤 채우세요. 버전은 AI가 말한 값이 아니라 실제로 설치된 값을 적습니다.

```bash
python --version
python -m pip freeze > requirements-freeze.txt   # 실제 설치된 패키지 버전 전체 기록
```
