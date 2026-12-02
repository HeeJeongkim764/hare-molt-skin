#!/usr/bin/env python3
"""제출용 테스트: 정상·경계·오류·연결 테스트를 하나씩 실행하고 결과를 docs/test_record.md 로 기록.

  python tests/test_cases.py

- 각 테스트는 통과(PASS) / 실패(FAIL) 로 기록되고, 실행하지 못한 테스트는 미실행(SKIP)으로 남습니다.
- 손 계산 테스트는 분석 코드(pandas)를 쓰지 않고 표준 라이브러리(csv, math)만으로 다시 계산해 비교합니다.
- 실제 데이터(data/processed, data/processed_mountain)를 임시 폴더에 복사해서 쓰므로 원본은 바뀌지 않습니다.
"""
import csv
import io
import math
import platform
import shutil
import subprocess
import sys
import tempfile
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hare import data, stats  # noqa: E402

PY = sys.executable
TESTS = []


def case(tid, category, title, expected):
    def deco(fn):
        TESTS.append((tid, category, title, expected, fn))
        return fn
    return deco


def run(*args, ok=True):
    r = subprocess.run([PY, "-B", *map(str, args)], capture_output=True, text=True, cwd=ROOT)
    if ok and r.returncode != 0:
        raise AssertionError(r.stderr[-500:] or r.stdout[-500:])
    return r


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
        return fn(*a, **k)


# ------------------------------------------------------------------ 정상
@case("N1", "정상", "실제 데이터 전체 실행", "그림 12개 이상, 결과표 30개, 비교·어구티 DNA 요약 생성")
def t_full(tmp):
    root = tmp / "full"
    for sub in ("processed", "processed_mountain", "agouti_dna"):
        shutil.copytree(ROOT / "data" / sub, root / "data" / sub)
    run(ROOT / "run_all.py", "--root", root)
    figs = list((root / "results").rglob("figures/*.png"))
    tables = list((root / "results").rglob("tables/*.tsv"))
    assert len(figs) >= 12, f"그림 {len(figs)}개"
    assert len(tables) == 30, f"결과표 {len(tables)}개"
    assert (root / "results" / "comparison" / "summary.md").exists()
    assert (root / "results" / "agouti_dna" / "summary.md").exists()
    return f"그림 {len(figs)}개, 결과표 {len(tables)}개"


@case("N2", "정상", "손 계산: 눈덧신토끼 ASIP 흰색−갈색 차이",
      "csv·math 만으로 계산한 값 = 프로그램 stage_tests 의 diff_W_minus_B (소수 6자리)")
def t_hand_asip(tmp):
    # 1) 표준 라이브러리로 직접 계산: log2(TPM+1) → 개체별 평균 빼기 → W 평균 − B 평균
    with open(ROOT / "data" / "processed" / "tpm.tsv") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    header, asip = rows[0], next(r for r in rows if r[0].upper() == "ASIP")
    tpm = dict(zip(header[1:], map(float, asip[1:])))
    with open(ROOT / "data" / "processed" / "samples.tsv") as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    by_ind = {}
    for s in samples:
        by_ind.setdefault(s["individual"], {})[s["stage"]] = math.log2(tpm[s["sample"]] + 1)
    w, b = [], []
    for ind, v in by_ind.items():
        m = sum(v.values()) / 3
        w.append(v["W"] - m)
        b.append(v["B"] - m)
    hand = sum(w) / len(w) - sum(b) / len(b)
    # 2) 프로그램 결과
    st = pd.read_csv(ROOT / "results" / "tables" / "stage_tests.tsv", sep="\t").set_index("feature")
    prog = st.loc["ASIP", "diff_W_minus_B"]
    assert abs(hand - prog) < 1e-6, f"손 계산 {hand:.6f} vs 프로그램 {prog:.6f}"
    means = {st_: sum(tpm[s["sample"]] for s in samples if s["stage"] == st_) / 5 for st_ in "WIB"}
    return (f"손 계산 {hand:.6f} = 프로그램 {prog:.6f}; 단계별 평균 TPM W {means['W']:.1f}, "
            f"I {means['I']:.1f}, B {means['B']:.1f} (W/B = {means['W'] / means['B']:.1f}배)")


@case("N3", "정상", "순열 수와 가능한 최소 p", "6^5 = 7,776, 6^4 = 1,296; 완벽히 일관된 자료에서 p = 6/6^n")
def t_perm(tmp):
    st = pd.read_csv(ROOT / "results" / "tables" / "stage_tests.tsv", sep="\t")
    mt = pd.read_csv(ROOT / "results" / "mountain" / "tables" / "stage_tests.tsv", sep="\t")
    assert st["n_permutations"].dropna().eq(7776).all() and mt["n_permutations"].dropna().eq(1296).all()
    out = []
    for n in (3, 4, 5):
        m = np.tile([1.0, 0.0, -1.0], (n, 1)) + np.arange(n)[:, None] * 0.01
        t = stats.exact_test(m)
        assert abs(t["p_stage"] - 6 / 6 ** n) < 1e-12 and abs(t["p_W_vs_B"] - 2 / 6 ** n) < 1e-12
        out.append(f"{n}마리 {t['p_stage']:.4f}/{t['p_W_vs_B']:.4f}")
    return "순열 수 일치; 최소 p (단계/W vs B): " + ", ".join(out)


# ------------------------------------------------------------------ 경계
@case("B1", "경계", "개체가 2마리뿐인 자료", "오류 없이 분석, 순열 36가지")
def t_two_ind(tmp):
    tpm, samples = data.load(ROOT / "data" / "processed")
    keep = samples[samples["individual"].isin(["A", "B"])]
    lg, _ = data.filter_and_log(tpm[keep["sample"]])
    t = stats.exact_test(stats.to_matrix(lg.loc["ASIP"], keep.reset_index(drop=True)))
    assert t["n_permutations"] == 36
    return f"순열 {t['n_permutations']}가지, ASIP p = {t['p_stage']:.3f}"


@case("B2", "경계", "발현 필터 경계값 (TPM ≥ 1 인 샘플 ≥ 3개)", "TPM 정확히 1.0 인 샘플 3개 → 포함, 2개 → 제외")
def t_filter(tmp):
    cols = [f"s{i}" for i in range(6)]
    tpm = pd.DataFrame([[1.0, 1.0, 1.0, 0, 0, 0], [1.0, 1.0, 0.99, 0, 0, 0]], index=["keep", "drop"], columns=cols)
    lg, n = data.filter_and_log(tpm)
    assert list(lg.index) == ["keep"] and n == 1
    return "정확히 경계값에서 포함/제외 확인"


@case("B3", "경계", "표지 유전자가 1개만 있는 세트", "점수 계산 안 함(NaN) + '표지 유전자 부족'으로 표시")
def t_one_marker(tmp):
    lg = pd.DataFrame(np.random.default_rng(0).normal(size=(3, 6)), index=["G1", "G2", "G3"])
    markers = pd.DataFrame({"set": ["two", "two", "one"], "gene": ["G1", "G2", "G3"]})
    scores, cov = stats.marker_scores(lg, markers)
    assert scores.loc["one"].isna().all() and scores.loc["two"].notna().all()
    return "1개짜리 세트는 NaN, 2개짜리 세트는 점수 계산"


# ------------------------------------------------------------------ 오류
@case("E1", "오류", "단계 라벨이 W/I/B 가 아님", "분명한 오류 메시지와 함께 중단")
def t_bad_stage(tmp):
    s = pd.DataFrame({"sample": ["a", "b", "c"], "individual": ["A"] * 3, "stage": ["W", "I", "X"]})
    try:
        data.check_design(s)
    except SystemExit as e:
        assert "W/I/B" in str(e)
        return "중단 메시지: " + str(e).splitlines()[0]
    raise AssertionError("중단되지 않음")


@case("E2", "오류", "한 개체에 단계 하나가 빠짐", "개체마다 W/I/B 가 하나씩이어야 한다는 메시지로 중단")
def t_missing_stage(tmp):
    s = pd.DataFrame({"sample": list("abcde"), "individual": ["A", "A", "A", "B", "B"],
                      "stage": ["W", "I", "B", "W", "I"]})
    try:
        data.check_design(s)
    except SystemExit as e:
        assert "정확히 하나씩" in str(e)
        return "중단 확인"
    raise AssertionError("중단되지 않음")


@case("E3", "오류", "샘플 이름에서 개체·단계를 못 읽음", "추측하지 않고 samples_template.tsv 를 만든 뒤 중단")
def t_unreadable(tmp):
    from prepare_data import build_samples
    out = tmp / "tmpl"
    try:
        quiet(build_samples, ["S01", "S02", "S03"], None, out)
    except SystemExit:
        assert (out / "samples_template.tsv").exists()
        return "템플릿 생성 후 중단"
    raise AssertionError("중단되지 않음")


@case("E4", "오류", "분석용 데이터 파일이 없음", "prepare_data.py 를 먼저 실행하라는 안내로 중단")
def t_no_data(tmp):
    try:
        data.load(tmp / "empty")
    except SystemExit as e:
        assert "prepare_data.py" in str(e)
        return "안내 메시지 확인"
    raise AssertionError("중단되지 않음")


# ------------------------------------------------------------------ 연결
@case("C1", "연결", "prepare_data 출력 → 분석 입력", "samples.tsv 열 이름과 tpm.tsv 샘플 열이 일치하고 data.load 가 읽음")
def t_link_prepare(tmp):
    msgs = []
    for d in ["processed", "processed_mountain"]:
        s = pd.read_csv(ROOT / "data" / d / "samples.tsv", sep="\t")
        t = pd.read_csv(ROOT / "data" / d / "tpm.tsv", sep="\t", index_col=0, nrows=1)
        assert list(s.columns) == ["sample", "individual", "stage"]
        assert set(s["sample"]) == set(t.columns), "샘플 이름 불일치"
        tpm, samples = data.load(ROOT / "data" / d)
        msgs.append(f"{d}: 샘플 {len(samples)}개, 유전자 {len(tpm)}개")
    return "; ".join(msgs)


@case("C2", "연결", "새 폴더에서 재실행한 결과 = 기준 결과", "verify.py 가 30개 표 모두 '일치'")
def t_link_verify(tmp):
    root = tmp / "full"
    if not (root / "results").exists():
        raise RuntimeError("N1 결과 없음")
    shutil.copytree(ROOT / "results" / "reference", root / "results" / "reference")
    out = run(ROOT / "scripts" / "verify.py", "--results", root / "results").stdout
    assert "재현 성공" in out
    return out.strip().splitlines()[-1]


@case("C3", "연결", "CSV 내보내기 = TSV 결과표", "30개 표 모두 행·열·값 동일")
def t_link_csv(tmp):
    n = 0
    res = tmp / "full" / "results"
    for p in res.rglob("tables/*.tsv"):
        if "reference" in p.relative_to(res).parts:   # 기준 결과 폴더는 CSV 를 만들지 않음
            continue
        a = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        b = pd.read_csv(p.with_suffix(".csv"), dtype=str, keep_default_na=False, encoding="utf-8-sig")
        assert a.equals(b), p.name
        n += 1
    assert n == 30
    return f"{n}개 표 일치"


# ------------------------------------------------------------------ 근연종 어구티 DNA 비교
@case("N4", "정상", "손 계산: 어구티 유입 조각의 길이 순위와 중앙값",
      "csv 만으로 센 값 = 프로그램 결과 (순위 9, 1,878개)")
def t_hand_tracts(tmp):
    rows = list(csv.reader(open(ROOT / "data" / "agouti_dna" / "WA.introg.tracts.95.bed"), delimiter="\t"))
    lengths = sorted(int(r[3]) for r in rows)
    ag = [r for r in rows if r[0] == "4" and int(r[1]) <= 5439803 and int(r[2]) >= 5435027][0]
    rank = 1 + sum(L > int(ag[3]) for L in lengths)
    n = len(lengths)
    med = (lengths[n // 2 - 1] + lengths[n // 2]) / 2 if n % 2 == 0 else lengths[n // 2]
    prog = pd.read_csv(ROOT / "results" / "agouti_dna" / "tables" / "introgression_tracts_summary.tsv", sep="\t").iloc[0]
    assert rank == prog["agouti_tract_rank"] and n == prog["n_tracts"], (rank, n)
    assert math.isclose(med, prog["median_length"])
    return f"손 계산 순위 {rank}/{n}, 중앙값 {med:,.1f} bp = 프로그램"


@case("N5", "정상", "다양성(π, dxy)·EHH 공식 = 쌍을 하나하나 센 값",
      "작은 예제에서 공식과 직접 센 값이 같음, 모두 같은 하플로타입이면 EHH = 1")
def t_pi_ehh(tmp):
    from hare import agouti_dna as A
    H = np.array([[0, 0, 1, 1, 1], [0, 1, 1, 0, 1], [1, 1, 1, 1, 0]], dtype=np.int8)   # 위치 3 × 하플로타입 5
    n = H.shape[1]
    brute = np.mean([np.mean([H[s, i] != H[s, j] for i in range(n) for j in range(i + 1, n)]) for s in range(3)])
    assert math.isclose(A.site_pi(H).mean(), brute)
    H1, H2 = H[:, :2], H[:, 2:]
    brute_d = np.mean([np.mean([a != b for a in H1[s] for b in H2[s]]) for s in range(3)])
    assert math.isclose(A.site_dxy(H1, H2).mean(), brute_d)
    same = np.zeros((4, 6), dtype=np.int8)
    e = A.ehh(same, np.array([10, 20, 30, 40]), 1)
    assert (e["ehh"] == 1).all()
    e2 = A.ehh(np.array([[0, 0, 1, 1], [0, 1, 0, 1]], dtype=np.int8), np.array([1, 2]), 0)
    assert math.isclose(e2.query("side == 'right' and distance == 1")["ehh"].iloc[0], 0.0)
    return f"π {brute:.4f}, dxy {brute_d:.4f} 일치; EHH 경계값 1·0 확인"


@case("N6", "정상", "이웃결합(NJ) 계통수가 알려진 나무를 복원",
      "더해지는 거리(교과서 5종 예제)에서 무리 (a,b), (d,e) 와 가지 길이 a=2, b=3 복원")
def t_nj(tmp):
    from hare import agouti_dna as A
    names = ["a", "b", "c", "d", "e"]
    D = np.array([[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], float)
    edges = A.neighbor_joining(D, names)
    length = {c: l for _, c, l in edges if c in names}
    assert math.isclose(length["a"], 2) and math.isclose(length["b"], 3), length
    tree, root = A.root_tree(edges, "c")
    assert A.is_clade(tree, root, ["a", "b"]) and A.is_clade(tree, root, ["d", "e"])
    assert not A.is_clade(tree, root, ["a", "d"])
    return f"가지 길이 a={length['a']:.1f}, b={length['b']:.1f}; 무리 (a,b), (d,e)"


@case("B4", "경계", "기준 패널(두 파일 공통 개체)이 없는 VCF",
      "흰색/갈색을 추측하지 않고 '기준 패널이 없어 정할 수 없다'는 오류")
def t_no_panel(tmp):
    from hare import agouti_dna as A
    s = pd.DataFrame({"sample": ["x", "y"], "in_panel": [False, False]})
    try:
        A.name_groups(np.array([0, 0, 1, 1]), s)
    except ValueError as e:
        assert "기준 패널" in str(e)
        return str(e)
    raise AssertionError("오류 없이 진행됨")


@case("E5", "오류", "어구티 DNA 파일이 없음",
      "run_all 은 '건너뜀'으로 알리고 나머지 분석은 끝까지 실행")
def t_no_dna(tmp):
    root = tmp / "nodna"
    shutil.copytree(ROOT / "data" / "processed", root / "data" / "processed")
    out = run(ROOT / "run_all.py", "--root", root).stdout
    assert "[건너뜀] 어구티 DNA 비교" in out and "완료" in out
    assert not (root / "results" / "agouti_dna").exists()
    return [l for l in out.splitlines() if "어구티 DNA" in l][0].strip()


# ------------------------------------------------------------------ 실행·기록
def main():
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    results = []
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        for tid, cat, title, expected, fn in TESTS:
            try:
                note = fn(tmp) or ""
                status = "통과"
            except Exception as e:  # noqa: BLE001
                status, note = "실패", f"{type(e).__name__}: {e}"
            results.append((tid, cat, title, expected, status, note))
            print(f"[{status}] {tid} ({cat}) {title} — {note}")

    import matplotlib
    env = (f"Python {platform.python_version()}, pandas {pd.__version__}, numpy {np.__version__}, "
           f"matplotlib {matplotlib.__version__}, {platform.system()} {platform.release()}")
    n_pass = sum(r[4] == "통과" for r in results)
    L = ["# 테스트 기록", "",
         "`python tests/test_cases.py` 를 실행하면 이 파일이 자동으로 다시 작성됩니다.", "",
         f"- 실행 시각: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
         f"- 실행 환경: {env}",
         f"- 결과: {len(results)}개 중 통과 {n_pass}개, 실패 {len(results) - n_pass}개, 미실행 0개", "",
         "| ID | 종류 | 무엇을 확인했나 | 기대 결과 (실행 전에 정함) | 결과 | 실제로 나온 값 |",
         "|---|---|---|---|---|---|"]
    for tid, cat, title, exp, status, note in results:
        L.append(f"| {tid} | {cat} | {title} | {exp} | **{status}** | {note.replace('|', '/')} |")
    L += ["", "## 손 계산으로 직접 확인하는 방법 (N2)", "",
          "엑셀로도 같은 값을 낼 수 있습니다. `data/processed/tpm.tsv` 에서 ASIP 행의 15개 값을 꺼내",
          "1) 각 값에 1을 더하고 log2 를 취합니다. 2) 개체(A~E)마다 세 값의 평균을 빼냅니다.",
          "3) 흰색(W) 다섯 값의 평균에서 갈색(B) 다섯 값의 평균을 뺍니다. 이 값이 `results/tables/stage_tests.tsv` 의 ASIP `diff_W_minus_B` 와 같아야 합니다.", "",
          "## 이 기록에 포함되지 않은 것", "",
          "- `tests/test_pipeline.py`: 효과를 심어 둔 합성 데이터로 전체 흐름을 검사하는 별도 테스트입니다 (같은 방식으로 실행).",
          "- 이 기록은 위 실행 환경에서 만든 것입니다. 다른 컴퓨터에서 실행하면 실행 환경 줄이 그 컴퓨터 기준으로 바뀝니다.", ""]
    out = ROOT / "docs" / "test_record.md"
    out.parent.mkdir(exist_ok=True)
    out.write_text("\n".join(L), encoding="utf-8")
    print(f"\n{len(results)}개 중 통과 {n_pass}개 → {out}")
    sys.exit(0 if n_pass == len(results) else 1)


if __name__ == "__main__":
    main()
