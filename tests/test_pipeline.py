#!/usr/bin/env python3
"""실제 데이터 없이 전체 흐름을 검증하는 테스트.

  python tests/test_pipeline.py

1. 합성 Dryad 자료 생성 → prepare_data.py → run_all.py
2. 심어 둔 효과가 검출되는지 확인 (진피유두·모발·분열 점수는 단계 효과 있음, 멜라닌세포·표피는 없음,
   ASIP 단계 효과는 진피유두 점수로 보정하면 대부분 사라짐)
3. 샘플 이름 네 가지 형식(실제 Dryad 의 A_Brown.rsem.out, A-W, LamAW, hare_A_white)을 모두 읽는지,
   읽을 수 없는 이름이면 템플릿을 만들고 멈추는지
4. 산토끼 형식(BLAST 주석, 개체 4마리) 처리, 이상 개체 제외 민감도 분석, 봄·가을 비교 판정
5. 새 폴더에서 다시 돌리면 verify.py 가 '재현 성공'을 내는지
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def run(*args, ok=True):
    r = subprocess.run([PY, *map(str, args)], capture_output=True, text=True, cwd=ROOT)
    if ok and r.returncode != 0:
        raise AssertionError(f"실패: {' '.join(map(str, args))}\n{r.stdout}\n{r.stderr}")
    return r


def prepare(tmp, style, samples=None):
    raw, proc = tmp / f"raw_{style}", tmp / f"proc_{style}"
    run(ROOT / "tests" / "make_synthetic.py", "--out", raw, "--name-style", style, "--n-background", "1500")
    args = [ROOT / "scripts" / "prepare_data.py", "--tar", raw / "Lep_ame_RSEM.out.genes.results.tar",
            "--fasta", raw / "Lep_ame_filtered_skin_transcriptome.fasta",
            "--biomart", raw / "biomart_rabbit.tsv", "--out", proc]
    if samples:
        args += ["--samples", samples]
    return raw, proc, args


def main():
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        print("전체 흐름 테스트")

        # 이름 형식별 샘플 정보 읽기
        for style in ["dryad", "dash", "compact", "words"]:
            raw, proc, args = prepare(tmp, style)
            run(*args)
            got = pd.read_csv(proc / "samples.tsv", sep="\t").sort_values("sample").reset_index(drop=True)
            want = pd.read_csv(raw / "truth_samples.tsv", sep="\t").sort_values("sample").reset_index(drop=True)
            assert got.equals(want), f"{style}: 샘플 정보 추정 오류\n{got}\n{want}"
        print("  샘플 이름 네 형식(실제 Dryad 형식 포함) 자동 인식: 통과")

        raw, proc, args = prepare(tmp, "opaque")
        r = run(*args, ok=False)
        assert r.returncode != 0 and (proc / "samples_template.tsv").exists(), "읽을 수 없는 이름에서 템플릿을 만들지 않음"
        run(*prepare(tmp, "opaque", samples=raw / "truth_samples.tsv")[2])
        print("  이름을 못 읽으면 템플릿 생성 후 --samples 로 진행: 통과")

        # 분석: 임시 루트에 눈덧신토끼(합성) + 산토끼(합성) 데이터를 두고 run_all 실행
        root = tmp / "root"
        (root / "data").mkdir(parents=True)
        (tmp / "proc_dryad").rename(root / "data" / "processed")
        mraw = tmp / "raw_mountain"
        run(ROOT / "tests" / "make_synthetic.py", "--out", mraw, "--mountain", "--name-style", "mountain",
            "--n-background", "1500")
        run(ROOT / "scripts" / "prepare_data.py", "--tar", mraw / "Lep_ame_RSEM.out.genes.results.tar",
            "--blast", mraw / "rabbit.blast", mraw / "mouse.blast",
            "--biomart", mraw / "biomart_rabbit.tsv", mraw / "biomart_mouse.tsv",
            "--out", root / "data" / "processed_mountain")
        ms = pd.read_csv(root / "data" / "processed_mountain" / "samples.tsv", sep="\t")
        assert ms["individual"].nunique() == 4 and set(ms["individual"]) == {"LT1", "LT2", "LT3", "LT4"}
        rep = (root / "data" / "processed_mountain" / "prepare_report.txt").read_text(encoding="utf-8")
        assert "rabbit.blast" in rep and "mouse.blast" in rep
        print("  산토끼 형식(개체 ID LT1~LT4, BLAST 토끼 우선·마우스 보조 주석): 통과")

        out = run(ROOT / "run_all.py", "--root", root).stdout
        res = root / "results"
        st = pd.read_csv(res / "tables" / "stage_tests.tsv", sep="\t").set_index("feature")
        for s in ["dermal_papilla", "hair_shaft", "proliferation", "ASIP"]:
            assert st.loc[s, "p_stage"] < 0.01, f"{s}: 심어 둔 단계 효과를 못 찾음 (p={st.loc[s, 'p_stage']})"
        for s in ["melanocyte", "epidermis", "inner_root_sheath"]:
            assert st.loc[s, "p_stage"] > 0.05, f"{s}: 없는 단계 효과를 찾음 (p={st.loc[s, 'p_stage']})"
        assert st.loc["dermal_papilla", "diff_W_minus_B"] > 0 and st.loc["proliferation", "diff_W_minus_B"] < 0
        assert st["n_permutations"].dropna().eq(7776).all(), "순열 수가 7,776 이 아님"
        adj = pd.read_csv(res / "tables" / "asip_adjusted.tsv", sep="\t").set_index("covariate")
        assert adj.loc["dermal_papilla", "fraction_stage_effect_remaining"] < 0.2
        assert adj.loc["melanocyte", "fraction_stage_effect_remaining"] > 0.5
        for fig in ["fig1_sample_correlation", "fig2_pca", "fig3_marker_scores", "fig4_asip_adjusted"]:
            assert (res / "figures" / f"{fig}.png").stat().st_size > 10_000, f"{fig}.png 이 비었음"
        print("  눈덧신토끼: 심어 둔 효과 검출, 그림 4개: 통과")

        mt = pd.read_csv(res / "mountain" / "tables" / "stage_tests.tsv", sep="\t").set_index("feature")
        assert mt["n_permutations"].dropna().eq(6 ** 4).all(), "산토끼 4마리 순열 수가 1,296 이 아님"
        oc = pd.read_csv(res / "mountain" / "tables" / "individual_outlier_check.tsv", sep="\t")
        worst = oc.iloc[0]["individual"]
        assert (res / f"mountain_without_{worst}" / "tables" / "stage_tests.tsv").exists(), "이상 개체 제외 분석 없음"
        cmp_ = pd.read_csv(res / "comparison" / "tables" / "season_comparison.tsv", sep="\t").set_index("dataset")
        assert list(cmp_.index) == ["snowshoe", "mountain", f"mountain_without_{worst}"]
        assert cmp_.loc["mountain", "ASIP_early_minus_late"] > 0 and cmp_.loc["mountain", "ASIP_white_minus_brown"] < 0
        assert cmp_.loc["mountain", "ASIP_p_early_vs_late"] < 0.01
        assert cmp_.loc[f"mountain_without_{worst}", "n_permutations"] == 6 ** 3
        assert "모낭주기 가설 쪽" in out, "심어 둔 '모낭주기 따름' 결과를 판정하지 못함"
        assert (res / "comparison" / "figures" / "fig5_season_comparison.png").stat().st_size > 10_000
        print("  산토끼·비교: 이상 개체 민감도 분석, 진행 순서 정렬, 판정(모낭주기 쪽) 검출: 통과")

        # 재현성: 같은 입력으로 다시 실행해 기준과 비교
        run(ROOT / "scripts" / "verify.py", "--results", res, "--update")
        import shutil
        root2 = tmp / "root2"
        shutil.copytree(root / "data", root2 / "data")
        run(ROOT / "run_all.py", "--root", root2)
        shutil.copytree(res / "reference", root2 / "results" / "reference")
        out = run(ROOT / "scripts" / "verify.py", "--results", root2 / "results").stdout
        assert "재현 성공" in out, out
        print("  새 폴더에서 다시 실행한 결과가 기준과 일치 (verify.py, 전 데이터셋): 통과")
    print("모든 테스트 통과")


if __name__ == "__main__":
    main()
