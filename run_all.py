#!/usr/bin/env python3
"""전체 분석 한 번에 실행.

  python run_all.py

config/datasets.tsv 에 적힌 데이터셋을 같은 방법으로 분석하고, 둘 이상이면 털갈이 진행 순서로 맞춰 비교합니다.
  - 눈덧신토끼 봄 털갈이 : data/processed          → results/
  - 산토끼 가을 털갈이   : data/processed_mountain → results/mountain/ (+ 이상 개체 제외 결과)
  - 두 털갈이 비교       :                           results/comparison/
  - 근연종 어구티 DNA 비교: data/agouti_dna         → results/agouti_dna/
무작위 요소가 없어서(정확 순열검정) 어느 컴퓨터에서 돌려도 결과가 같습니다.
"""
import argparse
import platform
import sys
import time
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

from hare import STAGES, TARGET_GENE, agouti_pipeline, compare, data, figures, stats

ROOT = Path(__file__).resolve().parent
PROLIF = "proliferation"


def analyze(tpm, samples, markers, out, title):
    """한 데이터셋 분석: 품질 확인 → 표지 점수 → 어구티 보정. 그림·표·요약 저장."""
    t0 = time.time()
    (out / "figures").mkdir(parents=True, exist_ok=True)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    logexpr, n_kept = data.filter_and_log(tpm)
    inds = sorted(samples["individual"].unique())
    print(f"  {title}: 샘플 {len(samples)}개 (개체 {len(inds)} × 단계 3), 유전자 {len(tpm)}개 중 {n_kept}개 사용")

    # 품질 확인
    figures.sample_correlation(logexpr, samples, out / "figures" / "fig1_sample_correlation.png")
    raw_pc, raw_ratio = stats.pca(logexpr)
    cen_pc, cen_ratio = stats.pca(data.center_by_individual(logexpr, samples))
    figures.pca_panels(raw_pc, raw_ratio, cen_pc, cen_ratio, samples, out / "figures" / "fig2_pca.png")
    raw_pc.join(cen_pc, rsuffix="_centered").join(samples.set_index("sample")[["individual", "stage"]]).round(6) \
        .to_csv(out / "tables" / "pca_coordinates.tsv", sep="\t", index_label="sample")
    corr = np.corrcoef(logexpr.T.values)
    same_ind = np.equal.outer(samples["individual"].values, samples["individual"].values)
    same_stage = np.equal.outer(samples["stage"].values, samples["stage"].values)
    off = ~np.eye(len(samples), dtype=bool)
    qc = {"mean_r_same_individual": corr[same_ind & off].mean(),
          "mean_r_same_stage_diff_individual": corr[same_stage & ~same_ind].mean(),
          "mean_r_diff_both": corr[~same_stage & ~same_ind].mean(),
          "pc1_var_raw": raw_ratio[0], "pc1_var_centered": cen_ratio[0]}

    # 세포 유형 표지 점수
    scores, coverage = stats.marker_scores(logexpr, markers)
    coverage.to_csv(out / "tables" / "marker_coverage.tsv", sep="\t", index=False)
    scores.T.join(samples.set_index("sample")[["individual", "stage"]]).round(6) \
        .to_csv(out / "tables" / "marker_scores.tsv", sep="\t", index_label="sample")
    score_mats, tests, rows = {}, {}, []
    for name in scores.index:
        mat = stats.to_matrix(scores.loc[name], samples)
        score_mats[name] = mat
        if np.isnan(mat).any():
            rows.append({"feature": name, "type": "marker_set", "note": "표지 유전자 부족"})
            continue
        tests[name] = stats.exact_test(mat)
        rows.append({"feature": name, "type": "marker_set", **tests[name]})
    labels = {r.set: f"{r.set.replace('_', ' ')} ({r.n_found}/{r.n_defined} genes)" for r in coverage.itertuples()}
    figures.marker_score_panels(score_mats, tests, inds, samples, out / "figures" / "fig3_marker_scores.png", labels)

    # 어구티
    if TARGET_GENE not in logexpr.index:
        sys.exit(f"{title}: {TARGET_GENE} 가 필터 후 발현표에 없습니다 (발현이 낮거나 주석 누락)")
    asip = stats.to_matrix(logexpr.loc[TARGET_GENE], samples)
    asip_test = stats.exact_test(asip)
    rows.append({"feature": TARGET_GENE, "type": "gene", **asip_test})
    adj = []
    for name in tests:
        resid, beta = stats.residualize(asip, score_mats[name])
        at = stats.exact_test(resid)
        adj.append({"covariate": name, "within_individual_r": stats.within_corr(asip, score_mats[name]),
                    "beta": beta, "ss_before": asip_test["ss_between"], "ss_after": at["ss_between"],
                    "fraction_stage_effect_remaining": at["ss_between"] / asip_test["ss_between"]
                    if asip_test["ss_between"] > 0 else np.nan,
                    "p_stage_after": at["p_stage"], "diff_W_minus_B_after": at["diff_W_minus_B"],
                    "p_W_vs_B_after": at["p_W_vs_B"]})
    pd.DataFrame(rows).round(6).to_csv(out / "tables" / "stage_tests.tsv", sep="\t", index=False)
    adj_df = pd.DataFrame(adj)
    adj_df.round(6).to_csv(out / "tables" / "asip_adjusted.tsv", sep="\t", index=False)
    figures.asip_panels(asip, inds, samples, adj, asip_test, out / "figures" / "fig4_asip_adjusted.png")
    write_summary(out, title, samples, tpm, n_kept, qc, coverage, rows, asip_test, adj_df, time.time() - t0)
    return {"samples": samples, "logexpr": logexpr, "score_mats": score_mats, "asip": asip, "adj": adj_df}


def export_csv(results_dir):
    """모든 결과표(TSV)를 CSV 로도 저장 (엑셀에서 바로 열리도록 UTF-8 BOM)."""
    n = 0
    for p in Path(results_dir).rglob("tables/*.tsv"):
        if "reference" in p.relative_to(results_dir).parts:
            continue
        pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) \
            .to_csv(p.with_suffix(".csv"), index=False, encoding="utf-8-sig")
        n += 1
    return n


def outlier_individuals(tpm, samples):
    """개체별로, 그 개체 샘플이 다른 개체 샘플과 갖는 평균 상관. 가장 낮은 개체가 이상 개체 후보."""
    logexpr, _ = data.filter_and_log(tpm)
    corr = pd.DataFrame(np.corrcoef(logexpr.T.values), index=logexpr.columns, columns=logexpr.columns)
    ind_of = samples.set_index("sample")["individual"]
    rows = []
    for ind in sorted(ind_of.unique()):
        mine = ind_of.index[ind_of == ind]
        others = ind_of.index[ind_of != ind]
        rows.append({"individual": ind, "mean_r_to_other_individuals": corr.loc[mine, others].values.mean()})
    df = pd.DataFrame(rows).sort_values("mean_r_to_other_individuals").reset_index(drop=True)
    vals = df["mean_r_to_other_individuals"]
    df["z"] = (vals - vals.mean()) / vals.std(ddof=1)
    return df


def main():
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", default=ROOT / "config" / "datasets.tsv")
    ap.add_argument("--markers", default=ROOT / "config" / "marker_sets.tsv")
    ap.add_argument("--root", default=ROOT, help="data_dir/out_dir 의 기준 폴더 (테스트용)")
    ap.add_argument("--panel-origin", default=ROOT / "config" / "agouti_panel_origin.tsv")
    ap.add_argument("--skip-dna", action="store_true", help="근연종 어구티 DNA 비교를 건너뜀")
    a = ap.parse_args()
    t0 = time.time()
    base = Path(a.root)
    markers = pd.read_csv(a.markers, sep="\t", dtype=str)
    ds = pd.read_csv(a.datasets, sep="\t", dtype=str)

    results, comp_rows = [], []
    for d in ds.itertuples():
        ddir = base / d.data_dir
        if not (ddir / "tpm.tsv").exists():
            print(f"[건너뜀] {d.name}: {ddir} 에 데이터 없음")
            continue
        print(f"[{d.name}] {d.label}")
        tpm, samples = data.load(ddir)
        prog = {"early": d.early, "mid": d.mid, "late": d.late}
        out = base / d.out_dir
        res = analyze(tpm, samples, markers, out, d.label)
        results.append((d.name, d.label, prog, res))
        if d.check_outlier == "yes":
            od = outlier_individuals(tpm, samples)
            od.round(6).to_csv(out / "tables" / "individual_outlier_check.tsv", sep="\t", index=False)
            worst = od.iloc[0]["individual"]
            keep = samples[samples["individual"] != worst]
            if keep["individual"].nunique() >= 2:
                name2 = f"{d.name}_without_{worst}"
                print(f"  민감도 분석: 다른 개체와 상관이 가장 낮은 개체 {worst} 제외")
                res2 = analyze(tpm[keep["sample"]], keep.reset_index(drop=True), markers,
                               base / f"{d.out_dir}_without_{worst}", f"{d.label}, without hare {worst}")
                results.append((name2, f"{d.label}, without hare {worst}", prog, res2))

    if len(results) >= 2:
        print("[비교] 털갈이 진행 순서로 맞춰 비교")
        cdir = base / "results" / "comparison"
        (cdir / "tables").mkdir(parents=True, exist_ok=True)
        (cdir / "figures").mkdir(parents=True, exist_ok=True)
        comp_rows = [compare.summarize(n, l, p, r, TARGET_GENE, PROLIF) for n, l, p, r in results]
        pd.DataFrame(comp_rows).round(6).to_csv(cdir / "tables" / "season_comparison.tsv", sep="\t", index=False)
        figures.season_comparison(results, TARGET_GENE, PROLIF, comp_rows, cdir / "figures" / "fig5_season_comparison.png")
        lines = compare.verdict(comp_rows, TARGET_GENE)
        write_comparison_summary(cdir, comp_rows, lines)
        for ln in lines:
            print("  " + ln)
    dna_dir = base / "data" / "agouti_dna"
    if a.skip_dna:
        pass
    elif agouti_pipeline.missing_files(dna_dir):
        print(f"[건너뜀] 어구티 DNA 비교: {dna_dir} 에 파일 없음 ({', '.join(agouti_pipeline.missing_files(dna_dir))})")
    else:
        print("[어구티 DNA] 근연종(검은꼬리잭토끼) 유입 비교: Jones et al. 2020 자료")
        r = agouti_pipeline.run(dna_dir, a.panel_origin, base / "results" / "agouti_dna")
        div = r["agouti"]["div"].set_index("measure")["estimate"]
        print(f"  하플로타입 두 무리: 사이 차이 {div['dxy_brown_vs_white']:.3f} vs 안 차이 갈색 {div['pi_within_brown']:.3f}"
              f" / 흰색 {div['pi_within_white']:.3f}")
        print(f"  어구티 유입 조각 길이 순위 {r['tracts'].get('agouti_tract_rank')}/{r['tracts']['n_tracts']}")
    n_csv = export_csv(base / "results")
    print(f"결과표 {n_csv}개를 CSV 로도 저장")
    print(f"\n완료 ({time.time() - t0:.1f}초)")


def write_summary(out, title, samples, tpm, n_kept, qc, coverage, rows, asip_test, adj_df, elapsed):
    f = lambda x: f"{x:.3f}"
    n_ind = samples["individual"].nunique()
    L = [f"# 분석 결과 요약: {title}", "", "(run_all.py 가 자동 생성)", "",
         "## 무엇을 했나", "",
         f"- 샘플 {len(samples)}개: 개체 {n_ind}마리 × 털갈이 단계 3개(W 흰색, I 중간, B 갈색)",
         f"- 유전자 {len(tpm)}개 중 TPM ≥ {data.MIN_TPM} 인 샘플이 {data.MIN_SAMPLES}개 이상인 {n_kept}개 사용, log2(TPM+1)",
         "- 품질 확인: 샘플 간 상관, PCA (원래 값 / 개체 평균 제거 후)",
         "- 세포 유형 표지 점수: 세트별 유전자 z-점수 평균",
         f"- {TARGET_GENE} 단계 효과를 각 표지 점수로 보정했을 때 얼마나 남는지",
         f"- 통계: 개체 안에서만 단계 라벨을 섞는 정확 순열검정 ({asip_test['n_permutations']}가지 전부)", "",
         "## 품질 확인", "",
         f"- 같은 개체 샘플끼리 평균 상관 r = {f(qc['mean_r_same_individual'])}",
         f"- 같은 단계·다른 개체끼리 r = {f(qc['mean_r_same_stage_diff_individual'])}",
         f"- 단계·개체 모두 다를 때 r = {f(qc['mean_r_diff_both'])}",
         f"- PC1 설명 분산: 원래 {qc['pc1_var_raw'] * 100:.1f}% → 개체 평균 제거 후 {qc['pc1_var_centered'] * 100:.1f}%", "",
         "## 표지 유전자 포함 현황", "", "| 세트 | 정의 | 찾음 | 없는 유전자 |", "|---|---|---|---|"]
    for r in coverage.itertuples():
        L.append(f"| {r.set} | {r.n_defined} | {r.n_found} | {r.genes_missing or '-'} |")
    weak = [r.set for r in coverage.itertuples() if r.n_found < 0.5 * r.n_defined]
    if weak:
        L += ["", f"> 주의: {', '.join(weak)} 세트는 정의한 유전자의 절반 미만만 찾아서 점수의 신뢰도가 낮습니다."]
    L += ["", "## 단계 효과 (정확 순열검정)", "", "| 특징 | 단계 간 제곱합 | p (단계) | W−B 차이 | p (W vs B) |",
          "|---|---|---|---|---|"]
    for r in rows:
        if "p_stage" in r:
            L.append(f"| {r['feature']} | {f(r['ss_between'])} | {r['p_stage']:.4f} | {f(r['diff_W_minus_B'])} | {r['p_W_vs_B']:.4f} |")
        else:
            L.append(f"| {r['feature']} | - | - | - | {r.get('note', '')} |")
    L += ["", f"## {TARGET_GENE} 를 세포 구성 점수로 보정", "",
          "| 보정 변수 | 개체 내 상관 r | 남은 단계 효과 비율 | p (보정 후) |", "|---|---|---|---|"]
    for r in adj_df.itertuples():
        L.append(f"| {r.covariate} | {f(r.within_individual_r)} | {f(r.fraction_stage_effect_remaining)} | {r.p_stage_after:.4f} |")
    min_p = 6 / asip_test["n_permutations"]
    L += ["", "## 해석할 때 주의", "",
          f"- 개체가 {n_ind}마리라 가능한 가장 작은 p 는 단계 효과 {min_p:.5f}, W vs B 비교 {min_p / 3:.5f} 입니다 (모든 개체에서 라벨을 똑같이 바꾸는 경우는 같은 통계량).",
          "- 표지 점수는 세포 비율을 직접 잰 값이 아니라 표지 유전자 발현의 평균입니다.",
          "- 보정 변수도 단계에 따라 변하므로, 보정 후 효과가 줄었다는 것은 \"구성 변화와 구분이 안 된다\"는 뜻이지 원인이 증명된 것은 아닙니다.",
          "- 단계를 따라 움직이는 점수라면 무엇으로 보정해도 효과가 줄 수 있습니다. 어느 세포 유형 점수가 ASIP 와 특히 잘 맞는지(개체 내 상관)를 함께 보고 해석하세요.", "",
          "## 실행 환경", "",
          f"- Python {platform.python_version()}, pandas {pd.__version__}, numpy {np.__version__}, matplotlib {matplotlib.__version__}",
          f"- 실행 시간 {elapsed:.1f}초", ""]
    (out / "summary.md").write_text("\n".join(L), encoding="utf-8")


def write_comparison_summary(cdir, rows, lines):
    t, p = TARGET_GENE, PROLIF
    L = ["# 봄·가을 털갈이 비교 (run_all.py 가 자동 생성)", "",
         "두 털갈이를 색 라벨이 아니라 털갈이 진행 순서(초기·중간·후기)로 맞춰 비교했습니다.", "",
         "| 데이터셋 | 개체 | 초기→후기 | ASIP 초기−후기 | p | 흰색−갈색 | 세포분열 초기−후기 | p | ASIP–세포분열 개체 내 r | p | 세포분열 보정 후 남은 ASIP 효과 |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['dataset']} | {r['n_individuals']} | {r['early_stage']}→{r['late_stage']} | "
                 f"{r[f'{t}_early_minus_late']:.2f} | {r[f'{t}_p_early_vs_late']:.4f} | {r[f'{t}_white_minus_brown']:.2f} | "
                 f"{r[f'{p}_early_minus_late']:.2f} | {r[f'{p}_p_early_vs_late']:.4f} | "
                 f"{r[f'r_{t}_{p}']:.2f} | {r[f'p_r_{t}_{p}']:.4f} | {r[f'{t}_effect_remaining_after_{p}']:.2f} |")
    L += ["", "## 판정", ""] + [f"- {x}" for x in lines] + [
        "", "## 해석할 때 주의", "",
        "- 봄 털갈이는 초기 = 흰색이라 \"모낭주기\"와 \"털색 라벨\" 두 가설의 예측이 같습니다. 가르는 정보는 가을 털갈이에서 나옵니다.",
        "- 개체 수가 적으면 가능한 가장 작은 p 자체가 큽니다. 단계 효과는 6/6ⁿ, 초기−후기 비교와 상관은 2/6ⁿ (3마리: 0.028 / 0.0093, 4마리: 0.0046 / 0.0015).",
        "- 두 종은 서로 다른 de novo 전사체와 주석을 썼으므로, 유전자 단위 값을 직접 비교하지 않고 같은 분석의 방향과 크기만 비교합니다.", ""]
    (cdir / "summary.md").write_text("\n".join(L), encoding="utf-8")


if __name__ == "__main__":
    main()
