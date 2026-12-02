"""근연종 어구티 DNA 비교: 표·그림·요약 만들기. run_all.py 가 부릅니다."""
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import agouti_dna as A
from . import agouti_figures as F

FILES = {"WA": "WA.finemap.phased.vcf.gz", "OR": "OR.finemap.phased.vcf.gz",
         "probes": "agouti_finemap_probes.bed", "mt": "mtDNA_fullassembly.trimmed.fas",
         "tracts": "WA.introg.tracts.95.bed"}
N_JACKKNIFE_BLOCKS = 16


def missing_files(data_dir):
    return [f for f in FILES.values() if not (Path(data_dir) / f).exists()]


def agouti_part(d, panel_origin):
    vcfs = {p: A.read_vcf(d / FILES[p]) for p in ("WA", "OR")}
    samples, pos, H = A.merge_populations(vcfs, panel_origin)
    lab, upgma_order, _ = A.two_groups(H)
    groups, panel_share = A.name_groups(lab, samples)
    if panel_share < 0.95:
        raise ValueError(f"기준 패널 하플로타입의 {panel_share:.0%} 만 한 무리에 있어 흰색 무리를 정할 수 없습니다")
    probes = A.read_probes(d / FILES["probes"])
    blocks = A.nearest_probe(pos, probes)
    Bh, Wh = H[:, groups == "brown"], H[:, groups == "white"]

    # 다양성: 무리 안 vs 무리 사이 (변이 위치당 쌍별 차이, 탐침 블록 잭나이프)
    div = []
    for name, vals, nh in (("pi_within_brown", A.site_pi(Bh), Bh.shape[1]),
                           ("pi_within_white", A.site_pi(Wh), Wh.shape[1]),
                           ("dxy_brown_vs_white", A.site_dxy(Bh, Wh), H.shape[1])):
        est, se = A.block_jackknife(vals, blocks)
        div.append({"measure": name, "estimate": est, "jackknife_se": se, "n_haplotypes": nh,
                    "n_sites": len(pos), "n_blocks": len(np.unique(blocks))})
    div = pd.DataFrame(div)
    delta = Bh.mean(1) - Wh.mean(1)
    sites = pd.DataFrame({"position": pos, "probe": blocks, "alt_freq_brown": Bh.mean(1),
                          "alt_freq_white": Wh.mean(1), "delta": delta})

    # 초점 위치 (털색과 일치한다고 보고된 위치)
    if A.FOCAL_SITE not in set(pos):
        raise ValueError(f"초점 위치 {A.FOCAL_SITE} 가 VCF 공통 위치에 없습니다")
    fi = int(np.where(pos == A.FOCAL_SITE)[0][0])
    brown_allele = int(round(Bh[fi].mean()))
    is_brown = (H[fi] == brown_allele).astype(int)
    samples = samples.copy()
    samples["hap1_group"], samples["hap2_group"] = groups[0::2], groups[1::2]
    samples["n_brown_haplotypes"] = (groups[0::2] == "brown").astype(int) + (groups[1::2] == "brown").astype(int)
    samples["n_brown_alleles_focal"] = is_brown[0::2] + is_brown[1::2]
    samples["genotype_focal"] = samples["n_brown_alleles_focal"].map({0: "WW", 1: "BW", 2: "BB"})
    conc = pd.crosstab(pd.Series(groups, name="haplotype_group"),
                       pd.Series(np.where(is_brown == 1, "brown_allele", "white_allele"), name="focal_site"))
    conc = conc.reset_index()

    gt = (samples.groupby("population")["genotype_focal"].value_counts().unstack(fill_value=0)
          .reindex(columns=["WW", "BW", "BB"], fill_value=0))
    gt = gt.reindex([p for p in A.POP_ORDER if p in gt.index] + [p for p in gt.index if p not in A.POP_ORDER])
    gt["n"] = gt[["WW", "BW", "BB"]].sum(1)
    gt["brown_allele_freq"] = (gt["BW"] + 2 * gt["BB"]) / (2 * gt["n"])
    gt = gt.reset_index()

    # EHH: 초점 위치의 갈색 대립유전자 vs 흰색 대립유전자
    ehh_rows, ext_rows = [], []
    for allele_name, allele in (("brown", brown_allele), ("white", 1 - brown_allele)):
        sub = H[:, H[fi] == allele]
        e = A.ehh(sub, pos, fi)
        e.insert(0, "allele", allele_name)
        ehh_rows.append(e)
        for side, (dist, at_end) in A.ehh_extent(e.drop(columns="allele")).items():
            ext_rows.append({"allele": allele_name, "side": side, "n_haplotypes": sub.shape[1],
                             "distance_ehh_below_0.5": dist, "not_reached_within_region": at_end})
    return {"samples": samples, "pos": pos, "H": H, "groups": groups, "upgma_order": upgma_order,
            "panel_share": panel_share, "div": div, "sites": sites, "conc": conc, "gt": gt,
            "ehh": pd.concat(ehh_rows, ignore_index=True), "ehh_ext": pd.DataFrame(ext_rows),
            "probes": probes, "fi": fi, "brown_allele": brown_allele}


def mt_part(d, agouti_samples):
    names, seqs = A.read_fasta(d / FILES["mt"])
    D = A.p_distance(seqs)
    label = [n.rsplit("_", 1)[1] if "_" in n else n for n in names]
    species = np.array(["jackrabbit" if l == "BTJR" else "rabbit" if n == "rabbit" else "snowshoe"
                        for n, l in zip(names, label)])
    if "rabbit" not in names or not (species == "jackrabbit").any():
        raise ValueError("미토콘드리아 정렬에 rabbit(외군)과 _BTJR(잭토끼) 서열이 필요합니다")
    jack = species == "jackrabbit"
    snow = np.where(species == "snowshoe")[0]
    _, lab = A.upgma(D[np.ix_(snow, snow)])
    mean_to_jack = D[:, jack].mean(1)
    near = int(np.argmin([mean_to_jack[snow][lab == g].mean() for g in (0, 1)]))
    lineage = np.array([""] * len(names), dtype=object)
    lineage[snow] = np.where(lab == near, "jackrabbit-like", "boreal")
    lineage[jack] = "jackrabbit"
    lineage[species == "rabbit"] = "outgroup"

    ind = pd.DataFrame({"mt_id": names, "label": label, "species": species, "mt_lineage": lineage,
                        "mean_p_distance_to_jackrabbits": mean_to_jack})
    ind["id"] = [A.norm_id(n) for n in names]
    ag = agouti_samples.assign(id=[A.norm_id(s) for s in agouti_samples["sample"]])
    ind = ind.merge(ag[["id", "sample", "population", "n_brown_alleles_focal", "genotype_focal"]],
                    on="id", how="left").drop(columns="id")

    groups = ["boreal", "jackrabbit-like", "jackrabbit"]
    summ = []
    for i, a in enumerate(groups):
        for b in groups[i:]:
            ia, ib = np.where(lineage == a)[0], np.where(lineage == b)[0]
            m = D[np.ix_(ia, ib)]
            v = m[np.triu_indices(len(ia), 1)] if a == b else m.ravel()
            summ.append({"group_a": a, "group_b": b, "n_a": len(ia), "n_b": len(ib),
                         "mean_p_distance": v.mean() if len(v) else np.nan})
    summ = pd.DataFrame(summ)

    tree, root = A.root_tree(A.neighbor_joining(D, names), "rabbit")
    jl = [n for n, l in zip(names, lineage) if l == "jackrabbit-like"]
    jk = [n for n, l in zip(names, lineage) if l == "jackrabbit"]
    sn = [n for n, l in zip(names, species) if l == "snowshoe"]
    br = [n for n, l in zip(names, lineage) if l == "boreal"]

    def clade_checks(t, r):
        return {"snowshoe_monophyletic": A.is_clade(t, r, sn),
                "jackrabbit_monophyletic": A.is_clade(t, r, jk),
                "jackrabbitlike_plus_jackrabbit_clade": A.is_clade(t, r, jl + jk),
                "boreal_clade": A.is_clade(t, r, br)}

    full = {"block": "all", "columns_removed": "none", **clade_checks(tree, root)}
    L = len(seqs[0])
    edges = np.linspace(0, L, N_JACKKNIFE_BLOCKS + 1).astype(int)
    jk_rows = [full]
    for b in range(N_JACKKNIFE_BLOCKS):
        s, e = edges[b], edges[b + 1]
        sub = [q[:s] + q[e:] for q in seqs]
        t, r = A.root_tree(A.neighbor_joining(A.p_distance(sub), names), "rabbit")
        jk_rows.append({"block": b + 1, "columns_removed": f"{s + 1}-{e}", **clade_checks(t, r)})
    jk_df = pd.DataFrame(jk_rows)

    # 워싱턴: 두 미토콘드리아 계통 모두에 개체가 있음 → 계통과 어구티 유전자형이 관련 있는가
    wa = ind[(ind["population"] == "WA") & ind["n_brown_alleles_focal"].notna()]
    tests = []
    if wa["mt_lineage"].nunique() == 2:
        x = wa.loc[wa["mt_lineage"] == "jackrabbit-like", "n_brown_alleles_focal"].values
        y = wa.loc[wa["mt_lineage"] == "boreal", "n_brown_alleles_focal"].values
        U, p = A.mann_whitney(x, y)
        tests.append({"test": "WA: brown allele count, jackrabbit-like vs boreal mtDNA (Mann-Whitney)",
                      "n_jackrabbit_like": len(x), "n_boreal": len(y), "mean_jackrabbit_like": x.mean(),
                      "mean_boreal": y.mean(), "statistic": U, "p_value": p})
        cx, cy = int((x > 0).sum()), int((y > 0).sum())
        tests.append({"test": "WA: carries >=1 brown allele, jackrabbit-like vs boreal mtDNA (Fisher exact)",
                      "n_jackrabbit_like": len(x), "n_boreal": len(y), "mean_jackrabbit_like": cx / len(x),
                      "mean_boreal": cy / len(y), "statistic": np.nan,
                      "p_value": fisher_exact(cx, len(x) - cx, cy, len(y) - cy)})
    xt = (ind.dropna(subset=["genotype_focal"]).groupby(["population", "mt_lineage"])["genotype_focal"]
          .value_counts().unstack(fill_value=0).reindex(columns=["WW", "BW", "BB"], fill_value=0).reset_index())
    return {"names": names, "D": D, "tree": tree, "root": root, "ind": ind, "summ": summ, "jk": jk_df,
            "tests": pd.DataFrame(tests), "xtab": xt, "newick": A.to_newick(tree, root) + ";"}


def fisher_exact(a, b, c, d):
    """2×2 표 [[a,b],[c,d]] 양측 Fisher 정확검정 (관측 확률 이하인 표들의 확률 합)."""
    from math import comb
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    def pr(x):
        return comb(r1, x) * comb(r2, c1 - x) / comb(n, c1)
    p0 = pr(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= p0 * (1 + 1e-9)))


def run(data_dir, panel_origin_path, out):
    t0 = time.time()
    d, out = Path(data_dir), Path(out)
    miss = missing_files(d)
    if miss:
        raise FileNotFoundError(f"{d} 에 없는 파일: {', '.join(miss)} (data/agouti_dna/README.md 참고)")
    (out / "figures").mkdir(parents=True, exist_ok=True)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(panel_origin_path, sep="\t") if Path(panel_origin_path).exists() else None

    ag = agouti_part(d, panel)
    mt = mt_part(d, ag["samples"])
    tracts = A.read_tracts(d / FILES["tracts"])
    tr_row, tr_all, tr_hit = A.tract_summary(tracts)

    T = out / "tables"
    cols = ["sample", "population", "population_basis", "in_panel", "source_file", "hap1_group", "hap2_group",
            "n_brown_haplotypes", "n_brown_alleles_focal", "genotype_focal"]
    ag["samples"][cols].to_csv(T / "agouti_individuals.tsv", sep="\t", index=False)
    ag["div"].round(6).to_csv(T / "agouti_diversity.tsv", sep="\t", index=False)
    ag["sites"].round(6).to_csv(T / "agouti_sites.tsv", sep="\t", index=False)
    ag["conc"].to_csv(T / "agouti_focal_concordance.tsv", sep="\t", index=False)
    ag["gt"].round(6).to_csv(T / "agouti_population_genotypes.tsv", sep="\t", index=False)
    ag["ehh"].round(6).to_csv(T / "agouti_ehh.tsv", sep="\t", index=False)
    ag["ehh_ext"].to_csv(T / "agouti_ehh_extent.tsv", sep="\t", index=False)
    mt["ind"].round(6).to_csv(T / "mt_individuals.tsv", sep="\t", index=False)
    mt["summ"].round(6).to_csv(T / "mt_distance_summary.tsv", sep="\t", index=False)
    mt["jk"].to_csv(T / "mt_clade_jackknife.tsv", sep="\t", index=False)
    mt["tests"].round(6).to_csv(T / "mt_lineage_vs_agouti_tests.tsv", sep="\t", index=False)
    mt["xtab"].to_csv(T / "mt_lineage_vs_agouti_counts.tsv", sep="\t", index=False)
    pd.DataFrame([tr_row]).round(6).to_csv(T / "introgression_tracts_summary.tsv", sep="\t", index=False)
    (out / "mt_tree_nj.nwk").write_text(mt["newick"] + "\n", encoding="utf-8")

    F.fig7_agouti(ag, tr_hit, out / "figures" / "fig7_agouti_haplotypes.png")
    F.fig8_mt_tree(mt, out / "figures" / "fig8_mtDNA_tree.png")
    F.fig9_tracts(tr_all, tr_hit, tr_row, out / "figures" / "fig9_introgression_tracts.png")
    write_summary(out, ag, mt, tr_row, time.time() - t0)
    return {"agouti": ag, "mt": mt, "tracts": tr_row}


def _f(x, nd=3):
    return f"{x:.{nd}f}"


def write_summary(out, ag, mt, tr, elapsed):
    div = ag["div"].set_index("measure")
    pb, pw, dxy = (div.loc[m, "estimate"] for m in ("pi_within_brown", "pi_within_white", "dxy_brown_vs_white"))
    ext = ag["ehh_ext"].set_index(["allele", "side"])["distance_ehh_below_0.5"]
    conc = ag["conc"].set_index("haplotype_group")
    gt = ag["gt"].set_index("population")
    s = mt["summ"].set_index(["group_a", "group_b"])["mean_p_distance"]
    jk = mt["jk"]
    jkb = jk[jk["block"] != "all"]
    tests = mt["tests"]
    n_hap = len(ag["groups"])
    nb = int((ag["groups"] == "brown").sum())
    focal_kb = (A.FOCAL_SITE - A.ASIP["end"]) / 1000
    L = ["# 근연종 어구티 DNA 비교 결과", "",
         "자료: Jones et al. 2020 *Am Nat* 196:316–332, Dryad doi:10.5061/dryad.8gtht76km (공개 자료 재분석).",
         f"`python run_all.py` 로 다시 만들 수 있습니다 (이 부분 실행 {elapsed:.1f}초, 무작위 요소 없음).", "",
         "## 1. 어구티 부위는 깊게 갈린 두 하플로타입으로 나뉜다 (fig7)", "",
         f"- 106마리(워싱턴 {gt.loc['WA','n'] if 'WA' in gt.index else 0}, 오리건 {gt.loc['OR','n'] if 'OR' in gt.index else 0}, "
         f"몬태나 {gt.loc['MT','n'] if 'MT' in gt.index else 0}) × 2 = 하플로타입 {n_hap}개, 공통 변이 위치 {len(ag['pos'])}개 (약 596 kb).",
         f"- 털색 정보 없이 하플로타입끼리의 차이만으로 두 무리로 나눔 → 원 논문의 '겨울 흰색 동형접합' 기준 패널 24마리의 "
         f"하플로타입 {ag['panel_share']:.0%} 가 한 무리에 들어감 → 그 무리 = **흰색**, 다른 무리 = **갈색** ({nb}개).",
         f"- 무리 사이 차이(dxy) {_f(dxy)} vs 무리 안 차이(π) 갈색 {_f(pb)}, 흰색 {_f(pw)} (변이 위치당). "
         f"사이가 안보다 {dxy / pb:.1f}배(갈색 기준), {dxy / pw:.1f}배(흰색 기준) 큼 → 같은 종 안의 흔한 변이가 아니라 오래 따로 지낸 두 계통.",
         f"- 털색과 일치한다고 보고된 위치(chr4:{A.FOCAL_SITE:,}, ASIP 전사 시작점에서 약 {focal_kb:.0f} kb 위쪽)와 비교: "
         f"갈색 무리의 {conc.loc['brown','brown_allele'] / conc.loc['brown'].drop('haplotype_group', errors='ignore').sum():.0%}, "
         f"흰색 무리의 {conc.loc['white','white_allele'] / conc.loc['white'].drop('haplotype_group', errors='ignore').sum():.0%} 가 일치. "
         "어긋나는 소수는 그 위치 근처에서 재조합된 하플로타입으로 보입니다.",
         f"- 선택의 흔적(EHH): 초점 위치에서 같은 하플로타입이 유지되는 거리(EHH<0.5 될 때까지) "
         f"갈색 대립유전자 왼쪽 {ext[('brown','left')]/1000:.0f} kb / 오른쪽 {ext[('brown','right')]/1000:.0f} kb, "
         f"흰색 대립유전자 {ext[('white','left')]/1000:.0f} kb / {ext[('white','right')]/1000:.0f} kb → 갈색 대립유전자가 최근에 빠르게 퍼졌다(선택적 휩쓸림)는 것과 맞음.",
         "", "| 개체군 | WW | BW | BB | 갈색 대립유전자 빈도 |", "|---|---|---|---|---|"]
    for p, r in gt.iterrows():
        L.append(f"| {p} | {int(r['WW'])} | {int(r['BW'])} | {int(r['BB'])} | {r['brown_allele_freq']:.2f} |")
    L += ["", "BB = 겨울에 갈색(열성), 초점 위치 기준. 기준 패널 24마리는 원 논문이 흰색 동형접합을 골라 넣은 것이라 "
          "개체군 빈도는 무작위 표본 빈도가 아닙니다.", "",
          "## 2. 미토콘드리아는 어구티와 다른 역사를 보여준다 (fig8)", "",
          f"- 미토콘드리아 유전체 {len(mt['names'])}개 (눈덧신토끼 {int((mt['ind']['species']=='snowshoe').sum())}, "
          f"검은꼬리잭토끼 {int((mt['ind']['species']=='jackrabbit').sum())}, 외군 집토끼 1), 이웃결합(NJ) 계통수.",
          f"- 눈덧신토끼 미토콘드리아는 두 계통으로 갈림: 잭토끼와 가까운 계통(평균 거리 {_f(s[('jackrabbit-like','jackrabbit')],4)}) vs "
          f"북방 계통({_f(s[('boreal','jackrabbit')],4)}). 두 눈덧신토끼 계통 사이 거리 {_f(s[('boreal','jackrabbit-like')],4)}.",
          f"- 잭토끼 + 잭토끼형 계통이 한 무리: 전체 자료 {'예' if jk.iloc[0]['jackrabbitlike_plus_jackrabbit_clade'] else '아니오'}, "
          f"정렬을 16조각으로 나눠 하나씩 뺀 잭나이프 {int(jkb['jackrabbitlike_plus_jackrabbit_clade'].sum())}/16. "
          f"눈덧신토끼 전체가 한 무리: {'예' if jk.iloc[0]['snowshoe_monophyletic'] else '아니오'}.",
          "- 즉 태평양 북서부(워싱턴·오리건) 눈덧신토끼의 상당수는 다른 눈덧신토끼보다 잭토끼에 훨씬 가까운 미토콘드리아를 가짐. "
          "이전 연구도 같은 현상을 보고했고(Cheng et al. 2014), 잭토끼로부터의 오래전 미토콘드리아 유입으로 해석했습니다"
          "(Melo-Ferreira et al. 2014).",
          "- **처음 예상(‘미토콘드리아는 종끼리 묶인다’)은 틀렸습니다.** 대신 아래처럼 더 강한 비교가 가능해졌습니다."]
    if len(tests):
        t0, t1 = tests.iloc[0], tests.iloc[1]
        L += [f"- 워싱턴 개체(두 미토콘드리아 계통이 섞여 있음): 갈색 대립유전자 수 평균 잭토끼형 {t0['mean_jackrabbit_like']:.2f} "
              f"(n={int(t0['n_jackrabbit_like'])}) vs 북방형 {t0['mean_boreal']:.2f} (n={int(t0['n_boreal'])}), Mann–Whitney p = {t0['p_value']:.2f}. "
              f"갈색 대립유전자 보유 비율 {t1['mean_jackrabbit_like']:.0%} vs {t1['mean_boreal']:.0%}, Fisher p = {t1['p_value']:.2f}.",
              "- → 어구티 갈색 대립유전자는 미토콘드리아 계통과 상관없이 퍼져 있음. 잭토끼 조상을 많이 가진 개체가 "
              "어구티도 잭토끼 것을 갖는 게 아니라, 어구티 부위가 따로 퍼졌다는 뜻입니다 (표본이 작아 '차이 없음'을 증명하지는 못함)."]
    L += ["", "## 3. 어구티는 잭토끼에서 들어온 조각 중 상위 0.5% 길이 (fig9)", "",
          f"- 겨울 갈색 워싱턴 개체 한 마리의 유전체에서 찾은 잭토끼 유래 조각 {tr['n_tracts']:,}개, 합계 {tr['total_bp']/1e6:.1f} Mb.",
          f"- 조각 길이 중앙값 {tr['median_length']/1000:.1f} kb, 평균 {tr['mean_length']/1000:.1f} kb.",
          f"- 어구티(ASIP)를 포함한 조각: {tr.get('agouti_tract','없음')} ({tr.get('agouti_tract_length',0)/1000:.0f} kb), "
          f"길이 순위 {tr.get('agouti_tract_rank','-')}/{tr['n_tracts']} (상위 {tr.get('agouti_tract_top_percent',np.nan):.1f}%), 중앙값의 {tr.get('agouti_vs_median_fold',np.nan):.1f}배.",
          "- 오래전 잡종화로 들어온 조각은 세대가 지나며 재조합으로 잘게 쪼개지므로, 어구티 조각이 이렇게 길게 남은 것은 "
          "갈색 대립유전자가 비교적 최근에 빠르게 퍼졌다는 1번의 EHH 결과와 같은 방향입니다.",
          "", "## 종합", "",
          "발현 분석: 어구티는 털갈이 초기에 켜지는 스위치. DNA 분석: 겨울에도 갈색인 눈덧신토끼는 이 스위치 부위(ASIP 위쪽 조절 부위)를 "
          "털색을 바꾸지 않는 근연종 검은꼬리잭토끼에게서 받았고, 그 부위만 최근 강하게 퍼졌습니다. 같은 어구티 부위가 "
          "잭토끼에서는 '1년 내내 갈색', 눈덧신토끼에 들어와서는 '겨울에도 갈색'이라는 다른 결과를 냅니다.", "",
          "## 한계", "",
          "- 개체별 털색은 직접 관찰값이 아니라 원 논문처럼 어구티 유전자형으로 추정한 것입니다. 흰색/갈색 이름은 "
          "원 논문이 흰색 동형접합으로 고른 기준 패널로 정했습니다.",
          "- 기준 패널 중 어느 5마리가 몬태나인지는 파일에 없어 개수로 추정했습니다 (config/agouti_panel_origin.tsv). "
          "흰색/갈색 판정에는 영향이 없고 개체군별 표에만 영향이 있습니다.",
          "- 어구티 VCF 에는 잭토끼가 없어 '갈색 하플로타입 = 잭토끼 하플로타입'을 직접 비교하지는 못했습니다. "
          "그 근거는 유입 조각 파일(원 논문의 PhyloNet-HMM 결과)입니다.",
          "- 유입 조각은 개체 한 마리 결과이고, 원 논문 본문은 조각 길이 '중앙값 28,940 bp'라고 적었지만 Dryad 파일로 계산하면 "
          f"중앙값 {tr['median_length']:,.0f} bp, 평균 {tr['mean_length']:,.0f} bp 입니다 (본문 값은 평균에 가까움).",
          "- 미토콘드리아는 모계로만 전해지는 한 덩어리 유전자라 유전체 전체를 대표하지 않습니다.", ""]
    (out / "summary.md").write_text("\n".join(L), encoding="utf-8")
