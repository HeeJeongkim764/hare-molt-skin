"""근연종 어구티 DNA 비교 (Jones et al. 2020 공개 자료 재분석).

질문: 겨울에도 갈색인 눈덧신토끼의 어구티 부위는 털색을 바꾸지 않는 근연종(검은꼬리잭토끼)에서 왔는가?
  1) 어구티 부위 하플로타입이 두 갈래로 깊게 갈리는가, 어느 쪽이 겨울 갈색인가        (fig7)
  2) 몸 전체 계통(미토콘드리아)은 어구티 유전자형과 상관없이 눈덧신토끼끼리 묶이는가    (fig8)
  3) 어구티는 잭토끼에서 들어온 유전체 조각 중 어디쯤(길이 순위)에 있는가               (fig9)

무작위 요소가 없습니다(군집·잭나이프·순위 모두 결정적). scipy 없이 numpy 만 씁니다.
"""
import gzip
import math
from pathlib import Path

import numpy as np
import pandas as pd

# Ensembl OryCun2.0, ENSOCUG00000011138 (음성 가닥: 전사 시작점이 큰 좌표 쪽)
ASIP = {"chrom": "4", "start": 5435027, "end": 5439803, "strand": "-"}
# Jones et al. 2020: 겨울 털색과 완벽히 일치한다고 보고된 위치 (startmrca 선택 위치)
FOCAL_SITE = 5480355
POP_ORDER = ["WA", "OR", "MT"]


# ------------------------------------------------------------------ 읽기
def read_vcf(path):
    """phased VCF → 샘플 목록, 위치, REF/ALT, 하플로타입 행렬(위치 × 2n, 0/1). 다중 대립 위치는 뺌."""
    opener = gzip.open if str(path).endswith(".gz") else open
    samples, pos, ref, alt, rows, n_multi = None, [], [], [], [], 0
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").rstrip("\t").split("\t")
            if line.startswith("#"):
                samples = t[9:]
                continue
            if "," in t[4] or len(t[3]) != 1 or len(t[4]) != 1:
                n_multi += 1
                continue
            gts = t[9:9 + len(samples)]
            if any("|" not in g or "." in g for g in gts):
                raise ValueError(f"{path}: {t[1]} 위치에 phasing 안 된 유전자형/결측이 있습니다")
            pos.append(int(t[1]))
            ref.append(t[3])
            alt.append(t[4])
            rows.append([int(a) for g in gts for a in g.split("|")[:2]])
    if samples is None:
        raise ValueError(f"{path}: #CHROM 헤더가 없습니다")
    return {"samples": samples, "pos": np.array(pos), "ref": ref, "alt": alt,
            "H": np.array(rows, dtype=np.int8).reshape(len(pos), 2 * len(samples)), "n_multi": n_multi}


def read_probes(path):
    """BED (chrom, start, end). 탐침 번호는 파일 순서대로 1부터."""
    rows = [l.split() for l in Path(path).read_text().splitlines()]
    rows = [r for r in rows if len(r) >= 3]
    return pd.DataFrame({"probe": range(1, len(rows) + 1), "chrom": [r[0] for r in rows],
                         "start": [int(r[1]) for r in rows], "end": [int(r[2]) for r in rows]})


def read_tracts(path):
    rows = [l.split() for l in Path(path).read_text().splitlines() if l.strip()]
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "length", "n_sites"][:len(rows[0])])
    for c in df.columns[1:]:
        df[c] = df[c].astype(int)
    return df


def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if names:
                seqs.append("".join(cur))
            names.append(line[1:].split()[0])
            cur = []
        elif line.strip():
            cur.append(line.strip().upper())
    if names:
        seqs.append("".join(cur))
    if len({len(s) for s in seqs}) != 1:
        raise ValueError(f"{path}: 정렬된 서열 길이가 서로 다릅니다")
    return names, seqs


def norm_id(name):
    """'Lib_3_Strauser_79' / 'Strauser79_OR' / 'A0901_WA' → 'strauser79' / 'a0901' (파일 간 개체 맞추기)."""
    s = name.lower()
    if s.startswith("lib_3_"):
        s = s[6:]
    for suf in ("_wa", "_or", "_mt", "_bc", "_btjr", "_pa", "_ut"):
        if s.endswith(suf):
            s = s[: -len(suf)]
    return s.replace("_", "")


# ------------------------------------------------------------------ 두 개체군 합치기
def merge_populations(vcfs, panel_origin=None):
    """{'WA': vcf, 'OR': vcf} → 한 표. 두 파일에 모두 있는 개체 = 원 논문의 기준 패널(겨울 흰색 동형접합).

    공통 위치(REF/ALT 동일)만 쓰고, 패널 개체는 출신 개체군 파일의 유전자형을 씁니다
    (출신을 모르면 앞 파일). 반환: samples 표, pos, H(위치 × 2n)
    """
    names = list(vcfs)
    panel = set(vcfs[names[0]]["samples"]).intersection(*[vcfs[n]["samples"] for n in names[1:]])
    keys = None
    for n in names:
        v = vcfs[n]
        k = {(p, r, a) for p, r, a in zip(v["pos"], v["ref"], v["alt"])}
        keys = k if keys is None else keys & k
    keys = sorted(keys)
    pos = np.array([k[0] for k in keys])
    origin = {} if panel_origin is None else dict(zip(panel_origin["sample"], panel_origin["population"]))
    basis = {} if panel_origin is None else dict(zip(panel_origin["sample"], panel_origin["basis"]))
    rows, cols = [], []
    for n in names:
        v = vcfs[n]
        idx = {(p, r, a): i for i, (p, r, a) in enumerate(zip(v["pos"], v["ref"], v["alt"]))}
        site_idx = [idx[k] for k in keys]
        for j, s in enumerate(v["samples"]):
            if s in panel:
                pop = origin.get(s, "panel")
                src = pop if pop in vcfs else names[0]
                if src != n:
                    continue
                rows.append({"sample": s, "population": pop, "in_panel": True, "source_file": n,
                             "population_basis": basis.get(s, "")})
            else:
                rows.append({"sample": s, "population": n, "in_panel": False, "source_file": n,
                             "population_basis": "개체군 파일에만 있음"})
            cols.append(v["H"][site_idx][:, [2 * j, 2 * j + 1]])
    return pd.DataFrame(rows), pos, np.hstack(cols).astype(np.int8)


# ------------------------------------------------------------------ 하플로타입 군집
def hap_distance(H):
    """하플로타입 쌍마다 다른 위치의 비율 (위치 × 하플로타입 행렬)."""
    X = H.T.astype(np.float64)
    diff = X @ (1 - X).T
    return (diff + diff.T) / H.shape[0]


def upgma(D):
    """평균 연결 군집. 반환: 잎 순서, 마지막 합침에서 갈린 두 무리(0/1 라벨). 결정적(같은 값이면 앞 번호)."""
    n = len(D)
    D = D.astype(np.float64).copy()
    np.fill_diagonal(D, np.inf)
    members = {i: [i] for i in range(n)}
    active = list(range(n))
    children = {}
    nxt = n
    last = None
    while len(active) > 1:
        sub = D[np.ix_(active, active)]
        k = int(np.argmin(sub))
        a, b = active[k // len(active)], active[k % len(active)]
        a, b = min(a, b), max(a, b)
        na, nb = len(members[a]), len(members[b])
        newrow = (D[a] * na + D[b] * nb) / (na + nb)
        D = np.pad(D, ((0, 1), (0, 1)), constant_values=np.inf)
        D[nxt, :len(newrow)] = newrow
        D[:len(newrow), nxt] = newrow
        D[nxt, nxt] = np.inf
        for x in (a, b):
            D[x, :] = np.inf
            D[:, x] = np.inf
        members[nxt] = members[a] + members[b]
        children[nxt] = (a, b)
        active = [x for x in active if x not in (a, b)] + [nxt]
        last = nxt
        nxt += 1
    order = members[last] if last is not None else [0]
    labels = np.zeros(n, dtype=int)
    if last is not None:
        labels[members[children[last][1]]] = 1
    return np.array(order), labels


def two_groups(H):
    """하플로타입을 두 무리로. UPGMA 의 첫 갈림으로 시작해, 각 무리 중심(대립유전자 빈도)에 더 가까운 쪽으로
    다시 배정하기를 바뀌지 않을 때까지 반복 (재조합 개체 한두 개가 따로 떨어지는 것을 막음)."""
    D = hap_distance(H)
    order, lab = upgma(D)
    for _ in range(100):
        if lab.min() == lab.max():
            break
        cent = [H[:, lab == g].mean(1) for g in (0, 1)]
        d = np.array([np.abs(H - c[:, None]).mean(0) for c in cent])
        new = d.argmin(0)
        if np.array_equal(new, lab):
            break
        lab = new
    return lab, order, D


def name_groups(lab, samples):
    """기준 패널(겨울 흰색 동형접합)의 하플로타입 대부분이 속한 무리 = white, 다른 무리 = brown."""
    hap_panel = np.repeat(samples["in_panel"].values, 2)
    if hap_panel.sum() == 0:
        raise ValueError("기준 패널(두 파일 공통 개체)이 없어 흰색/갈색 무리를 정할 수 없습니다")
    share = [(lab[hap_panel] == g).mean() for g in (0, 1)]
    white = int(np.argmax(share))
    names = np.where(lab == white, "white", "brown")
    return names, max(share)


# ------------------------------------------------------------------ 다양성
def site_pi(H):
    n = H.shape[1]
    k = H.sum(1).astype(np.float64)
    return k * (n - k) / (n * (n - 1) / 2) if n > 1 else np.full(len(H), np.nan)


def site_dxy(H1, H2):
    n1, n2 = H1.shape[1], H2.shape[1]
    k1, k2 = H1.sum(1).astype(np.float64), H2.sum(1).astype(np.float64)
    return (k1 * (n2 - k2) + (n1 - k1) * k2) / (n1 * n2)


def block_jackknife(values, blocks):
    """위치별 값의 평균과, 블록(탐침) 하나씩 빼고 다시 계산한 잭나이프 표준오차."""
    values, blocks = np.asarray(values, float), np.asarray(blocks)
    ub = np.unique(blocks)
    est = values.mean()
    if len(ub) < 2:
        return est, np.nan
    loo = np.array([values[blocks != b].mean() for b in ub])
    se = math.sqrt((len(ub) - 1) / len(ub) * ((loo - loo.mean()) ** 2).sum())
    return est, se


def nearest_probe(pos, probes):
    mid = ((probes["start"] + probes["end"]) / 2).values
    return probes["probe"].values[np.abs(pos[:, None] - mid[None, :]).argmin(1)]


# ------------------------------------------------------------------ EHH (선택의 흔적)
def ehh(H, pos, focal_idx):
    """초점 위치에서 양쪽으로 멀어지며, 같은 하플로타입 쌍이 남아 있는 비율 (Sabeti et al. 2002 EHH)."""
    out = []
    n = H.shape[1]
    if n < 2:
        return pd.DataFrame(columns=["side", "position", "distance", "ehh"])
    for side, rng in (("left", range(focal_idx, -1, -1)), ("right", range(focal_idx, len(pos)))):
        keys = [""] * n
        for i in rng:
            col = H[i]
            keys = [k + str(c) for k, c in zip(keys, col)]
            _, counts = np.unique(keys, return_counts=True)
            e = (counts * (counts - 1)).sum() / (n * (n - 1))
            out.append({"side": side, "position": int(pos[i]), "distance": int(abs(pos[i] - pos[focal_idx])),
                        "ehh": float(e)})
    return pd.DataFrame(out)


def ehh_extent(df, threshold=0.5):
    """EHH 가 threshold 아래로 처음 떨어지는 거리 (쪽별). 끝까지 안 떨어지면 마지막 거리와 '이상' 표시."""
    res = {}
    for side in ("left", "right"):
        d = df[df["side"] == side].sort_values("distance")
        below = d[d["ehh"] < threshold]
        res[side] = (int(below["distance"].iloc[0]), False) if len(below) else (int(d["distance"].iloc[-1]), True)
    return res


# ------------------------------------------------------------------ 계통수 (미토콘드리아)
def p_distance(seqs):
    """쌍마다 A/C/G/T 가 둘 다 있는 자리만 비교한 염기 차이 비율."""
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    M = np.array([[code.get(c, -1) for c in s] for s in seqs], dtype=np.int8)
    valid = M >= 0
    n = len(seqs)
    D = np.zeros((n, n))
    for i in range(n):
        both = valid[i] & valid
        diff = (M[i] != M) & both
        D[i] = diff.sum(1) / np.maximum(both.sum(1), 1)
    return D


def neighbor_joining(D, names):
    """Saitou & Nei 1987. 반환: 간선 목록 [(부모, 자식, 길이)], 잎 이름은 그대로, 내부 노드는 'n0','n1'..."""
    D = np.array(D, float)
    nodes = list(names)
    edges = []
    k = 0
    while len(nodes) > 3:
        n = len(nodes)
        r = D.sum(1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        idx = int(np.argmin(Q))
        i, j = divmod(idx, n)
        i, j = min(i, j), max(i, j)
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = D[i, j] - li
        u = f"n{k}"
        k += 1
        edges += [(u, nodes[i], max(li, 0.0)), (u, nodes[j], max(lj, 0.0))]
        du = 0.5 * (D[i] + D[j] - D[i, j])
        keep = [x for x in range(n) if x not in (i, j)]
        D = np.vstack([np.hstack([D[np.ix_(keep, keep)], du[keep][:, None]]),
                       np.hstack([du[keep], [0.0]])])
        nodes = [nodes[x] for x in keep] + [u]
    a, b, c = nodes
    la = 0.5 * (D[0, 1] + D[0, 2] - D[1, 2])
    lb = D[0, 1] - la
    lc = D[0, 2] - la
    u = f"n{k}"
    edges += [(u, a, max(la, 0.0)), (u, b, max(lb, 0.0)), (u, c, max(lc, 0.0))]
    return edges


def root_tree(edges, outgroup):
    """outgroup 잎으로 가는 간선의 가운데에 뿌리를 둔 방향 있는 나무 → {부모: [(자식, 길이)]}, 뿌리 이름."""
    adj = {}
    for a, b, l in edges:
        adj.setdefault(a, []).append((b, l))
        adj.setdefault(b, []).append((a, l))
    (nb, l), = adj[outgroup]
    tree = {"root": [(outgroup, l / 2), (nb, l / 2)]}
    stack = [(nb, outgroup)]
    while stack:
        node, parent = stack.pop()
        kids = [(c, w) for c, w in adj[node] if c != parent]
        if kids:
            tree[node] = kids
            stack += [(c, node) for c, _ in kids]
    return tree, "root"


def leaves_under(tree, node):
    if node not in tree:
        return [node]
    out = []
    for c, _ in tree[node]:
        out += leaves_under(tree, c)
    return out


def is_clade(tree, root, group):
    """group 잎 집합이 (뿌리 있는 나무에서) 딱 한 무리를 이루는가."""
    group = set(group)
    for node in tree:
        if set(leaves_under(tree, node)) == group:
            return True
    return False


def to_newick(tree, node):
    if node not in tree:
        return node
    parts = [f"{to_newick(tree, c)}:{w:.6f}" for c, w in tree[node]]
    return "(" + ",".join(parts) + ")"


def mann_whitney(x, y):
    """양측 Mann–Whitney U, 정규근사(동순위 보정). scipy 없이."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return np.nan, np.nan
    allv = np.concatenate([x, y])
    order = allv.argsort(kind="mergesort")
    ranks = np.empty(len(allv))
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    U = ranks[:n1].sum() - n1 * (n1 + 1) / 2
    _, counts = np.unique(allv, return_counts=True)
    N = n1 + n2
    var = n1 * n2 / 12 * ((N + 1) - (counts ** 3 - counts).sum() / (N * (N - 1)))
    if var <= 0:
        return U, 1.0
    z = (U - n1 * n2 / 2) / math.sqrt(var)
    return U, math.erfc(abs(z) / math.sqrt(2))


# ------------------------------------------------------------------ 유입 조각
def tract_summary(tracts, chrom=ASIP["chrom"], start=ASIP["start"], end=ASIP["end"]):
    t = tracts.copy()
    t["rank_by_length"] = t["length"].rank(ascending=False, method="min").astype(int)
    hit = t[(t["chrom"] == chrom) & (t["start"] <= end) & (t["end"] >= start)]
    row = {"n_tracts": len(t), "median_length": float(t["length"].median()),
           "mean_length": float(t["length"].mean()), "total_bp": int(t["length"].sum()),
           "length_matches_end_minus_start": bool((t["end"] - t["start"] == t["length"]).all())}
    if len(hit):
        h = hit.iloc[0]
        row.update({"agouti_tract": f"{h['chrom']}:{h['start']}-{h['end']}", "agouti_tract_length": int(h["length"]),
                    "agouti_tract_rank": int(h["rank_by_length"]),
                    "agouti_tract_top_percent": 100 * h["rank_by_length"] / len(t),
                    "fraction_tracts_shorter": float((t["length"] < h["length"]).mean()),
                    "agouti_vs_median_fold": h["length"] / t["length"].median()})
    return row, t, hit
