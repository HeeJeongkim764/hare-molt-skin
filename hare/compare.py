"""두 털갈이(봄·가을)를 털갈이 진행 순서(초기·중간·후기)로 맞춰 비교.

봄 털갈이(눈덧신토끼): 초기 = 흰색(W), 후기 = 갈색(B)
가을 털갈이(산토끼)  : 초기 = 갈색(B), 후기 = 흰색(W)
색 라벨과 진행 순서가 두 계절에서 엇갈리므로 두 가설을 가를 수 있다.
  - 어구티가 모낭주기를 따른다면 → 두 계절 모두 "초기 > 후기"
  - 어구티가 털색 라벨을 따른다면 → 두 계절 모두 "흰색 > 갈색"
"""
import numpy as np

from . import STAGES
from .stats import _all_relabelings, exact_test

PROGRESSION = ["early", "mid", "late"]


def reorder(mat, prog):
    """개체 × (W, I, B) 행렬 → 개체 × (초기, 중간, 후기)."""
    return mat[:, [STAGES.index(prog[p]) for p in PROGRESSION]]


def within_corr_test(y, x):
    """개체 중심화된 y–x 상관과, 개체 안에서 y 의 단계 배정만 섞는 정확 순열 p (양측)."""
    yc = y - y.mean(axis=1, keepdims=True)
    xc = x - x.mean(axis=1, keepdims=True)

    def r_of(a, b):
        a = a.reshape(a.shape[0], -1)
        b = b.ravel()
        a = a - a.mean(axis=1, keepdims=True)
        bb = b - b.mean()
        return (a @ bb) / (np.sqrt((a ** 2).sum(axis=1)) * np.sqrt((bb ** 2).sum()))

    idx = _all_relabelings(yc.shape[0])
    perm = np.take_along_axis(np.broadcast_to(yc, idx.shape), idx, axis=2)
    r_obs = float(r_of(yc[None], xc)[0])
    r_perm = r_of(perm, xc)
    return r_obs, float(np.mean(np.abs(r_perm) >= abs(r_obs) - 1e-12))


def summarize(name, label, prog, res, target, prolif):
    """한 데이터셋의 비교용 수치."""
    asip = reorder(res["asip"], prog)
    pro = reorder(res["score_mats"][prolif], prog)
    ta, tp = exact_test(asip), exact_test(pro)
    r, p_r = within_corr_test(asip, pro)
    adj = res["adj"].set_index("covariate")
    white_minus_brown = ta["diff_W_minus_B"] if prog["early"] == "W" else -ta["diff_W_minus_B"]
    return {"dataset": name, "label": label, "n_individuals": asip.shape[0],
            "early_stage": prog["early"], "late_stage": prog["late"],
            f"{target}_early_minus_late": ta["diff_W_minus_B"], f"{target}_p_early_vs_late": ta["p_W_vs_B"],
            f"{target}_p_stage": ta["p_stage"], f"{target}_white_minus_brown": white_minus_brown,
            f"{prolif}_early_minus_late": tp["diff_W_minus_B"], f"{prolif}_p_early_vs_late": tp["p_W_vs_B"],
            f"r_{target}_{prolif}": r, f"p_r_{target}_{prolif}": p_r,
            f"{target}_effect_remaining_after_{prolif}": float(adj.loc[prolif, "fraction_stage_effect_remaining"])
            if prolif in adj.index else np.nan,
            "n_permutations": ta["n_permutations"]}


def verdict(rows, target):
    """가을 털갈이에서 어구티 방향으로 두 가설 판정 (봄은 두 가설의 예측이 같아 판정에 쓰지 않음)."""
    out = []
    for r in rows:
        if r["early_stage"] == "W":
            out.append(f"{r['dataset']}: 봄 털갈이는 초기 = 흰색이라 두 가설의 예측이 같음 (판정에 쓰지 않음)")
            continue
        d, p = r[f"{target}_early_minus_late"], r[f"{target}_p_early_vs_late"]
        direction = "초기(갈색) > 후기(흰색) → 모낭주기 가설 쪽" if d > 0 else "후기(흰색) > 초기(갈색) → 털색 라벨 가설 쪽"
        strength = "통계적으로 뒷받침" if p < 0.05 else f"방향만 관찰, 유의하지 않음 (p = {p:.3f})"
        out.append(f"{r['dataset']}: {direction}, {strength}")
    return out
