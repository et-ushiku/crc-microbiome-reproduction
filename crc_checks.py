"""
大腸がん × 腸内細菌 結果の頑健性チェック（報告書用）

やること:
  1. ステージ別の検出力: LOSO スコアで 早期(0/I/II) と 進行(III/IV) を比較
     感度は 各コホートの健常で特異度 90% に合わせたしきい値で計算
  2. 採便時期の交絡を除いた LOSO:
     ドイツ（がん=全員内視鏡後 / 健常=全員内視鏡前）を除外し、
     中国は内視鏡前に採便した人だけを使う
  3. 年齢・ライブラリサイズ単独の AUC（交絡の目安）

実行: run.bat crc_checks.py
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from crc_cross_cohort import BASE, STUDY_LABEL, SEED, load_data, models
from crc_adenoma import boot_ci

OUT = BASE / "results" / "checks"
EARLY, LATE = ["0", "I", "II"], ["III", "IV", "III/IV"]
TARGET_SPEC = 0.90


def loso_scores(X, y, study):
    """各コホートについて、それ以外で学習したモデルのスコアを返す"""
    rf = models()["ランダムフォレスト"]
    score = pd.Series(np.nan, index=X.index)
    for s in study.unique():
        te = study == s
        rf.fit(X[~te], y[~te])
        score[te] = rf.predict_proba(X[te])[:, 1]
    return score


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    X, meta = load_data()
    y, study = (meta["Group"] == "CRC").astype(int), meta["Study"]
    stage = meta["AJCC_stage"].astype("string")

    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    score = loso_scores(X, y, study)

    # --- 1. ステージ別
    log("[1. ステージ別 LOSO]  AUC (95%CI) / 特異度90%での感度")
    pooled = {"早期(0/I/II)": [0, 0], "進行(III/IV)": [0, 0]}
    for s in STUDY_LABEL:
        ctr = (study == s) & (y == 0)
        cut = score[ctr].quantile(TARGET_SPEC)
        for label, stages in (("早期(0/I/II)", EARLY), ("進行(III/IV)", LATE)):
            case = (study == s) & (y == 1) & stage.isin(stages)
            if case.sum() < 5:
                continue
            m = ctr | case
            lo, hi = boot_ci(y[m], score[m], rng)
            hits = int((score[case] > cut).sum())
            pooled[label][0] += hits
            pooled[label][1] += int(case.sum())
            log(f"  {STUDY_LABEL[s]:<8} {label}: {roc_auc_score(y[m], score[m]):.2f} ({lo:.2f}-{hi:.2f})"
                f" / 感度 {hits}/{case.sum()}")
    for label, (hits, n) in pooled.items():
        log(f"  全体 {label}: 感度 {hits}/{n} = {hits / n:.0%}")
    log()

    # --- 2. 採便時期の交絡を除いた LOSO
    keep = (study != "DE-CRC") & ~((study == "CN-CRC") & (meta["Sampling_rel_to_colonoscopy"] != "BEFORE"))
    score2 = loso_scores(X[keep], y[keep], study[keep])
    log("[2. 採便時期の交絡を除いた LOSO]  全データ → 除外後")
    main_aucs, clean_aucs = [], []
    for s in STUDY_LABEL:
        a = roc_auc_score(y[study == s], score[study == s])
        main_aucs.append(a)
        m = keep & (study == s)
        if m.any():
            b = roc_auc_score(y[m], score2[m])
            lo, hi = boot_ci(y[m], score2[m], rng)
            clean_aucs.append(b)
            log(f"  {STUDY_LABEL[s]:<8} {a:.3f} → {b:.3f} ({lo:.2f}-{hi:.2f})  n={m.sum()}")
        else:
            log(f"  {STUDY_LABEL[s]:<8} {a:.3f} → 除外")
    log(f"  平均 {np.mean(main_aucs):.3f} → {np.mean(clean_aucs):.3f}")
    log()

    # --- 3. 年齢・ライブラリサイズ単独の AUC
    log("[3. 交絡の目安: 単独の AUC（0.5 に近いほど無関係）]")
    for s in STUDY_LABEL:
        parts = []
        for col, label in (("Age", "年齢"), ("Library_Size", "ライブラリサイズ")):
            m = (study == s) & meta[col].notna()
            parts.append(f"{label} {roc_auc_score(y[m], meta.loc[m, col]):.2f}" if m.sum() else f"{label} -")
        log(f"  {STUDY_LABEL[s]:<8} " + " / ".join(parts))

    (OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\n結果を保存しました: {OUT}")


if __name__ == "__main__":
    main()
