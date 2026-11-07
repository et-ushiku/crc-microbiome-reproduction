"""
大腸がん × 腸内細菌 便潜血検査(FOBT)との組み合わせの再検証（フェーズ1-4）

データ: Wirbel 2019 のうち FOBT の結果がある 2コホート (FR-CRC, US-CRC-2)

crc_microbiome.py の「感度 52% → 75%」は、1コホートの中で結果を見ながら
しきい値を選んだ値だった。ここでは試験コホートを見ずに評価する。
  - 菌モデルは試験コホートを除いたデータで学習する
  - 採便時期の交絡があるドイツと、中国の内視鏡後の検体は学習に使わない
  - しきい値は学習データの out-of-fold スコアで事前に決める
  - 組み合わせは事前に決めた単純な OR ルール（FOBT 陽性 または 菌スコアが基準超え）
  - スタッキング（菌スコア + FOBT のロジスティック回帰）はもう一方のコホートで学習する

実行: run.bat crc_fobt.py
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict

from crc_cross_cohort import BASE, STUDY_LABEL, SEED, load_data, models

OUT = BASE / "results" / "fobt"
FOBT_STUDIES = ["FR-CRC", "US-CRC-2"]
TARGET_SPECS = [0.90, 0.95]
N_BOOT = 2000


def fit_score(rf, X, y, tr, te):
    rf.fit(X[tr], y[tr])
    return pd.Series(rf.predict_proba(X[te])[:, 1], index=X.index[te])


def train_threshold(rf, X, y, tr, spec):
    """学習データの out-of-fold スコアから、健常で特異度 spec になるしきい値を決める"""
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    oof = cross_val_predict(rf, X[tr], y[tr], cv=cv, method="predict_proba")[:, 1]
    return np.quantile(oof[y[tr].values == 0], spec)


def rates(pos, y):
    case, ctr = pos[y == 1], pos[y == 0]
    return int(case.sum()), len(case), int((~ctr).sum()), len(ctr)


def fmt(pos, y):
    h, n, tn, m = rates(pos, y)
    return f"感度 {h}/{n} = {h / n:.0%} / 特異度 {tn}/{m} = {tn / m:.0%}"


def gain_ci(a, b, y, rng):
    """感度の差 (b - a) のブートストラップ 95%CI。症例を再抽出する"""
    case = np.flatnonzero(y == 1)
    diffs = [(b[i].mean() - a[i].mean()) for i in (rng.choice(case, len(case)) for _ in range(N_BOOT))]
    return np.percentile(diffs, [2.5, 97.5])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    X, meta = load_data()
    y, study = (meta["Group"] == "CRC").astype(int), meta["Study"]
    has_fobt = meta["FOBT"].isin(["Positive", "Negative"])
    fobt = (meta["FOBT"] == "Positive")
    clean = (study != "DE-CRC") & ~((study == "CN-CRC") & (meta["Sampling_rel_to_colonoscopy"] != "BEFORE"))
    rf = models()["ランダムフォレスト"]

    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    log("[対象] 試験コホート (FOBT の結果がある人のみ)")
    for s in FOBT_STUDIES:
        m = (study == s) & has_fobt
        log(f"  {STUDY_LABEL[s]}: がん {int(y[m].sum())} / 健常 {int((y[m] == 0).sum())}")
    log()

    pooled = {spec: {"y": [], "fobt": [], "micro": [], "or": []} for spec in TARGET_SPECS}
    scores = {}
    for s in FOBT_STUDIES:
        te = (study == s) & has_fobt
        tr = clean & (study != s)
        score = fit_score(rf, X, y, tr, te)
        scores[s] = score
        yy, ff = y[te].values, fobt[te].values
        log(f"[{STUDY_LABEL[s]}]  学習 {int(tr.sum())}人  菌スコア AUC {roc_auc_score(yy, score):.3f}")
        log(f"  FOBT のみ: {fmt(ff, yy)}")
        for spec in TARGET_SPECS:
            cut = train_threshold(rf, X, y, tr, spec)
            mi = score.values > cut
            combo = mi | ff
            log(f"  学習データで決めた基準 (目標特異度 {spec:.0%}, しきい値 {cut:.3f})")
            log(f"    菌のみ:      {fmt(mi, yy)}")
            log(f"    OR ルール:   {fmt(combo, yy)}")
            lo, hi = gain_ci(ff, combo, yy, rng)
            extra = int((combo & ~ff)[yy == 1].sum())
            log(f"    FOBT に対する感度の増分: {(combo[yy == 1].mean() - ff[yy == 1].mean()):+.0%} "
                f"(95%CI {lo:+.0%}〜{hi:+.0%}) / FOBT が見逃して追加で拾えたがん {extra}人")
            p = pooled[spec]
            p["y"].append(yy); p["fobt"].append(ff); p["micro"].append(mi); p["or"].append(combo)
        log()

    log("[2コホート合算]")
    for spec, p in pooled.items():
        yy, ff, mi, combo = (np.concatenate(p[k]) for k in ("y", "fobt", "micro", "or"))
        lo, hi = gain_ci(ff, combo, yy, rng)
        log(f"  目標特異度 {spec:.0%}")
        log(f"    FOBT のみ:  {fmt(ff, yy)}")
        log(f"    菌のみ:     {fmt(mi, yy)}")
        log(f"    OR ルール:  {fmt(combo, yy)}")
        log(f"    感度の増分: {(combo[yy == 1].mean() - ff[yy == 1].mean()):+.0%} (95%CI {lo:+.0%}〜{hi:+.0%})")
    log()

    # スタッキング: 一方の FOBT コホートで重みを学習し、もう一方で試験する
    # 学習側のスコアは、試験コホートも除いたモデルで計算して情報漏れを防ぐ
    log("[スタッキング: もう一方のコホートで学習した 菌スコア + FOBT]")
    for s, other in (FOBT_STUDIES, FOBT_STUDIES[::-1]):
        te = (study == s) & has_fobt
        tr_s = (study == other) & has_fobt
        base = clean & (study != s) & (study != other)
        score_tr = fit_score(rf, X, y, base, tr_s)
        Z_tr = np.column_stack([score_tr.values, fobt[tr_s].astype(float).values])
        Z_te = np.column_stack([scores[s].values, fobt[te].astype(float).values])
        lr = LogisticRegression(class_weight="balanced", max_iter=1000).fit(Z_tr, y[tr_s])
        p = lr.predict_proba(Z_te)[:, 1]
        yy = y[te].values
        a0, a1 = roc_auc_score(yy, scores[s].values), roc_auc_score(yy, p)
        diffs = []
        for _ in range(N_BOOT):
            i = rng.integers(0, len(yy), len(yy))
            if yy[i].min() != yy[i].max():
                diffs.append(roc_auc_score(yy[i], p[i]) - roc_auc_score(yy[i], scores[s].values[i]))
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        log(f"  {STUDY_LABEL[other]}で学習 → {STUDY_LABEL[s]}で試験: AUC {a0:.3f} → {a1:.3f} "
            f"(差 {a1 - a0:+.3f}, 95%CI {lo:+.3f}〜{hi:+.3f})")

    (OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\n結果を保存しました: {OUT}")


if __name__ == "__main__":
    main()
