"""
大腸がん × 腸内細菌 腺腫（がんの前段階）の検出（フェーズ1-3）

データ: crc_cross_cohort.py と同じ Wirbel 2019 データ。腺腫があるのは 4コホート
        (オーストリア / フランス / イタリア / アメリカ・カナダ)

やること:
  1. がん判別モデル（がん vs 健常 で学習）は腺腫を拾えるか
     → 各コホートを除いた残り全部で学習し、除いたコホートの 健常・腺腫・がん をスコア
  2. 腺腫専用モデル（腺腫 vs 健常 で学習）を LOSO で評価（4コホート）
  3. 菌1種ごとに「がん vs 健常」「腺腫 vs 健常」の AUC を比較
     （既知のがんマーカーと、Yachida 2019 が早期段階で報告した菌）
  4. 便潜血検査の陽性率をグループ別に（フランス・アメリカ/カナダ）

実行: run.bat crc_adenoma.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score

from crc_cross_cohort import BASE, STUDY_LABEL, SEED, load_data, models, within_study_auc

plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo", "MS Gothic", "sans-serif"]

OUT = BASE / "results" / "adenoma"
ADENOMA_STUDIES = ["AT-CRC", "FR-CRC", "IT-CRC", "US-CRC-2"]
GROUP_LABEL = {"CTR": "健常", "NAA": "小さい腺腫", "ADA": "腺腫", "CRC": "がん"}
# 注目する菌: 上4つ = 国をまたいだ大腸がんマーカー, 下2つ = Yachida 2019 が早期段階で増加と報告
FOCUS_SPECIES = ["Parvimonas micra", "Gemella morbillorum", "Peptostreptococcus stomatis",
                 "Fusobacterium nucleatum", "Atopobium parvulum", "Actinomyces odontolyticus"]
N_BOOT = 2000


def boot_ci(y, score, rng):
    """AUC のブートストラップ 95% 信頼区間"""
    y, score = np.asarray(y), np.asarray(score)
    aucs = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() != y[i].max():
            aucs.append(roc_auc_score(y[i], score[i]))
    return np.percentile(aucs, [2.5, 97.5])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    X, meta = load_data(groups=("CRC", "CTR", "ADA", "NAA"))
    group, study = meta["Group"], meta["Study"]

    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    log(f"菌種数: {X.shape[1]}")
    log(pd.crosstab(study.map(STUDY_LABEL), group.map(GROUP_LABEL)).to_string())
    log()

    # --- 1. がん判別モデルで腺腫をスコア（LOSO: 自分のコホートは学習に使わない）
    rf = models()["ランダムフォレスト"]
    crc_score = pd.Series(np.nan, index=X.index)
    for s in ADENOMA_STUDIES:
        tr = (study != s) & group.isin(["CRC", "CTR"])
        rf.fit(X[tr], (group[tr] == "CRC").astype(int))
        te = study == s
        crc_score[te] = rf.predict_proba(X[te])[:, 1]

    log("[1. がん判別モデルのスコアで 腺腫 vs 健常 を見分けられるか]  AUC (95%信頼区間)")
    for s in ADENOMA_STUDIES:
        for g in ["NAA", "ADA", "CRC"]:
            m = (study == s) & group.isin(["CTR", g])
            if (group[m] == g).sum() == 0:
                continue
            yy = (group[m] == g).astype(int)
            lo, hi = boot_ci(yy, crc_score[m], rng)
            log(f"  {STUDY_LABEL[s]:<8} {GROUP_LABEL[g]} vs 健常: "
                f"{roc_auc_score(yy, crc_score[m]):.2f} ({lo:.2f}-{hi:.2f})  n={(group[m] == g).sum()}")
    log()

    fig, axes = plt.subplots(1, len(ADENOMA_STUDIES), figsize=(13, 4.5), sharey=True)
    for ax, s in zip(axes, ADENOMA_STUDIES):
        gs = [g for g in ["CTR", "NAA", "ADA", "CRC"] if ((study == s) & (group == g)).any()]
        vals = [crc_score[(study == s) & (group == g)] for g in gs]
        ax.boxplot(vals, tick_labels=[GROUP_LABEL[g] for g in gs])
        for i, v in enumerate(vals, 1):
            ax.scatter(rng.normal(i, 0.05, len(v)), v, s=8, alpha=0.5)
        ax.set_title(STUDY_LABEL[s])
    axes[0].set_ylabel("がんらしさスコア")
    fig.suptitle("がん判別モデル（他コホートで学習）のスコア")
    fig.tight_layout()
    fig.savefig(OUT / "crc_model_scores.png", dpi=150)

    # --- 2. 腺腫専用モデル（腺腫 vs 健常）
    log("[2. 腺腫専用モデル (腺腫 vs 健常)]  AUC (95%信頼区間)")
    ada_mask = group.isin(["ADA", "CTR"]) & study.isin(ADENOMA_STUDIES)
    Xa, ya, sa = X[ada_mask], (group[ada_mask] == "ADA").astype(int), study[ada_mask]
    for name, m in models().items():
        log(f"  {name}")
        pooled_y, pooled_p = [], []
        for s in ADENOMA_STUDIES:
            te = sa == s
            within = within_study_auc(m, Xa[te], ya[te])
            m.fit(Xa[~te], ya[~te])
            p = m.predict_proba(Xa[te])[:, 1]
            lo, hi = boot_ci(ya[te], p, rng)
            log(f"    {STUDY_LABEL[s]:<8} 同じコホート内CV {within:.2f} / LOSO {roc_auc_score(ya[te], p):.2f} ({lo:.2f}-{hi:.2f})")
            pooled_y += list(ya[te]); pooled_p += list(p)
    log()

    # --- 3. 菌1種ごとの AUC: がん vs 健常 と 腺腫 vs 健常（4コホートの平均）
    def species_auc(col, g):
        aucs = []
        for s in ADENOMA_STUDIES:
            m = (study == s) & group.isin(["CTR", g])
            aucs.append(roc_auc_score((group[m] == g).astype(int), col[m]))
        return np.mean(aucs), aucs

    focus = {}
    for sp in FOCUS_SPECIES:
        cols = [c for c in X.columns if c.startswith(sp)]
        if cols:
            focus[sp] = X[cols].sum(axis=1)  # 同じ種に複数の mOTU があれば合算
    log("[3. 注目する菌の AUC (4コホート平均)  0.5より大 = その群で多い]")
    rows = []
    for sp, col in focus.items():
        crc_m, _ = species_auc(col, "CRC")
        ada_m, ada_each = species_auc(col, "ADA")
        rows.append((sp, crc_m, ada_m))
        log(f"  {sp:<28} がん {crc_m:.2f} / 腺腫 {ada_m:.2f}  (腺腫 コホート別: "
            + ", ".join(f"{a:.2f}" for a in ada_each) + ")")

    all_ada = pd.Series({c: species_auc(X[c], "ADA")[0] for c in X.columns})
    consistent = pd.Series({c: sum(a > 0.5 for a in species_auc(X[c], "ADA")[1]) for c in X.columns})
    top = all_ada[consistent == len(ADENOMA_STUDIES)].sort_values(ascending=False).head(10)
    log()
    log("[腺腫で多い菌 上位10 (4コホートすべてで AUC>0.5 のもの)]")
    for c, v in top.items():
        log(f"  {c.split(' [')[0]}: {v:.2f}")
    log()

    fig, ax = plt.subplots(figsize=(8, 4.5))
    yy = np.arange(len(rows))
    ax.barh(yy + 0.2, [r[1] - 0.5 for r in rows], 0.4, left=0.5, label="がん vs 健常", color="#c0392b")
    ax.barh(yy - 0.2, [r[2] - 0.5 for r in rows], 0.4, left=0.5, label="腺腫 vs 健常", color="#e6a23c")
    ax.axvline(0.5, c="gray", lw=0.8)
    ax.set_yticks(yy, [r[0] for r in rows])
    ax.invert_yaxis()
    ax.set(xlim=(0.35, 0.85), xlabel="AUC（4コホート平均、0.5 = 差なし）",
           title="がんマーカー菌は腺腫の段階ではほとんど増えていない")
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "focus_species.png", dpi=150)

    # --- 4. 便潜血検査の陽性率
    log("[4. 便潜血検査の陽性率]")
    for s in ["FR-CRC", "US-CRC-2"]:
        parts = []
        for g in ["CTR", "NAA", "ADA", "CRC"]:
            m = (study == s) & (group == g) & meta["FOBT"].notna()
            if m.any():
                parts.append(f"{GROUP_LABEL[g]} {(meta.loc[m, 'FOBT'] == 'Positive').mean():.0%} (n={m.sum()})")
        log(f"  {STUDY_LABEL[s]:<8} " + " / ".join(parts))

    (OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\n結果を保存しました: {OUT}")


if __name__ == "__main__":
    main()
