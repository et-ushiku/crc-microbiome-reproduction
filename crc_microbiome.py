"""
大腸がん × 腸内細菌 判別モデル（フェーズ1 サンプル）

データ: Zeller et al. 2014 (Mol Syst Biol) フランス 134人
        MetaPhlAn2 による種レベル相対存在量 + 便潜血検査(FOBT)結果
        出典: https://github.com/SegataLab/metaml (Pasolli et al. 2016)

やること:
  1. 大腸がん vs 健常 を腸内細菌で判別（繰り返し層化交差検証で AUC を評価）
  2. 便潜血検査のみ / 細菌のみ / 細菌+便潜血 の比較
  3. 腺腫（がんの前段階）のスコアがどうなるか
  4. 判別に効いた菌の可視化

実行: .venv\\Scripts\\python.exe crc_microbiome.py
"""
from pathlib import Path
import urllib.request

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score, roc_curve

plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo", "MS Gothic", "sans-serif"]

BASE = Path(__file__).parent
DATA_URL = "https://raw.githubusercontent.com/SegataLab/metaml/master/data/abundance.txt.bz2"
DATA_PATH = BASE / "data" / "abundance.txt.bz2"
OUT = BASE / "results"

DATASET = "Zeller_fecal_colorectal_cancer"
MIN_PREVALENCE = 0.10      # 10%未満の人にしか出ない菌は除外
N_SPLITS, N_REPEATS = 5, 20
SEED = 42


# ---------------------------------------------------------------- データ読み込み
def load_data():
    if not DATA_PATH.exists():
        DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
        print("データをダウンロード中...")
        urllib.request.urlretrieve(DATA_URL, DATA_PATH)

    raw = pd.read_csv(DATA_PATH, sep="\t", header=None, index_col=0,
                      dtype=str, low_memory=False)
    raw = raw.loc[:, raw.loc["dataset_name"] == DATASET]
    raw.columns = raw.loc["sampleID"]

    meta = raw.loc[["disease", "fobt", "age", "gender", "bmi", "ajcc_stage"]].T
    # 種レベル (s__) のみ。株レベル (t__) は除く
    species_rows = [i for i in raw.index if "|s__" in i and "|t__" not in i]
    X = raw.loc[species_rows].astype(float).T
    X.columns = [c.split("|s__")[-1] for c in X.columns]
    X = X / 100.0  # % → 割合

    prevalence = (X > 0).mean()
    X = X.loc[:, prevalence >= MIN_PREVALENCE]
    return X, meta


# ---------------------------------------------------------------- モデル
def models():
    log10 = FunctionTransformer(lambda a: np.log10(a + 1e-5))
    return {
        "ランダムフォレスト": RandomForestClassifier(
            n_estimators=500, max_features="sqrt", min_samples_leaf=2,
            class_weight="balanced", random_state=SEED, n_jobs=-1),
        "L1ロジスティック回帰": make_pipeline(
            log10, StandardScaler(),
            LogisticRegression(l1_ratio=1.0, solver="liblinear", C=0.3,
                               class_weight="balanced", max_iter=5000)),
    }


def cross_validate(model, X, y):
    """繰り返し層化K分割CV。fold毎AUCと、サンプル毎の平均OOFスコアを返す"""
    cv = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    aucs, oof_sum, oof_cnt = [], np.zeros(len(y)), np.zeros(len(y))
    for tr, te in cv.split(X, y):
        model.fit(X.iloc[tr], y[tr])
        p = model.predict_proba(X.iloc[te])[:, 1]
        aucs.append(roc_auc_score(y[te], p))
        oof_sum[te] += p
        oof_cnt[te] += 1
    return np.array(aucs), oof_sum / oof_cnt


def sens_at_spec(y, score, target_spec):
    """特異度 target_spec 以上を保ったときの最大感度"""
    fpr, tpr, _ = roc_curve(y, score)
    ok = (1 - fpr) >= target_spec - 1e-9
    return tpr[ok].max() if ok.any() else 0.0


# ---------------------------------------------------------------- メイン
def main():
    OUT.mkdir(exist_ok=True)
    X_all, meta = load_data()
    print(f"サンプル数: {len(X_all)}  菌種数(有病率{MIN_PREVALENCE:.0%}以上): {X_all.shape[1]}")
    print(meta["disease"].value_counts().to_string(), "\n")

    # がん vs 健常 のみで学習。腺腫は後で「未知データ」として評価する
    main_mask = meta["disease"].isin(["cancer", "n"])
    X, y = X_all[main_mask], (meta.loc[main_mask, "disease"] == "cancer").astype(int).values
    fobt = (meta.loc[main_mask, "fobt"] == "positive").astype(int).values

    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    # --- 1. 便潜血検査のみ
    fobt_sens = fobt[y == 1].mean()
    fobt_spec = 1 - fobt[y == 0].mean()
    log(f"[便潜血検査のみ]  感度 {fobt_sens:.1%}  特異度 {fobt_spec:.1%}")
    log()

    # --- 2. 細菌モデル
    results = {}
    for name, m in models().items():
        aucs, oof = cross_validate(m, X, y)
        results[name] = oof
        log(f"[細菌 {name}]  AUC {aucs.mean():.3f} ± {aucs.std():.3f}  "
            f"/ 便潜血と同じ特異度({fobt_spec:.0%})での感度 {sens_at_spec(y, oof, fobt_spec):.1%}")

    # --- 3. 細菌 + 便潜血
    X_comb = X.assign(FOBT陽性=fobt)
    aucs, oof_comb = cross_validate(models()["ランダムフォレスト"], X_comb, y)
    results["ランダムフォレスト + 便潜血"] = oof_comb
    log(f"[細菌+便潜血 RF]  AUC {aucs.mean():.3f} ± {aucs.std():.3f}  "
        f"/ 便潜血と同じ特異度での感度 {sens_at_spec(y, oof_comb, fobt_spec):.1%}")
    log()
    log("※ 1コホート134人での交差検証。他の国のデータで検証するまで過大評価の可能性あり")

    # --- 図1: ROC
    fig, ax = plt.subplots(figsize=(6, 6))
    for name, oof in results.items():
        fpr, tpr, _ = roc_curve(y, oof)
        ax.plot(fpr, tpr, label=f"{name} (AUC {roc_auc_score(y, oof):.2f})")
    ax.scatter(1 - fobt_spec, fobt_sens, marker="*", s=200, c="red", zorder=5, label="便潜血検査のみ")
    ax.plot([0, 1], [0, 1], "--", c="gray", lw=0.8)
    ax.set(xlabel="偽陽性率 (1 - 特異度)", ylabel="感度", title="大腸がん判別 ROC曲線（交差検証）")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "roc.png", dpi=150)

    # --- 4. 重要な菌（全データで学習）
    rf = models()["ランダムフォレスト"].fit(X, y)
    imp = pd.Series(rf.feature_importances_, index=X.columns).sort_values(ascending=False).head(20)
    direction = np.sign(X[y == 1].mean() - X[y == 0].mean())[imp.index]
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.barh(imp.index[::-1], imp.values[::-1],
            color=["#c0392b" if d > 0 else "#2980b9" for d in direction[::-1]])
    ax.set(xlabel="重要度", title="判別に効いた菌 上位20（赤: がんで多い / 青: がんで少ない）")
    fig.tight_layout()
    fig.savefig(OUT / "important_species.png", dpi=150)
    log()
    log("[重要な菌 上位10]  (+ がんで多い / - がんで少ない)")
    for sp in imp.index[:10]:
        log(f"  {'+' if direction[sp] > 0 else '-'} {sp}")

    # --- 5. 腺腫のスコア（学習に使っていないデータ）
    adenoma = meta["disease"].isin(["small_adenoma", "large_adenoma"])
    score = pd.Series(np.nan, index=meta.index)
    score[main_mask] = results["ランダムフォレスト"]
    score[adenoma] = rf.predict_proba(X_all[adenoma])[:, 1]
    order = ["n", "small_adenoma", "large_adenoma", "cancer"]
    labels = ["健常", "小さい腺腫", "大きい腺腫", "がん"]
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.boxplot([score[meta["disease"] == d] for d in order], tick_labels=labels)
    for i, d in enumerate(order, 1):
        v = score[meta["disease"] == d]
        ax.scatter(np.random.default_rng(0).normal(i, 0.05, len(v)), v, s=10, alpha=0.5)
    ax.set(ylabel="がんらしさスコア", title="病期ごとの細菌スコア")
    fig.tight_layout()
    fig.savefig(OUT / "score_by_stage.png", dpi=150)
    log()
    log("[病期ごとのスコア中央値]")
    for d, lab in zip(order, labels):
        log(f"  {lab}: {score[meta['disease'] == d].median():.2f}  (n={int((meta['disease'] == d).sum())})")

    (OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"\n結果を保存しました: {OUT}")


if __name__ == "__main__":
    main()
