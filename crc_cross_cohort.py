"""
大腸がん × 腸内細菌 国をまたいだ検証（フェーズ1-2）

データ: Wirbel et al. 2019 (Nat Med) / Thomas et al. 2019 (Nat Med) の
        9コホート・8か国 (仏・墺・中・独・伊・日・米・加)、mOTUs2 種プロファイル
        出典: https://github.com/zellerlab/crc_meta (データは Zenodo)

やること:
  1. 国 × 国 マトリクス: あるコホートで学習 → 別のコホートで AUC を測る
     (対角 = 同じコホート内の交差検証 = 「インサンプル」に相当)
  2. Leave-One-Study-Out (LOSO): 1コホートを除いた全部で学習 → 除いたコホートで試す
  3. どの国でも共通して効く菌（グローバルマーカー）の確認

実行: .venv\\Scripts\\python.exe crc_cross_cohort.py
"""
from pathlib import Path
import csv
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
from sklearn.metrics import roc_auc_score

plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo", "MS Gothic", "sans-serif"]

BASE = Path(__file__).parent
ZENODO = "https://zenodo.org/api/files/fe65c9e1-6449-48a3-b001-6c394902a512/"
DATA_DIR = BASE / "data" / "wirbel"
META_FILE = "meta_all.tsv"
FEAT_FILE = "species_profiles_g2_l75_motus2.0.0.tsv"
OUT = BASE / "results" / "cross_cohort"

STUDY_LABEL = {
    "FR-CRC": "フランス", "AT-CRC": "オーストリア", "CN-CRC": "中国",
    "DE-CRC": "ドイツ", "US-CRC": "アメリカ", "US-CRC-2": "アメリカ/カナダ",
    "IT-CRC": "イタリア", "IT-CRC-2": "イタリア2", "JP-CRC": "日本",
}
AB_CUTOFF = 1e-3           # Wirbel らと同じ: 3コホート以上で最大相対存在量が 0.1% 以上の菌を残す
MIN_STUDIES = 3
SEED = 42


# ---------------------------------------------------------------- データ読み込み
def load_data(groups=("CRC", "CTR")):
    """groups: 読み込むグループ。CRC=がん, CTR=健常, ADA=腺腫, NAA=小さい腺腫(フランスのみ)"""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    for fn in (META_FILE, FEAT_FILE):
        if not (DATA_DIR / fn).exists():
            print(f"{fn} をダウンロード中...")
            urllib.request.urlretrieve(ZENODO + fn, DATA_DIR / fn)

    meta = pd.read_csv(DATA_DIR / META_FILE, sep="\t")
    meta = meta[meta["Study"].isin(STUDY_LABEL) & meta["Group"].isin(groups)]
    meta = meta.set_index("Sample_ID")

    counts = pd.read_csv(DATA_DIR / FEAT_FILE, sep="\t", index_col=0, quoting=csv.QUOTE_NONE)
    counts = counts[meta.index]
    rel = (counts / counts.sum()).T          # サンプル × 菌 の相対存在量
    rel = rel.drop(columns="-1", errors="ignore")  # 未分類リードは除く

    max_by_study = rel.groupby(meta["Study"]).max()
    keep = (max_by_study >= AB_CUTOFF).sum() >= MIN_STUDIES
    rel = rel.loc[:, keep]
    return rel, meta


# ---------------------------------------------------------------- モデル
def models():
    log10 = FunctionTransformer(lambda a: np.log10(a + 1e-5))
    return {
        "ランダムフォレスト": RandomForestClassifier(
            n_estimators=500, max_features="sqrt", min_samples_leaf=2,
            class_weight="balanced", random_state=SEED, n_jobs=-1),
        "L1ロジスティック回帰": make_pipeline(
            log10, StandardScaler(),
            LogisticRegression(l1_ratio=1.0, solver="liblinear", C=0.1,
                               class_weight="balanced", max_iter=5000)),
    }


def within_study_auc(model, X, y, n_repeats=5):
    """同じコホート内の繰り返し5分割CV（= インサンプル寄りの評価）"""
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=n_repeats, random_state=SEED)
    aucs = []
    for tr, te in cv.split(X, y):
        model.fit(X.iloc[tr], y.iloc[tr])
        aucs.append(roc_auc_score(y.iloc[te], model.predict_proba(X.iloc[te])[:, 1]))
    return float(np.mean(aucs))


def fit_auc(model, X_tr, y_tr, X_te, y_te):
    model.fit(X_tr, y_tr)
    return roc_auc_score(y_te, model.predict_proba(X_te)[:, 1])


# ---------------------------------------------------------------- メイン
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    X, meta = load_data()
    y, study = (meta["Group"] == "CRC").astype(int), meta["Study"]
    studies = list(STUDY_LABEL)
    labels = [STUDY_LABEL[s] for s in studies]

    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    log(f"サンプル数: {len(X)} (がん {y.sum()} / 健常 {(y == 0).sum()})  菌種数: {X.shape[1]}")
    log(pd.crosstab(study.map(STUDY_LABEL), y.map({1: "がん", 0: "健常"})).to_string())
    log()

    # --- 1. 国 × 国 マトリクス（ランダムフォレスト）
    print("国×国マトリクスを計算中...")
    model = models()["ランダムフォレスト"]
    mat = pd.DataFrame(np.nan, index=labels, columns=labels)
    for s_tr, l_tr in zip(studies, labels):
        tr = study == s_tr
        mat.loc[l_tr, l_tr] = within_study_auc(model, X[tr], y[tr])
        model.fit(X[tr], y[tr])
        for s_te, l_te in zip(studies, labels):
            if s_te != s_tr:
                te = study == s_te
                mat.loc[l_tr, l_te] = roc_auc_score(y[te], model.predict_proba(X[te])[:, 1])

    off_diag = mat.values[~np.eye(len(studies), dtype=bool)]
    log("[国×国 ランダムフォレスト]")
    log(f"  同じコホート内 (対角) 平均 AUC: {np.diag(mat.values).mean():.3f}")
    log(f"  別のコホートで試験 平均 AUC:     {off_diag.mean():.3f}")
    log()

    fig, ax = plt.subplots(figsize=(8.5, 7))
    im = ax.imshow(mat.values, cmap="RdYlBu_r", vmin=0.5, vmax=1.0)
    for i in range(len(studies)):
        for j in range(len(studies)):
            ax.text(j, i, f"{mat.values[i, j]:.2f}", ha="center", va="center", fontsize=8,
                    fontweight="bold" if i == j else "normal")
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
    ax.set_yticks(range(len(labels)), labels)
    ax.set(xlabel="試験したコホート", ylabel="学習したコホート",
           title="国をまたいだ AUC（対角 = 同じコホート内の交差検証）")
    fig.colorbar(im, ax=ax, label="AUC")
    fig.tight_layout()
    fig.savefig(OUT / "study_by_study_auc.png", dpi=150)

    # --- 2. LOSO
    print("LOSO を計算中...")
    loso = pd.DataFrame(index=labels, columns=list(models()), dtype=float)
    for name, m in models().items():
        for s, l in zip(studies, labels):
            te = study == s
            loso.loc[l, name] = fit_auc(m, X[~te], y[~te], X[te], y[te])
    loso["単一コホート学習の平均"] = [mat.loc[[k for k in labels if k != l], l].mean() for l in labels]

    log("[LOSO: そのコホート以外の全部で学習 → そのコホートで試験]")
    log(loso.round(3).to_string())
    log(f"  平均: " + "  ".join(f"{c} {loso[c].mean():.3f}" for c in loso.columns))
    log()

    fig, ax = plt.subplots(figsize=(9, 5))
    w = 0.27
    xs = np.arange(len(labels))
    for k, c in enumerate(loso.columns):
        ax.bar(xs + (k - 1) * w, loso[c], w, label=c)
    ax.axhline(0.5, c="gray", ls="--", lw=0.8)
    ax.set_xticks(xs, labels, rotation=45, ha="right")
    ax.set(ylim=(0.4, 1.0), ylabel="AUC", title="除外したコホートでの AUC（LOSO）")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "loso_auc.png", dpi=150)

    # --- 3. 国をまたいで共通する菌: 菌1種ごとの AUC をコホート別に計算
    single = pd.DataFrame({
        l: X[study == s].apply(lambda col: roc_auc_score(y[study == s], col))
        for s, l in zip(studies, labels)
    })
    top = single.mean(axis=1).sort_values(ascending=False).head(20)
    top_tbl = single.loc[top.index]
    top_tbl.index = [i.split(" [")[0] for i in top_tbl.index]
    n_consistent = (single.loc[top.index] > 0.5).sum(axis=1).values

    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(top_tbl.values, cmap="RdBu_r", vmin=0.2, vmax=0.8, aspect="auto")
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
    ax.set_yticks(range(len(top_tbl)), [f"{n} ({c}/{len(labels)})" for n, c in zip(top_tbl.index, n_consistent)],
                  fontsize=8)
    ax.set(title="がんで多い菌 上位20：コホート別の単独 AUC\n（括弧内 = がんで多かったコホート数）")
    fig.colorbar(im, ax=ax, label="AUC（0.5より大 = がんで多い）")
    fig.tight_layout()
    fig.savefig(OUT / "global_markers.png", dpi=150)

    log("[国をまたいで がんで多い菌 上位10]  (平均単独AUC / がんで多かったコホート数)")
    for name, auc, c in zip(top_tbl.index[:10], top.values[:10], n_consistent[:10]):
        log(f"  {name}: {auc:.3f}  ({c}/{len(labels)})")

    (OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    mat.round(3).to_csv(OUT / "study_by_study_auc.csv", encoding="utf-8-sig")
    loso.round(3).to_csv(OUT / "loso_auc.csv", encoding="utf-8-sig")
    print(f"\n結果を保存しました: {OUT}")


if __name__ == "__main__":
    main()
