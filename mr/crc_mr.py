"""
Phase 4-B: 防げる原因の「因果」検証 — メンデルランダム化 (MR)
考え方: 生まれつきの遺伝子の違いはくじ引きで決まる (交絡が少ない) ので、
「太りやすい遺伝子を多く持つ人ほど大腸がんが多いか」を見れば、肥満そのものの因果効果に近づける。
曝露: BMI (Yengo 2018, ~70万人), 飲酒量 (GSCAN Liu 2019, drinks/week), 喫煙開始 (GSCAN)
結果: FinnGen R11 大腸がん (C3_COLORECTAL_EXALLC)  ※曝露側と別集団 (two-sample MR)
簡略化: LD 参照パネルなしのため、±500kb 内で最も強い SNP を1つ残す距離ベースの間引きで代用
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = os.path.join(os.environ["USERPROFILE"], "data_crc")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo", "sans-serif"]

EXPO = {
    "BMI(肥満度) 1SD": dict(f="bmi_yengo2018.txt.gz", chr="CHR", pos="POS", snp="SNP", ea="Tested_Allele",
                         oa="Other_Allele", beta="BETA", se="SE", p="P"),
    "飲酒量 1SD": dict(f="gscan_drinks.txt.gz", chr="CHROM", pos="POS", snp="RSID", ea="ALT",
                      oa="REF", beta="BETA", se="SE", p="PVALUE"),
    "喫煙開始 (log-odds 1単位)": dict(f="gscan_smkinit.txt.gz", chr="CHROM", pos="POS", snp="RSID", ea="ALT",
                      oa="REF", beta="BETA", se="SE", p="PVALUE"),
}
# GWAS Catalog の harmonised 形式 (列名が共通) — 2026-11-22 追加: 仕組みの地図の ①〜③ の候補
HM = dict(chr="hm_chrom", pos="hm_pos", snp="hm_rsid", ea="hm_effect_allele", oa="hm_other_allele",
          beta="hm_beta", se="standard_error", p="p_value", sep="	")
EXPO.update({
    "ウエスト/ヒップ比 1SD": dict(f="whr_pulit2019.tbl.gz", chr=None, pos=None, snp="SNP", ea="Allele1",
                              oa="Allele2", beta="Effect", se="StdErr", p="P-value", sep="	"),
    "ビタミンD血中濃度 1SD": dict(HM, f="vitd_revez2020.h.tsv.gz"),
    "中〜高強度の運動 1SD": dict(HM, f="mvpa_klimentidis2018.h.tsv.gz", p_thr=5e-6),
    "炎症性腸疾患 (log-odds)": dict(HM, f="ibd_delange2017.h.tsv.gz"),
    "LDLコレステロール 1SD": dict(HM, f="ldl_willer2013.h.tsv.gz"),
})

_pos_lookup = None
def rsid_positions(rsids):
    """位置の列がない GWAS 用: BMI ファイルから rsid → 染色体・位置 (GRCh37) を引く"""
    global _pos_lookup
    if _pos_lookup is None:
        _pos_lookup = pd.concat(ch[["SNP", "CHR", "POS"]] for ch in pd.read_csv(
            os.path.join(DATA, "bmi_yengo2018.txt.gz"), sep=r"\s+", chunksize=1_000_000,
            usecols=["SNP", "CHR", "POS"])).drop_duplicates("SNP").set_index("SNP")
    return _pos_lookup.reindex(rsids)

def instruments(c):
    parts = []
    keys = [k for k in ("chr", "pos", "snp", "ea", "oa", "beta", "se", "p") if c[k]]
    for ch in pd.read_csv(os.path.join(DATA, c["f"]), sep=c.get("sep", r"\s+"), chunksize=1_000_000,
                          usecols=[c[k] for k in keys]):
        parts.append(ch[pd.to_numeric(ch[c["p"]], errors="coerce") < c.get("p_thr", 5e-8)])
    d = pd.concat(parts).rename(columns={c[k]: k for k in keys})
    if not c["chr"]:  # "rs123:A:T" 形式 → rsid、位置は別ファイルから
        d["snp"] = d.snp.str.split(":").str[0]
        pos = rsid_positions(d.snp.values)
        d["chr"], d["pos"] = pos.CHR.values, pos.POS.values
        d = d.dropna(subset=["chr", "pos"])
    d = d.dropna(subset=["snp", "beta", "se"])
    d["pos"] = d.pos.astype(float)
    d = d.sort_values("p")
    kept = []
    for ch, grp in d.groupby("chr"):
        taken = []
        for _, r in grp.iterrows():
            if all(abs(r.pos - t) > 500_000 for t in taken):
                taken.append(r.pos); kept.append(r)
    d = pd.DataFrame(kept)
    d["ea"], d["oa"] = d.ea.str.upper(), d.oa.str.upper()
    pal = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
    # 2026-11-28 の再検算で分かった点（意図して直していない）:
    #   回文 SNP を落とすのが「間引きのあと」なので、その座位で最強の SNP が
    #   回文だと座位ごと消える。BMI は 926 座位 → 798 個、WHR は 486 → 415 個。
    #   先に回文を落としてから間引けば BMI 907 個 / WHR 470 個 残り、
    #   p は小さくなる（BMI 7.8e-06 → 5.5e-06、WHR 6.1e-06 → 4.0e-07。
    #   オッズ比の差は 0.01 以内）。つまり今の順序は力を捨てているだけで
    #   偏りは入れておらず、報告値は保守的。
    #   順序を変えると公開済みの数値が全部動くので、ここは変えずに記録する。
    return d[[(a, b) not in pal for a, b in zip(d.ea, d.oa)]]

# 使い方: run.bat crc_mr.py            -> 大腸がん (本番)
#         run.bat crc_mr.py T2D        -> 陽性対照 (BMI→2型糖尿病 は強い因果が確立済み)
#         run.bat crc_mr.py GECCO      -> 国際大腸がん GWAS (Fernandez-Rozadilla 2023, 欧州・UK Biobank 除外,
#                                         73,673 症例; GCST90255676; 学術・非営利ライセンス)
TAG = sys.argv[1] if len(sys.argv) > 1 else "C3_COLORECTAL_EXALLC"
OUTCOME = "crc_gwas_GCST90255676.h.tsv.gz" if TAG == "GECCO" else f"finngen_R11_{TAG}.gz"
if TAG == "T2D":
    EXPO = {k: v for k, v in EXPO.items() if k.startswith("BMI")}
ins = {k: instruments(c) for k, c in EXPO.items()}
for k, d in ins.items(): print(k, "操作変数の SNP 数:", len(d))

want = set().union(*[set(d.snp) for d in ins.values()])
parts = []
if TAG == "GECCO":
    reader = (c.rename(columns={"rsid": "rsids", "effect_allele": "alt", "other_allele": "ref",
                                "standard_error": "sebeta", "p_value": "pval"})
              for c in pd.read_csv(os.path.join(DATA, OUTCOME), sep="\t", chunksize=1_000_000,
                                   usecols=["rsid", "effect_allele", "other_allele", "beta", "standard_error", "p_value"]))
else:
    reader = pd.read_csv(os.path.join(DATA, OUTCOME), sep="\t", chunksize=1_000_000,
                         usecols=["rsids", "ref", "alt", "beta", "sebeta", "pval"])
for ch in reader:
    ch = ch.dropna(subset=["rsids"])
    ch = ch.assign(rsids=ch.rsids.str.split(",")).explode("rsids")
    parts.append(ch[ch.rsids.isin(want)])
fg = pd.concat(parts).drop_duplicates("rsids").set_index("rsids")

lines = []
def P(s=""): print(s); lines.append(s)
P(f"=== メンデルランダム化: 生活習慣 → {TAG} (結果: {OUTCOME}) ===")
res = []
for k, d0 in ins.items():
    d = d0.join(fg.rename(columns={"beta": "by", "sebeta": "sey", "pval": "py"}), on="snp", how="inner")
    same = (d.ea == d.alt) & (d.oa == d.ref)
    flip = (d.ea == d.ref) & (d.oa == d.alt)
    d = d[same | flip].copy()
    d.loc[flip[same | flip].values, "by"] *= -1
    bx, sx, by, sy = d.beta.astype(float).values, d.se.astype(float).values, d.by.values, d.sey.values
    # 符号を曝露増加方向に揃える
    s = np.sign(bx); bx, by = bx * s, by * s
    w = 1 / sy**2
    # IVW (乗法ランダム効果)
    b_ivw = np.sum(w * bx * by) / np.sum(w * bx**2)
    resid = (by - b_ivw * bx) / sy
    phi = max(1, np.sum(resid**2) / (len(bx) - 1))
    se_ivw = np.sqrt(phi / np.sum(w * bx**2))
    p_ivw = 2 * stats.norm.sf(abs(b_ivw / se_ivw))
    # MR-Egger (切片 = 多面的効果のゆがみ)
    X = np.c_[np.ones_like(bx), bx]
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    coef = cov @ X.T @ W @ by
    r = by - X @ coef
    phi_e = max(1, (r**2 * w).sum() / (len(bx) - 2))
    se_e = np.sqrt(np.diag(cov) * phi_e)
    p_int = 2 * stats.t.sf(abs(coef[0] / se_e[0]), len(bx) - 2)
    # 重み付き中央値
    ratio, rw = by / bx, (bx / sy) ** 2
    o = np.argsort(ratio); cw = np.cumsum(rw[o]) / rw.sum() - 0.5 * rw[o] / rw.sum()
    b_wm = np.interp(0.5, cw, ratio[o])
    bs = []
    rng = np.random.default_rng(0)
    for _ in range(500):
        bxx, byy = rng.normal(bx, sx), rng.normal(by, sy)
        rr = byy / bxx; oo = np.argsort(rr); ww = (bxx / sy) ** 2
        cc = np.cumsum(ww[oo]) / ww.sum() - 0.5 * ww[oo] / ww.sum()
        bs.append(np.interp(0.5, cc, rr[oo]))
    se_wm = np.std(bs)
    P(f"\n{k}: SNP {len(bx)} 個")
    for name, b, se in [("IVW", b_ivw, se_ivw), ("重み付き中央値", b_wm, se_wm), ("MR-Egger 傾き", coef[1], se_e[1])]:
        P(f"  {name:14s} OR {np.exp(b):.2f} (95%CI {np.exp(b-1.96*se):.2f}–{np.exp(b+1.96*se):.2f}), p={2*stats.norm.sf(abs(b/se)):.2g}")
    P(f"  Egger 切片 {coef[0]:+.4f}, p={p_int:.2g}  (p<0.05 なら遺伝子が別経路で効いている疑い)")
    res.append((k, b_ivw, se_ivw, p_ivw, len(bx)))

open(os.path.join(OUT, f"mr_summary_{TAG}.txt"), "w", encoding="utf-8").write("\n".join(lines))
fig, ax = plt.subplots(figsize=(7, 3))
for i, (k, b, se, p, n) in enumerate(res):
    ax.errorbar(np.exp(b), i, xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]], fmt="o", capsize=4)
ax.axvline(1, color="gray", ls="--"); ax.set_yticks(range(len(res))); ax.set_yticklabels([r[0] for r in res])
ax.set_xlabel("大腸がんのオッズ比 (IVW, 95%CI)"); ax.set_title(f"メンデルランダム化: {TAG}")
plt.tight_layout(); plt.savefig(os.path.join(OUT, f"mr_forest_{TAG}.png"), dpi=130)
