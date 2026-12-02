"""
Phase 4-MR7: 糖尿病・血糖は大腸がんの原因か / 糖尿病の薬・アスピリンは防ぐか — メンデルランダム化
A. 糖尿病・血糖 (多数の SNP):
   2型糖尿病 = FinnGen R11 T2D (log-odds, GRCh38)  → GECCO, BBJ
   HbA1c / 血糖 = Pan-UKB 30750 / 30740 (欧州, 1SD, GRCh37)  → GECCO, FinnGen, BBJ
   日本人: BBJ 2型糖尿病 → BBJ 大腸がん・ポリープ (ALDH2 除外 + 結果関連除外 + Steiger)
B. 糖尿病の薬の標的 (drug-target MR, 目印 = HbA1c を下げる遺伝子の型, 遺伝子 ±100kb, p<5e-8, EUR r2<0.1):
   GLP-1 受容体作動薬 = GLP1R / SU 薬 = KCNJ11・ABCC8 / SGLT2 阻害薬 = SLC5A2 / チアゾリジン = PPARG /
   DPP-4 阻害薬 = DPP4 / メトホルミン (候補標的) = GPD1, PRKAB1
   陽性対照: 同じ SNP で 2型糖尿病 (FinnGen) が減るか
C. アスピリン: 低用量アスピリンは血小板の COX-1 (PTGS1) を止める。GTEx v8 で PTGS1 の働きを下げる型
   (各組織の最強 eQTL) を目印に、Wald 比で「PTGS1 が弱い体質」の大腸がんリスクを見る
   ※ COX-2 (PTGS2) は強い eQTL がなく検討できない
使い方: run.bat crc_diabetes_aspirin_mr.py
"""
import os, json, time, urllib.request
import numpy as np, pandas as pd
from scipy import stats

DATA = os.path.join(os.environ["USERPROFILE"], "data_crc")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
CACHE = os.path.join(DATA, "ensembl_cache.json")
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

def ensembl(url):
    if url in cache: return cache[url]
    for _ in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Content-Type": "application/json"}), timeout=120) as r:
                v = json.load(r)
            cache[url] = v; time.sleep(0.1); return v
        except Exception as e:
            err = e; time.sleep(3)
    raise err

def save_cache(): json.dump(cache, open(CACHE + ".tmp", "w")); os.replace(CACHE + ".tmp", CACHE)

def rsid37(ch, pos):
    v = ensembl(f"https://grch37.rest.ensembl.org/overlap/region/human/{ch}:{int(pos)}-{int(pos)}?feature=variation;content-type=application/json")
    ids = [x["id"] for x in v if x["id"].startswith("rs") and x["start"] == x["end"] == int(pos)]
    return ids[0] if ids else None

def dist_clump(d, chrc="chr", posc="pos", pc="p"):
    d = d.sort_values(pc); kept = []
    for ch, g in d.groupby(chrc):
        taken = []
        for _, r in g.iterrows():
            if all(abs(r[posc] - t) > 500_000 for t in taken):
                taken.append(r[posc]); kept.append(r)
    return pd.DataFrame(kept)

def snv_ok(d):
    d = d[(d.ea.str.len() == 1) & (d.oa.str.len() == 1)]
    return d[np.array([(a, b) not in PAL for a, b in zip(d.ea, d.oa)], dtype=bool)]

def pukb(code, thr):
    d = pd.read_csv(os.path.join(DATA, f"pukb_{code}.EUR.tsv"), sep="\t")
    d = d[["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "neglog10_pval_EUR"]]
    d = d[(d.neglog10_pval_EUR > -np.log10(thr)) & d.af_EUR.between(0.01, 0.99)]
    d = d.rename(columns={"alt": "ea", "ref": "oa", "beta_EUR": "beta", "se_EUR": "se"})
    d["p"] = 10 ** -d.neglog10_pval_EUR
    return snv_ok(d)

def add_rsid(d):
    d = d.copy(); d["snp"] = [rsid37(c, p) for c, p in zip(d.chr, d.pos)]; save_cache()
    return d.dropna(subset=["snp"])

def finngen_t2d(thr=5e-8):
    parts = []
    for c in pd.read_csv(os.path.join(DATA, "finngen_R11_T2D.gz"), sep="\t", chunksize=1_000_000,
                         usecols=["#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"]):
        parts.append(c[(c.pval < thr) & c.af_alt.between(0.01, 0.99)])
    d = pd.concat(parts).rename(columns={"#chrom": "chr", "alt": "ea", "ref": "oa", "rsids": "snp", "pval": "p", "sebeta": "se"})
    d = snv_ok(d.dropna(subset=["snp"]))
    d["snp"] = d.snp.str.split(",").str[0]
    return dist_clump(d)

OUTCOMES = {
    "GECCO": ("crc_gwas_GCST90255676.h.tsv.gz", dict(rsid="snp", effect_allele="alt", other_allele="ref", beta="by", standard_error="sey", p_value="py")),
    "FinnGen": ("finngen_R11_C3_COLORECTAL_EXALLC.gz", dict(rsids="snp", alt="alt", ref="ref", beta="by", sebeta="sey", pval="py")),
    "BBJ": ("bbj/bbj_crc.h.tsv.gz", dict(rsid="snp", effect_allele="alt", other_allele="ref", beta="by", standard_error="sey", p_value="py")),
    "BBJポリープ": ("bbj/bbj_polyp.h.tsv.gz", dict(rsid="snp", effect_allele="alt", other_allele="ref", beta="by", standard_error="sey", p_value="py")),
    "T2D(陽性対照)": ("finngen_R11_T2D.gz", dict(rsids="snp", alt="alt", ref="ref", beta="by", sebeta="sey", pval="py")),
}
def load_outcomes(want):
    res = {}
    for name, (fn, cols) in OUTCOMES.items():
        out = []
        for ch in pd.read_csv(os.path.join(DATA, fn), sep="\t", chunksize=1_000_000, usecols=list(cols)):
            ch = ch.rename(columns=cols).dropna(subset=["snp"])
            ch = ch.assign(snp=ch.snp.astype(str).str.split(",")).explode("snp")
            out.append(ch[ch.snp.isin(want)])
        res[name] = pd.concat(out).drop_duplicates("snp").set_index("snp")
        print("結果を読み込み:", name, len(res[name]))
    return res

def harmonise(ins, out, japan=False):
    d = ins.join(out, on="snp", how="inner")
    d["alt"], d["ref"] = d.alt.astype(str).str.upper(), d.ref.astype(str).str.upper()
    same = (d.ea == d.alt) & (d.oa == d.ref); flip = (d.ea == d.ref) & (d.oa == d.alt)
    d = d[same | flip].copy(); d.loc[flip[same | flip].values, "by"] *= -1
    s = np.sign(d.beta.values); d["beta"] = d.beta * s; d["by"] = d.by * s
    if japan:  # フェーズ4-MR3 の教訓
        d = d[(d.py >= 5e-8) & (np.abs(d.by / d.sey) < np.abs(d.beta / d.se))]
    return d

def ivw(d, sign=1):
    bx, by, sy = sign * d.beta.values, d.by.values, d.sey.values
    w = 1 / sy**2; b = np.sum(w * bx * by) / np.sum(w * bx**2); se = np.sqrt(1 / np.sum(w * bx**2))
    if len(bx) > 2:
        se *= np.sqrt(max(1, np.sum(((by - b * bx) / sy) ** 2) / (len(bx) - 1)))
    return b, se

def wmedian(d):
    bx, sx, by, sy = d.beta.values, d.se.values, d.by.values, d.sey.values
    ratio, rw = by / bx, (bx / sy) ** 2
    o = np.argsort(ratio); cw = np.cumsum(rw[o]) / rw.sum() - 0.5 * rw[o] / rw.sum()
    rng = np.random.default_rng(0); bs = []
    for _ in range(300):
        bxx, byy = rng.normal(bx, sx), rng.normal(by, sy)
        rr = byy / bxx; oo = np.argsort(rr); ww = (bxx / sy) ** 2
        cc = np.cumsum(ww[oo]) / ww.sum() - 0.5 * ww[oo] / ww.sum()
        bs.append(np.interp(0.5, cc, rr[oo]))
    return np.interp(0.5, cw, ratio[o]), np.std(bs)

def egger_p(d):
    bx, by, w = d.beta.values, d.by.values, 1 / d.sey.values**2; n = len(bx)
    X = np.c_[np.ones(n), bx]; W = np.diag(w); cov = np.linalg.inv(X.T @ W @ X); coef = cov @ X.T @ W @ by
    phe = max(1, ((by - X @ coef) ** 2 * w).sum() / (n - 2))
    return 2 * stats.t.sf(abs(coef[0] / np.sqrt(cov[0, 0] * phe)), n - 2)

lines, rows = [], []
def P(s=""): print(s); lines.append(s)
def fmt(b, se): return f"OR {np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}–{np.exp(b+1.96*se):.2f}) p={2*stats.norm.sf(abs(b/se)):.2g}"

# ---------- 曝露の準備 ----------
expo = {}
expo["2型糖尿病 (FinnGen, log-odds)"] = (finngen_t2d(), ["GECCO", "BBJ", "BBJポリープ"])
for code, lab in [("30750", "HbA1c (1SD)"), ("30740", "血糖 (1SD)")]:
    expo[lab] = (add_rsid(dist_clump(pukb(code, 5e-8))), ["GECCO", "FinnGen", "BBJ", "BBJポリープ"])

GENES = {"GLP1R": ("GLP-1受容体作動薬", "6", 39016574, 39055519), "KCNJ11": ("SU薬", "11", 17407406, 17410878),
         "ABCC8": ("SU薬", "11", 17414432, 17498449), "SLC5A2": ("SGLT2阻害薬", "16", 31494323, 31502181),
         "PPARG": ("チアゾリジン薬", "3", 12328867, 12475855), "DPP4": ("DPP-4阻害薬", "2", 162848751, 162931052),
         "GPD1": ("メトホルミン(候補)", "12", 50497602, 50505102), "PRKAB1": ("メトホルミン(候補)", "12", 120105558, 120119435)}
hba = pukb("30750", 5e-8)
target = {}
for g, (drug, ch, s, e) in GENES.items():
    d = hba[(hba.chr.astype(str) == ch) & hba.pos.between(s - 100_000, e + 100_000)].sort_values("p")
    d = add_rsid(d.head(200))
    kept, removed = [], set()
    for snp in d.snp:
        if snp in removed: continue
        try:
            ld = ensembl(f"https://rest.ensembl.org/ld/human/{snp}/1000GENOMES:phase_3:EUR?window_size=500;r2=0.1;content-type=application/json")
        except Exception:
            continue
        kept.append(snp); removed |= {x["variation2"] for x in ld if float(x["r2"]) >= 0.1}
        if len(kept) >= 10: break
    save_cache()
    target[g] = d[d.snp.isin(kept)]

# アスピリン: GTEx PTGS1 eQTL (GRCh38 variantId "chr9_pos_ref_alt_b38", nes は alt 1 本あたり)
gt = json.load(open(os.path.join(DATA, "gtex_ptgs1.json")))["data"]
best = {}
for x in gt:
    t = x["tissueSiteDetailId"]
    if t not in best or x["pValue"] < best[t]["pValue"]: best[t] = x
ptgs = []
for t, x in best.items():
    if x["pValue"] > 1e-6: continue
    _, pos, ref, alt, _ = x["variantId"].split("_")
    se = abs(x["nes"]) / max(stats.norm.isf(x["pValue"] / 2), 1e-9)
    ptgs.append(dict(tissue=t, snp=x["snpId"], ea=alt, oa=ref, beta=x["nes"], se=se, p=x["pValue"]))
ptgs = snv_ok(pd.DataFrame(ptgs))

want = set().union(*[set(v[0].snp) for v in expo.values()], *[set(d.snp) for d in target.values()], set(ptgs.snp))
outs = load_outcomes(want)

# ---------- A ----------
P("=== A. 糖尿病・血糖 → 大腸がん (高いほど OR > 1 なら原因) ===")
for lab, (ins, onames) in expo.items():
    P(f"\n{lab}: SNP {len(ins)} 個, 平均 F={((ins.beta/ins.se)**2).mean():.0f}")
    for o in onames:
        d = harmonise(ins, outs[o], japan=o.startswith("BBJ"))
        if len(d) < 3: P(f"  {o}: SNP {len(d)}"); continue
        b, se = ivw(d); bw, sw = wmedian(d)
        P(f"  {o:10s} n={len(d):3d} IVW {fmt(b, se)} | 重み付き中央値 {fmt(bw, sw)} | Egger 切片 p={egger_p(d):.2g}")
        rows.append(dict(part="A", expo=lab, outcome=o, n=len(d), OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se), p=2*stats.norm.sf(abs(b/se))))

# 日本人どうし: BBJ 2型糖尿病 → BBJ 大腸がん
parts = []
for c in pd.read_csv(os.path.join(DATA, "bbj", "bbj_t2d.h.tsv.gz"), sep="\t", chunksize=1_000_000,
                     usecols=["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "rsid"]):
    parts.append(c[c.p_value < 5e-8])
j = pd.concat(parts).rename(columns={"chromosome": "chr", "base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa",
                                     "standard_error": "se", "p_value": "p", "rsid": "snp"}).dropna(subset=["snp"])
j = j[~((j.chr.astype(str) == "12") & j.pos.between(107_500_000, 114_500_000))]  # ALDH2 (GRCh38)
j = dist_clump(snv_ok(j))
P(f"\n2型糖尿病 (BBJ 日本人, log-odds): SNP {len(j)} 個")
for o, fn in [("BBJ", "bbj/bbj_crc.h.tsv.gz"), ("BBJポリープ", "bbj/bbj_polyp.h.tsv.gz")]:
    out = []
    for ch in pd.read_csv(os.path.join(DATA, fn), sep="\t", chunksize=1_000_000,
                          usecols=["rsid", "effect_allele", "other_allele", "beta", "standard_error", "p_value"]):
        out.append(ch[ch.rsid.isin(set(j.snp))])
    out = pd.concat(out).drop_duplicates("rsid").set_index("rsid").rename(
        columns={"effect_allele": "alt", "other_allele": "ref", "beta": "by", "standard_error": "sey", "p_value": "py"})
    d = harmonise(j, out, japan=True)
    b, se = ivw(d); bw, sw = wmedian(d)
    P(f"  {o:10s} n={len(d):3d} IVW {fmt(b, se)} | 重み付き中央値 {fmt(bw, sw)} | Egger 切片 p={egger_p(d):.2g}")
    rows.append(dict(part="A", expo="2型糖尿病 (BBJ)", outcome=o, n=len(d), OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se), p=2*stats.norm.sf(abs(b/se))))

# ---------- B ----------
P("\n=== B. 糖尿病の薬の標的 (HbA1c 1SD 低下あたり; 薬が効くなら T2D は OR<1) ===")
for g, d0 in target.items():
    drug = GENES[g][0]
    if len(d0) == 0: P(f"\n{drug} [{g}]: p<5e-8 の SNP なし"); continue
    P(f"\n{drug} [{g}]: SNP {len(d0)} 個 ({', '.join(d0.snp)})")
    for o in ["T2D(陽性対照)", "GECCO", "FinnGen", "BBJ"]:
        d = harmonise(d0, outs[o])
        if len(d) == 0: P(f"  {o}: 一致する SNP なし"); continue
        b, se = ivw(d, sign=-1)  # HbA1c を下げる向き
        P(f"  {o:14s} n={len(d)} {fmt(b, se)}")
        rows.append(dict(part="B", expo=f"{drug} [{g}]", outcome=o, n=len(d), OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se), p=2*stats.norm.sf(abs(b/se))))

# ---------- C ----------
P("\n=== C. アスピリンの標的 COX-1 (PTGS1) の働きが 1 単位弱い体質 → 大腸がん (Wald 比) ===")
P("(低用量アスピリンが効くなら OR < 1)")
for snp, g in ptgs.groupby("snp"):
    tissues = ", ".join(g.tissue)
    for o in ["GECCO", "FinnGen", "BBJ"]:
        r = g.iloc[[g.p.values.argmin()]]
        d = harmonise(r, outs[o])
        if len(d) == 0: P(f"  {snp} [{tissues}] {o}: 見つからず"); continue
        b, se = ivw(d, sign=-1)
        P(f"  {snp} [{tissues}] {o:7s} {fmt(b, se)}")
        rows.append(dict(part="C", expo=f"PTGS1 {snp}", outcome=o, n=1, OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se), p=2*stats.norm.sf(abs(b/se))))

pd.DataFrame(rows).to_csv(os.path.join(OUT, "diabetes_aspirin_mr_results.csv"), index=False, encoding="utf-8-sig")
open(os.path.join(OUT, "diabetes_aspirin_mr_summary.txt"), "w", encoding="utf-8").write("\n".join(lines))
