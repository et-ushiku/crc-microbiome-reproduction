"""
Phase 4-MR3: 日本人データでの確認 (BioBank Japan, Sakaue 2021 Nat Genet, 東アジア人のみの集計)
  結果: 大腸がん GCST90018588 (8,305 症例 / 159,386 対照)、大腸ポリープ GCST90018607 (4,768 / 166,052)
  曝露: BMI (16.4 万人), LDL (7.3 万人), 収縮期血圧 (14.6 万人), CRP (8.3 万人)
  陽性対照: 2 型糖尿病 GCST90018706 (BMI で増える / スタチン標的 HMGCR で少し増える = 確立した副作用)
注意: 曝露と結果が同じ BioBank Japan の参加者 (重複あり)。重複は推定を「観察研究の値」寄りに偏らせ、
      その大きさは操作変数の弱さ (1/F) に比例する → F 値を併記する
A) 生活習慣 MR (距離ベースの間引き ±500kb), B) 薬の標的遺伝子 MR (1000G 日本人 JPT で r2<0.1),
C) ALDH2 rs671 (お酒に弱い型) と大腸がん・ポリープ
使い方: run.bat crc_mr_japan.py
"""
import os, json, time, urllib.request
import numpy as np, pandas as pd
from scipy import stats

DATA = os.path.join(os.environ["USERPROFILE"], "data_crc", "bbj")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
CACHE = os.path.join(os.environ["USERPROFILE"], "data_crc", "ensembl_cache.json")
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

def ensembl(url):
    if url in cache: return cache[url]
    err = None
    for _ in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Content-Type": "application/json"}), timeout=120) as r:
                v = json.load(r)
            cache[url] = v; json.dump(cache, open(CACHE + ".tmp", "w")); os.replace(CACHE + ".tmp", CACHE); time.sleep(0.1); return v
        except Exception as e:
            err = e; time.sleep(3)
    raise err

GENES38 = {"HMGCR": ("5", 75336329, 75364241), "PCSK9": ("1", 55039445, 55064852),
           "NPC1L1": ("7", 44512442, 44541330), "ACE": ("17", 63477058, 63498380),
           "IL6R": ("1", 154405141, 154469450)}
FLANK = 100_000
DRUGS = [("スタチン", "HMGCR", "ldl"), ("PCSK9阻害薬", "PCSK9", "ldl"), ("エゼチミブ", "NPC1L1", "ldl"),
         ("ACE阻害薬(降圧薬)", "ACE", "sbp"), ("IL-6受容体阻害薬", "IL6R", "crp")]
EXPO = {"bmi": "BMI 1SD", "ldl": "LDL 1SD", "sbp": "収縮期血圧 1SD", "crp": "CRP 1SD"}
OUTC = {"crc": "大腸がん", "polyp": "大腸ポリープ", "t2d": "陽性対照: 2型糖尿病"}
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
RS671 = "rs671"

def std(ch):
    """GWAS Catalog harmonised の新旧どちらの列名でも共通の列名にそろえる"""
    if "hm_rsid" in ch:
        ch = ch.drop(columns=[c for c in ("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "rsid") if c in ch])
        ch = ch.rename(columns={"hm_chrom": "chromosome", "hm_pos": "base_pair_location", "hm_effect_allele": "effect_allele",
                                "hm_other_allele": "other_allele", "hm_beta": "beta", "hm_rsid": "rsid"})
    ch = ch.rename(columns={"rsid": "snp", "effect_allele": "ea", "other_allele": "oa", "standard_error": "se", "p_value": "p",
                            "chromosome": "chr", "base_pair_location": "pos"})
    ch["chr"] = ch["chr"].astype(str).str.replace(r"\.0$", "", regex=True)
    ch["pos"] = pd.to_numeric(ch["pos"], errors="coerce")
    return ch[["snp", "chr", "pos", "ea", "oa", "beta", "se", "p"]]

def read(name, keep):
    parts = []
    for ch in pd.read_csv(os.path.join(DATA, f"bbj_{name}.h.tsv.gz"), sep="\t", chunksize=1_000_000, low_memory=False):
        ch = std(ch)
        parts.append(ch[keep(ch)])
    d = pd.concat(parts).dropna(subset=["snp", "beta", "se"])
    d["ea"], d["oa"] = d.ea.astype(str).str.upper(), d.oa.astype(str).str.upper()
    return d

def in_regions(ch, marker):
    m = np.zeros(len(ch), bool)
    for _, g, mk in DRUGS:
        if mk == marker:
            c, s, e = GENES38[g]
            m |= ((ch.chr == c) & ch.pos.between(s - FLANK, e + FLANK)).values
    return m

def dist_clump(d):
    d = d.sort_values("p"); kept = []
    for c, grp in d.groupby("chr"):
        taken = []
        for _, r in grp.iterrows():
            if all(abs(r.pos - t) > 500_000 for t in taken):
                taken.append(r.pos); kept.append(r)
    return pd.DataFrame(kept)

def ld_clump(d, r2=0.1, max_snps=10):
    d = d[d.p < 5e-8].sort_values("p"); kept, removed = [], set()
    for s in d.snp:
        if s in removed or not str(s).startswith("rs"): continue
        try:
            ld = ensembl(f"https://rest.ensembl.org/ld/human/{s}/1000GENOMES:phase_3:JPT?window_size=500;r2={r2};content-type=application/json")
        except Exception:
            continue  # 1000G にない SNP は使わない
        kept.append(s); removed |= {x["variation2"] for x in ld if float(x["r2"]) >= r2}
        if len(kept) >= max_snps: break
    return d[d.snp.isin(kept)]

def snp_filter(d):
    d = d[(d.ea.str.len() == 1) & (d.oa.str.len() == 1)]
    return d[[(a, b) not in PAL for a, b in zip(d.ea, d.oa)]]

# ---------- 曝露の読み込み ----------
inst_poly, inst_drug = {}, {}
for e in EXPO:
    print("曝露:", e)
    d = read(e, lambda ch, e=e: (pd.to_numeric(ch.p, errors="coerce") < 5e-8).values | in_regions(ch, e))
    d = snp_filter(d)
    inst_poly[e] = dist_clump(d[d.p < 5e-8])
    for drug, g, mk in DRUGS:
        if mk == e:
            c, s, en = GENES38[g]
            inst_drug[g] = ld_clump(d[(d.chr == c) & d.pos.between(s - FLANK, en + FLANK)])
            print(f"  {g}: {len(inst_drug[g])} SNP")
    print(f"  全ゲノム: {len(inst_poly[e])} SNP")

want = set(pd.concat(list(inst_poly.values()) + list(inst_drug.values())).snp) | {RS671}
outs = {o: read(o, lambda ch: ch.snp.isin(want).values).drop_duplicates("snp").set_index("snp") for o in OUTC}

def harmonize(d, o):
    d = d.join(outs[o][["ea", "oa", "beta", "se"]].rename(columns={"ea": "ea_y", "oa": "oa_y", "beta": "by", "se": "sey"}), on="snp", how="inner")
    same = (d.ea == d.ea_y) & (d.oa == d.oa_y); flip = (d.ea == d.oa_y) & (d.oa == d.ea_y)
    d = d[same | flip].copy(); d.loc[flip[same | flip].values, "by"] *= -1
    return d

def ivw(bx, by, sy):
    w = 1 / sy**2; b = np.sum(w * bx * by) / np.sum(w * bx**2); se = np.sqrt(1 / np.sum(w * bx**2))
    if len(bx) > 2: se *= np.sqrt(max(1, np.sum(((by - b * bx) / sy) ** 2) / (len(bx) - 1)))
    return b, se

def wmedian(bx, by, sy):
    s = np.sign(bx); bx, by = bx * s, by * s
    r, w = by / bx, (bx / sy) ** 2; o = np.argsort(r)
    cw = np.cumsum(w[o]) / w.sum() - 0.5 * w[o] / w.sum()
    return np.interp(0.5, cw, r[o])

def fmt(b, se):
    return f"OR {np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}–{np.exp(b+1.96*se):.2f}), p={2*stats.norm.sf(abs(b/se)):.2g}"

lines, rows = [], []
def P(s=""): print(s); lines.append(s)
P("=== 日本人 (BioBank Japan) でのメンデルランダム化 ===")
P("\n--- A) 生活習慣・体質 → 病気 (全ゲノムの SNP, IVW / 重み付き中央値) ---")
P("   除外: ALDH2 領域 (rs671 は日本人で飲酒を通じ血圧・BMI・脂質に強く効く=多面的), 結果に直接 p<5e-8 の SNP,")
P("         Steiger 様フィルター (結果の z が曝露の z より大きい SNP = 逆向き・別経路の疑い)")
for e, lab in EXPO.items():
    d0 = inst_poly[e]
    d0 = d0[~((d0.chr == "12") & d0.pos.between(107_500_000, 114_500_000))]
    F = float(np.mean((d0.beta / d0.se) ** 2))
    P(f"■ {lab}: SNP {len(d0)} 個, 平均 F = {F:.0f}")
    for o, olab in OUTC.items():
        d = harmonize(d0, o)
        zy = (d.by / d.sey).abs(); zx = (d.beta / d.se).abs()
        d = d[(2 * stats.norm.sf(zy) > 5e-8) & (zy < zx)]
        if len(d) < 3: continue
        bx, by, sy = d.beta.values, d.by.values, d.sey.values
        s = np.sign(bx); bx, by = bx * s, by * s
        b, se = ivw(bx, by, sy)
        wm = wmedian(bx, by, sy)
        P(f"   {olab:16s} IVW {fmt(b, se)} | 重み付き中央値 OR {np.exp(wm):.2f}  (SNP {len(d)})")
        rows.append(dict(part="A", exposure=lab, outcome=olab, n=len(d), OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se),
                         p=2*stats.norm.sf(abs(b/se)), F=F))

P("\n--- B) 薬の標的遺伝子 → 病気 (目印を 1SD 下げる向き, 1000G 日本人で r2<0.1) ---")
for drug, g, mk in DRUGS:
    d0 = inst_drug[g]
    if len(d0) == 0:
        P(f"■ {drug}（{g}）: p<5e-8 の SNP なし（日本人の {EXPO[mk]} データでは標的の目印が弱い）"); continue
    F = float(np.mean((d0.beta / d0.se) ** 2))
    P(f"■ {drug}（{g}, {EXPO[mk]} 低下あたり）: SNP {len(d0)} 個 ({', '.join(d0.snp)}), 平均 F = {F:.0f}")
    for o, olab in OUTC.items():
        d = harmonize(d0, o)
        if len(d) == 0: P(f"   {olab}: 照合できる SNP なし"); continue
        b, se = ivw(-d.beta.values, d.by.values, d.sey.values)
        P(f"   {olab:16s} {fmt(b, se)}  (SNP {len(d)})")
        rows.append(dict(part="B", exposure=f"{drug}({g})", outcome=olab, n=len(d), OR=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se),
                         p=2*stats.norm.sf(abs(b/se)), F=F))

P("\n--- C) ALDH2 rs671（お酒に弱い型 A アレル）と病気 ---")
P("   rs671 の A を持つ人は飲酒量が大きく減る一方、飲んだときアセトアルデヒドが体にたまる")
for o, olab in OUTC.items():
    if RS671 not in outs[o].index: P(f"   {olab}: rs671 なし"); continue
    r = outs[o].loc[RS671]
    b = r.beta if r.ea == "A" else -r.beta
    P(f"   {olab:16s} A アレル 1 個あたり {fmt(b, r.se)}")
    rows.append(dict(part="C", exposure="ALDH2 rs671 A", outcome=olab, n=1, OR=np.exp(b), lo=np.exp(b-1.96*r.se), hi=np.exp(b+1.96*r.se),
                     p=2*stats.norm.sf(abs(b/r.se)), F=np.nan))

pd.DataFrame(rows).to_csv(os.path.join(OUT, "mr_japan_results.csv"), index=False, encoding="utf-8-sig")
open(os.path.join(OUT, "mr_japan_summary.txt"), "w", encoding="utf-8").write("\n".join(lines))
