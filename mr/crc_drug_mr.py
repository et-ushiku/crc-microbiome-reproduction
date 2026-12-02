"""
Phase 4-MR2: 既存の薬で大腸がんを予防できるか — 薬の標的遺伝子を使ったメンデルランダム化 (drug-target MR)
考え方: 薬が抑えるたんぱく質の遺伝子の近くに「生まれつき働きが少し弱い型」を持つ人は、
       一生その薬を少量飲んでいるのに近い。その人たちで大腸がんが少ないかを見る。
薬と標的:
  スタチン = HMGCR, PCSK9 阻害薬 = PCSK9, エゼチミブ = NPC1L1  (目印: LDL, GLGC 2021 欧州 132 万人)
  ACE 阻害薬 = ACE (目印: 収縮期血圧, Evangelou 2018 欧州 76 万人)
  トシリズマブ等 IL-6 受容体阻害 = IL6R (目印: CRP, Said 2022 欧州 58 万人)
結果: 大腸がん = 国際 GWAS GCST90255676 (欧州, UK Biobank 除外, 73,673 症例)
陽性対照: 冠動脈疾患 = FinnGen R11 I9_CHD (スタチン・PCSK9 で減ることが確立)
SNP 選び: 遺伝子 ±100kb, p<5e-8, 1000 Genomes 欧州で r2<0.1 になるよう Ensembl LD API で間引く
使い方: run.bat crc_drug_mr.py
"""
import os, json, time, urllib.request
import numpy as np, pandas as pd
from scipy import stats

DATA = os.path.join(os.environ["USERPROFILE"], "data_crc")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
CACHE = os.path.join(DATA, "ensembl_cache.json")
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

def ensembl(url):
    if url in cache: return cache[url]
    for _ in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Content-Type": "application/json"}), timeout=120) as r:
                v = json.load(r)
            cache[url] = v; json.dump(cache, open(CACHE + ".tmp", "w")); os.replace(CACHE + ".tmp", CACHE); time.sleep(0.1); return v
        except Exception as e:
            err = e; time.sleep(3)
    raise err

FLANK = 100_000
# 遺伝子の位置 (Ensembl lookup で取得): GRCh38 / GRCh37
GENES = {"HMGCR": ("5", 75336329, 75364241, 74632154, 74657929),
         "PCSK9": ("1", 55039445, 55064852, 55505221, 55530525),
         "NPC1L1": ("7", 44512442, 44541330, 44552134, 44580914),
         "ACE": ("17", 63477058, 63498380, 61554422, 61599205),
         "IL6R": ("1", 154405141, 154469450, 154377669, 154441926)}
DRUGS = [  # (薬, 標的, 目印, 目印の向き: 薬は目印を下げる)
    ("スタチン", "HMGCR", "LDL"), ("PCSK9阻害薬", "PCSK9", "LDL"), ("エゼチミブ", "NPC1L1", "LDL"),
    ("ACE阻害薬(降圧薬)", "ACE", "SBP"), ("IL-6受容体阻害薬", "IL6R", "CRP")]
UNIT = {"LDL": "LDL 1SD 低下", "SBP": "収縮期血圧 10mmHg 低下", "CRP": "log CRP 1 単位低下"}

def region_rows(fn, chrcol, poscol, chrom, lo, hi, **kw):
    cf = os.path.join(DATA, f"region_{fn.split('.')[0]}_{chrom}_{lo}_{hi}.csv")
    if os.path.exists(cf):  # 2回目以降は抜き出し済みの領域を使う
        return pd.read_csv(cf)
    out = []
    for ch in pd.read_csv(os.path.join(DATA, fn), chunksize=1_000_000, low_memory=False, **kw):
        c = ch[chrcol].astype(str).str.replace(r"\.0$", "", regex=True)
        out.append(ch[(c == chrom) & pd.to_numeric(ch[poscol], errors="coerce").between(lo, hi)])
    d = pd.concat(out)
    d.to_csv(cf, index=False)
    return d

def load_exposure(marker):
    """全標的の領域だけを抜き出して snp, ea, oa, beta, se, p の表を返す"""
    rows = []
    for gene in {g for _, g, m in DRUGS if m == marker}:
        ch, s38, e38, s37, e37 = GENES[gene]
        if marker == "LDL":
            d = region_rows("ldl_glgc2021.h.tsv.gz", "chromosome", "base_pair_location", ch, s38 - FLANK, e38 + FLANK, sep="\t")
            d = d.rename(columns={"rsid": "snp", "effect_allele": "ea", "other_allele": "oa", "standard_error": "se", "p_value": "p"})
        elif marker == "CRP":
            d = region_rows("crp_said2022.h.tsv.gz", "hm_chrom", "hm_pos", ch, s38 - FLANK, e38 + FLANK, sep="\t")
            d = d.drop(columns=["beta", "effect_allele", "other_allele"]).rename(columns={"hm_rsid": "snp", "hm_effect_allele": "ea", "hm_other_allele": "oa",
                                  "hm_beta": "beta", "standard_error": "se", "p_value": "p"})
        else:  # SBP: "chr:pos:SNP" (GRCh37) で rsid がない → Ensembl GRCh37 の変異一覧で rsid を付ける
            parts = []
            for c in pd.read_csv(os.path.join(DATA, "sbp_evangelou2018.txt.gz"), sep=" ", chunksize=1_000_000):
                k = c.MarkerName.str.split(":", expand=True)
                c["chr"], c["pos"] = k[0], pd.to_numeric(k[1], errors="coerce")
                parts.append(c[(c.chr == ch) & c.pos.between(s37 - FLANK, e37 + FLANK)])
            d = pd.concat(parts)
            v = ensembl(f"https://grch37.rest.ensembl.org/overlap/region/human/{ch}:{s37-FLANK}-{e37+FLANK}?feature=variation;content-type=application/json")
            pos2rs = {x["start"]: x["id"] for x in v if x["id"].startswith("rs") and x["start"] == x["end"]}
            d["snp"] = d.pos.map(pos2rs)
            d = d.rename(columns={"Allele1": "ea", "Allele2": "oa", "Effect": "beta", "StdErr": "se", "P": "p"})
            d["beta"] = d.beta / 10  # 10 mmHg 単位にする
            d["se"] = d.se / 10
        d["gene"] = gene
        rows.append(d[["gene", "snp", "ea", "oa", "beta", "se", "p"]])
    d = pd.concat(rows).dropna(subset=["snp"])
    d["ea"], d["oa"] = d.ea.str.upper(), d.oa.str.upper()
    d = d[(d.ea.str.len() == 1) & (d.oa.str.len() == 1)]
    pal = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
    return d[[(a, b) not in pal for a, b in zip(d.ea, d.oa)]]

def clump(d, r2=0.1, max_snps=10):
    d = d[d.p < 5e-8].sort_values("p")
    kept, removed = [], set()
    for s in d.snp:
        if s in removed: continue
        kept.append(s)
        if len(kept) >= max_snps: break
        try:
            ld = ensembl(f"https://rest.ensembl.org/ld/human/{s}/1000GENOMES:phase_3:EUR?window_size=500;r2={r2};content-type=application/json")
            removed |= {x["variation2"] for x in ld if float(x["r2"]) >= r2}
        except Exception:
            # LD が引けない SNP (1000G にない) は安全側で捨てる
            kept.pop()
    return d[d.snp.isin(kept)]

def load_outcome(kind, want):
    if kind == "CRC":
        fn, cols = "crc_gwas_GCST90255676.h.tsv.gz", dict(rsid="snp", effect_allele="alt", other_allele="ref", beta="by", standard_error="sey")
    else:
        fn, cols = "finngen_R11_I9_CHD.gz", dict(rsids="snp", alt="alt", ref="ref", beta="by", sebeta="sey")
    out = []
    for ch in pd.read_csv(os.path.join(DATA, fn), sep="\t", chunksize=1_000_000, usecols=list(cols)):
        ch = ch.rename(columns=cols).dropna(subset=["snp"])
        ch = ch.assign(snp=ch.snp.astype(str).str.split(",")).explode("snp")
        out.append(ch[ch.snp.isin(want)])
    return pd.concat(out).drop_duplicates("snp").set_index("snp")

def ivw(d):
    """薬の向き (目印を下げる) にそろえた IVW。返り値は log OR と SE"""
    bx, by, sy = -d.beta.values, d.by.values, d.sey.values  # 曝露だけ反転 → 目印を下げたときの効果
    w = 1 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx**2)
    se = np.sqrt(1 / np.sum(w * bx**2))
    if len(bx) > 2:
        phi = np.sum(((by - b * bx) / sy) ** 2) / (len(bx) - 1)
        se *= np.sqrt(max(1, phi))
    return b, se

lines = []
def P(s=""): print(s); lines.append(s)

inst = {}
for marker in ["LDL", "SBP", "CRP"]:
    print("目印の読み込み:", marker)
    e = load_exposure(marker)
    for gene in e.gene.unique():
        inst[gene] = clump(e[e.gene == gene])
        print(f"  {gene}: 領域内 {int((e.gene == gene).sum())} SNP → p<5e-8 & r2<0.1 で {len(inst[gene])} 個")
want = set(pd.concat(inst.values()).snp)
outs = {k: load_outcome(k, want) for k in ["CRC", "CHD"]}

P("=== 薬の標的遺伝子 MR: 既存の薬で大腸がんを予防できるか ===")
P("OR < 1 = その薬の効き方を生まれつき持つ人で病気が少ない (予防の方向)\n")
res = []
for drug, gene, marker in DRUGS:
    d0 = inst[gene]
    P(f"■ {drug}（標的 {gene}, {UNIT[marker]} あたり）  SNP {len(d0)} 個: {', '.join(d0.snp)}")
    for kind, label in [("CHD", "陽性対照: 冠動脈疾患 (FinnGen)"), ("CRC", "大腸がん (国際 GWAS)")]:
        d = d0.join(outs[kind], on="snp", how="inner")
        same = (d.ea == d.alt) & (d.oa == d.ref); flip = (d.ea == d.ref) & (d.oa == d.alt)
        d = d[same | flip].copy(); d.loc[(flip[same | flip]).values, "by"] *= -1
        if len(d) == 0:
            P(f"   {label}: 照合できる SNP なし"); continue
        b, se = ivw(d)
        p = 2 * stats.norm.sf(abs(b / se))
        P(f"   {label}: OR {np.exp(b):.2f} (95%CI {np.exp(b-1.96*se):.2f}–{np.exp(b+1.96*se):.2f}), p={p:.2g}, SNP {len(d)}")
        res.append(dict(drug=drug, gene=gene, outcome=kind, n_snp=len(d), OR=np.exp(b),
                        lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se), p=p))
    P()
pd.DataFrame(res).to_csv(os.path.join(OUT, "drug_mr_results.csv"), index=False, encoding="utf-8-sig")
pd.concat(inst.values()).to_csv(os.path.join(OUT, "drug_mr_instruments.csv"), index=False, encoding="utf-8-sig")
open(os.path.join(OUT, "drug_mr_summary.txt"), "w", encoding="utf-8").write("\n".join(lines))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo", "sans-serif"]
r = pd.DataFrame(res)
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
for ax, (kind, title) in zip(axes, [("CRC", "大腸がん"), ("CHD", "陽性対照: 冠動脈疾患")]):
    s = r[r.outcome == kind].reset_index(drop=True)
    for i, x in s.iterrows():
        ax.errorbar(x.OR, i, xerr=[[x.OR - x.lo], [x.hi - x.OR]], fmt="o", capsize=4)
    ax.axvline(1, color="gray", ls="--"); ax.set_xscale("log"); ax.set_title(title); ax.set_xlabel("オッズ比 (95%CI)")
    ax.set_yticks(range(len(s))); ax.set_yticklabels([f"{a} ({g})" for a, g in zip(s.drug, s.gene)])
plt.tight_layout(); plt.savefig(os.path.join(OUT, "drug_mr_forest.png"), dpi=130)
