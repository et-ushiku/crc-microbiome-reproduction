"""
Phase 4-MR9 日本人版: 食習慣 → 大腸がん・ポリープ (BioBank Japan どうし)
曝露: Matoba 2020 Nat Hum Behav (PMID 31959922) BBJ 食習慣 GWAS 約16万人, GRCh37, JENGER hum0014.v19
  コーヒー GCST009801, 緑茶 GCST009802, 牛乳 GCST009803, チーズ 9805, 納豆 9806, 豆腐 9807, 魚 9808,
  小魚 9809, 野菜 9810, 肉 9811 (いずれも摂取頻度, 単位は元論文の尺度)
結果: BBJ 大腸がん / 大腸ポリープ (Sakaue 2021)
注意: ALDH2 (chr12 108–115Mb; 当初 111–113.5Mb では 110.07Mb・113.52Mb の SNP が残り、豆腐・魚で OR 2 超の偽結果が出た) と ADH1B (chr4 99.5–100.8Mb) 周辺を除く (食習慣の遺伝子の多くは飲酒経由)
     / 結果と p<5e-8 の SNP を除く / |z_y|<|z_x|
     BBJ の対照は他の病気の患者 → 病気と関係する食習慣は偏りうる (4-MR7 参照)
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

PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

def instruments(fn, thr):
    parts = []
    for c in pd.read_csv(os.path.join(DATA, "bbj", fn), sep="\t", chunksize=1_000_000):
        parts.append(c[(c.P < thr) & (c.Rsq > 0.7) & c.A1Frq.between(0.01, 0.99)])
    d = pd.concat(parts)
    d = d[(d.A1.str.len() == 1) & (d.A2.str.len() == 1)]
    d = d[np.array([(a, b) not in PAL for a, b in zip(d.A1, d.A2)], dtype=bool)]
    d = d[~((d.CHR == 12) & d.POS.between(108_000_000, 115_000_000))]  # ALDH2 周辺を除く (日本人は 12q24 の連鎖が長いので広めに 108–115Mb)
    d = d[~((d.CHR == 4) & d.POS.between(99_500_000, 100_800_000))]  # ADH1B 周辺を除く
    d = d.sort_values("P")
    kept = []
    for ch, g in d.groupby("CHR"):
        taken = []
        for _, r in g.iterrows():
            if all(abs(r.POS - t) > 500_000 for t in taken):
                taken.append(r.POS); kept.append(r)
    d = pd.DataFrame(kept)
    rs = []
    for _, r in d.iterrows():
        v = ensembl(f"https://grch37.rest.ensembl.org/overlap/region/human/{int(r.CHR)}:{int(r.POS)}-{int(r.POS)}?feature=variation;content-type=application/json")
        ids = [x["id"] for x in v if x["id"].startswith("rs") and x["start"] == x["end"] == int(r.POS)]
        rs.append(ids[0] if ids else None)
    d["snp"] = rs
    return d.dropna(subset=["snp"]).rename(columns={"A1": "ea", "A2": "oa", "BETA": "beta", "SE": "se", "P": "p"})

def load_outcome(fn, want):
    out = []
    for ch in pd.read_csv(os.path.join(DATA, "bbj", fn), sep="\t", chunksize=1_000_000,
                          usecols=["rsid", "effect_allele", "other_allele", "beta", "standard_error", "p_value"]):
        out.append(ch[ch.rsid.isin(want)])
    return pd.concat(out).drop_duplicates("rsid").set_index("rsid").rename(
        columns={"effect_allele": "alt", "other_allele": "ref", "beta": "by", "standard_error": "sey", "p_value": "py"})

def mr(d):
    bx, sx, by, sy = d.beta.values, d.se.values, d.by.values, d.sey.values
    n = len(bx); w = 1 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx**2)
    phi = max(1, np.sum(((by - b * bx) / sy) ** 2) / (n - 1))
    res = {"IVW": (b, np.sqrt(phi / np.sum(w * bx**2)))}
    ratio, rw = by / bx, (bx / sy) ** 2
    o = np.argsort(ratio); cw = np.cumsum(rw[o]) / rw.sum() - 0.5 * rw[o] / rw.sum()
    rng = np.random.default_rng(0); bs = []
    for _ in range(500):
        bxx, byy = rng.normal(bx, sx), rng.normal(by, sy)
        rr = byy / bxx; oo = np.argsort(rr); ww = (bxx / sy) ** 2
        cc = np.cumsum(ww[oo]) / ww.sum() - 0.5 * ww[oo] / ww.sum()
        bs.append(np.interp(0.5, cc, rr[oo]))
    res["重み付き中央値"] = (np.interp(0.5, cw, ratio[o]), np.std(bs))
    if n >= 3:
        X = np.c_[np.ones(n), bx]; W = np.diag(w)
        cov = np.linalg.inv(X.T @ W @ X); coef = cov @ X.T @ W @ by
        phe = max(1, ((by - X @ coef) ** 2 * w).sum() / (n - 2)); see = np.sqrt(np.diag(cov) * phe)
        res["MR-Egger 傾き"] = (coef[1], see[1]); res["_int_p"] = 2 * stats.t.sf(abs(coef[0] / see[0]), n - 2)
    return res

lines = []
def P(s=""): print(s); lines.append(s)
P("=== 日本人 MR: 食習慣 (摂取頻度 1 単位) → 大腸がん・ポリープ (BBJ) ===")
EXPO = {"コーヒー": "diet_9801.txt", "緑茶": "diet_9802.txt", "牛乳": "diet_9803.txt", "チーズ": "diet_9805.txt",
        "納豆": "diet_9806.txt", "豆腐": "diet_9807.txt", "魚": "diet_9808.txt", "小魚": "diet_9809.txt",
        "野菜": "diet_9810.txt", "肉": "diet_9811.txt", "ヨーグルト": "diet_ygt.txt"}
OUTC = {"大腸がん": "bbj_crc.h.tsv.gz", "大腸ポリープ": "bbj_polyp.h.tsv.gz"}
rows = []
for thr in [5e-8, 5e-6]:
    for ename, efn in EXPO.items():
        ins = instruments(efn, thr)
        if len(ins) < 2:
            P(f"\n[p<{thr:.0e}] {ename}: SNP {len(ins)} 個で省略"); continue
        P(f"\n[p<{thr:.0e}] {ename}: SNP {len(ins)} 個, 平均 F={((ins.beta/ins.se)**2).mean():.0f}")
        for oname, ofn in OUTC.items():
            d = ins.join(load_outcome(ofn, set(ins.snp)), on="snp", how="inner")
            same = (d.ea == d.alt) & (d.oa == d.ref); flip = (d.ea == d.ref) & (d.oa == d.alt)
            d = d[same | flip].copy(); d.loc[flip[same | flip].values, "by"] *= -1
            s = np.sign(d.beta.values); d["beta"] *= s; d["by"] *= s
            d = d[(d.py >= 5e-8) & (np.abs(d.by / d.sey) < np.abs(d.beta / d.se))]
            if len(d) < 2:
                P(f"  {oname}: SNP {len(d)} 個で省略"); continue
            r = mr(d)
            for meth, v in r.items():
                if meth.startswith("_"): continue
                b, se = v; p = 2 * stats.norm.sf(abs(b / se))
                P(f"  {oname:6s} {meth:12s} n={len(d):3d} OR {np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}–{np.exp(b+1.96*se):.2f}) p={p:.2g}")
                rows.append(dict(thr=thr, expo=ename, outcome=oname, method=meth, n=len(d), OR=np.exp(b), p=p))
            if "_int_p" in r: P(f"  {'':6s} Egger 切片 p={r['_int_p']:.2g}")
pd.DataFrame(rows).to_csv(os.path.join(OUT, "diet_japan_results.csv"), index=False, encoding="utf-8-sig")
open(os.path.join(OUT, "diet_japan_summary.txt"), "w", encoding="utf-8").write("\n".join(lines))
