# Gut microbiome detection of colorectal cancer: a reproduction study

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24760625.svg)](https://doi.org/10.5281/zenodo.24760625)

Independent reanalysis of public fecal metagenomic data, checking published results on detecting
colorectal cancer (CRC) from the gut microbiome.

**This work reproduces and checks published findings. It claims no new discovery and no clinical
use. It has not been peer reviewed, and it must not be used for diagnosis or health decisions.**

日本語の概要: 公開データを使い、腸内細菌による大腸がん検出の既報結果を再現・検証した解析です。
新しい発見や臨床利用を主張するものではなく、査読も受けていません。診断や健康上の判断には使用しないでください。
日本語版の全文: [README.md](README.md)

## The most useful thing in this repository

**[`mr-pitfalls-japan.md`](mr-pitfalls-japan.md)** — three ways two-sample Mendelian randomization
goes wrong on Japanese biobank data, each with a worked example on public data and a check a reader
can run on their own analysis. It makes no new exposure-outcome claim; the content is the failure
modes and the checks. They are: (1) the controls in a hospital-based biobank are patients with its
other target diseases, (2) *ALDH2* needs an exclusion window far wider than the gene in East Asian
samples, and (3) the order of instrument filtering and the choice of IVW variant silently change
the answer.

All three come from places where the author's own analysis was in fact wrong.

## Summary of results

| Analysis | Result |
| --- | --- |
| Single French cohort, species model | AUC 0.86 |
| Adding fecal occult blood test (FOBT), thresholds fixed in advance, 2 cohorts | Sensitivity 44% to 63%, specificity 97% to 93% |
| Trained on one cohort, tested on another | Mean AUC 0.68 |
| Leave-one-study-out (9 cohorts, 8 countries, 824 people) | Mean AUC 0.82 |
| Same, after removing sampling-time confounding | Mean AUC 0.80 |
| Stages 0-II / stages III-IV, sensitivity at 90% specificity | 66% (96/145) / 66% (118/178) |
| Adenoma vs control | AUC 0.41-0.64, no reliable detection |

Details are in [`results/`](results/).

## Related reports

A separate re-analysis from the same project asks whether mutations left by colibactin (the
genotoxin of *pks*+ *E. coli*) are more likely to be presented on MHC class I.

Overall presentability does not differ. But **the mutant residue sits at the C-terminal anchor far
less often** (13.7% vs 19.6%, odds ratio 0.649), because colibactin shifts the mutant residue toward
small and polar and away from the bulky hydrophobic residues anchors require. As a consequence,
alleles demanding bulky hydrophobic anchors are disadvantaged, and **the worst affected is
HLA-A\*24:02** (36.5% allele frequency in Japan, at or near the bottom in all three predictors, odds
ratio 0.828 / 0.771 / 0.663). The HLA-B\*40 group alone gains, but its group-level significance is
reached in only one of the three predictors.

The main findings reproduce across three predictors differing in both training data and algorithm
family (MHCflurry 2.3, MixMHCpred 3.0 and BigMHC EL): the anchor-degradation odds ratio comes out as
0.649 / 0.663 / 0.664, agreeing to two decimal places. That Fisher test treats each mutation-by-allele
pair as one observation, however, counting the same mutation 4.4 times on average, so **its p-values
are smaller than the data support**. One observation per mutation gives p = 2.0e-07; an odds ratio
within each allele plus a sign test gives 29 of 39 alleles below 1, p = 0.0017. Direction and effect
size are unchanged.

The main finding was then tested **without calling a predictor at all**. Counting anchor residue
preferences directly in 483,014 eluted peptides that mass spectrometry showed were presented on HLA
(MHCMotifAtlas, 135 alleles), C-terminal anchor degradation points the unfavourable way in 106 of 127
alleles (sign test p = 3.75e-15, median log2 -0.669), in all four robustness conditions. This tally is
per allele, so it does not count the same mutation repeatedly; the 127 alleles are not
independent of each other, though, since all of them are computed from the same composition
difference, so sampling error was measured by bootstrapping the mutations instead.

This predictor-free tally **points the same way when the mutation side is replaced by three other
cohorts** (104 of 127 alleles in SYSUCC, 1,005 Chinese patients; 117 of 127 in DFCI, 619 US
patients; 99 of 127 in CAS Shanghai, 142 Chinese patients). Bootstrapping the mutations puts the
95% interval for the median S entirely below zero in all four cohorts (TCGA -0.82 to -0.51, SYSUCC
-0.71 to -0.40, DFCI -1.13 to -0.44, CAS -0.80 to -0.19). **Ninety-nine of the 127 alleles point
the unfavourable way in all four cohorts** and ten point the favourable way in all four. The
residues colibactin adds (T, V, S, G) and removes (Y, I, Q, L, N, K) are the same across the four
cohorts as well (rank correlation of the composition differences +0.61 to +0.98). The unit that can
be counted independently is the cohort rather than the allele, and all four agree.

The degradation is **not specific to colibactin**, however. Re-running the same test with the
other signatures in those mutation tables, the clock-like SBS5 points the same way in all four
cohorts (-0.40 to -0.46). SBS88 is the most negative signature in every cohort (-0.50, -0.54,
-1.01, -0.72), but its interval overlaps SBS5's in TCGA and SYSUCC - the two best-powered
comparisons - and separates clearly only in DFCI. Most of the anchor degradation therefore also
occurs in the age-related background mutagenesis every tumour carries. The direction is still
signature-dependent, since SBS1 (age-related CpG deamination) runs the opposite way in all four
cohorts (+0.50 to +0.70), so this is not a general consequence of mutating a protein - but
**"immune evasion peculiar to colibactin" is not supported by these data**. Decomposing the contributions, the
residues colibactin **adds** (C, E, G, P, R, S, T, V) contribute negatively in **all 127 alleles**, and
the residues it **removes** contribute positively in **all 127**. Without exception, then, the residues
colibactin creates are unfavourable as an anchor for every allele, and whether a given allele comes out
ahead turns only on whether the residues lost make up the difference. At P2 the
direction reverses (93 of 127 favourable, median +0.354), and that cancellation between the two
anchors is why overall presentability shows no difference. MHCMotifAtlas comes from the same lab as
MixMHCpred, so it is not independent of MixMHCpred; what it contains is measurement rather than
prediction, and it is independent of MHCflurry and BigMHC.

The same report also solves for the target set of a cell-therapy product as a combination rather
than a ranked list. Crossing the mutation profiles of the 528 TCGA tumours with Japanese HLA
genotypes one patient at a time gives the fraction of patients reached by at least one of k targets.
The conclusion is that **the line-up of targets does not need to change for a Japanese population**
(re-optimising for A\*24:02 carriers recovers only +0.4 to +0.6 points) but **the level of reach
does drop**. Because each patient carries six class I alleles, a broadly presented target is picked
up by a carrier's other alleles whatever A\*24:02 does; the gap appears only when the panel includes
**targets that few alleles present** (BRAF V600E is presented by 4 of 39 alleles).

This holds after **adding linkage disequilibrium** using 932 Japanese A-B-C haplotypes from AFND
(ceiling for all 40 targets 63.23% to 63.35%; the top ten targets identical, in the same order).
Individual alleles do move — B\*52:01 shifts by +4.24 points — so the aggregate looks stable because
the individual shifts cancel, not because linkage is irrelevant. As a design statement:
**including BRAF V600E raises overall reach, but the gain accrues to patients who do not carry
A\*24:02.** With strong binders only, requiring just two presenting alleles costs 0.33 points of
reach and halves the disparity, from 15.6 to 8.1 points.

There is still no experimental evidence that T cells actually respond. The work is exploratory and
has no clinical implication.

- Japanese: https://claude.ai/artifact/MM82RvEx3aEqh9AbpkYYGv
- English: https://claude.ai/artifact/2D6dBnce1i1n1ySAkgGKGE

Both documents are currently private and will not open without access. The code for that analysis
is not in this repository.

A further separate analysis asks whether lifestyle and metabolic traits actually cause colorectal
cancer, using **Mendelian randomization** (genetic variants as instrumental variables). Two-sample
IVW on public GWAS gives 63 exposure-to-colorectal-cancer estimates, with GECCO/CORECT/CCFR as the
outcome (73,673 cases / 86,854 controls, the release excluding the UK Biobank).

The strongest findings are the adiposity measures: **odds ratio 1.13 (1.07-1.20) per 1 SD of BMI,
p = 7.8e-06** (798 instruments) and **1.22 (1.12-1.33) per 1 SD of waist-to-hip ratio, p = 6.1e-06**
(415 instruments). Both were re-derived independently from the exposure and outcome GWAS, matching
down to the instrument counts, odds ratios and p-values (1.1340 / 7.798e-06 and 1.2173 / 6.147e-06
at full precision).

Two points found while re-checking have been added to that one-pager. First, **the IVW is the
multiplicative random-effects variant**. Heterogeneity between the per-variant estimates is
substantial (BMI: Q = 1631.7 on 906 degrees of freedom, I<sup>2</sup> = 44.5%; waist-to-hip ratio:
I<sup>2</sup> = 54.3%), so standard errors are inflated by 1.3 to 1.5 times. Plain fixed-effect IVW
would give p = 6.9e-10 for BMI, four orders of magnitude away, so anyone reproducing the work needs
to be told which variant was used. Second, **instrument selection discards a tenth of the loci**:
palindromic variants (A/T, C/G) are removed *after* distance-based pruning, so a locus whose lead
variant is palindromic disappears entirely (BMI 926 to 798, waist-to-hip ratio 486 to 415).
Reversing the order makes the p-values smaller, not larger (5.5e-06 and 4.0e-07, with odds ratios
moving by less than 0.01), so this is lost power rather than bias, and the published estimates are
conservative. Instrument strength is F = 45.2 / 40.3 at the median and 28.4 / 28.8 at the minimum,
with none below 10.

The price of avoiding the confounding of observational studies is that the assumption of no effect
on colorectal cancer through paths other than the exposure cannot be fully verified. The exposures
are also correlated with one another, so the multiple-testing correction is not exact.

- Japanese: https://claude.ai/artifact/M7Az3Dsdh8bBWo8dCkJaDB
- English: https://claude.ai/artifact/8BToDKMmFP7gbnvsNF6LZd

This one is private too, and its code is not in this repository.

## Limitations

- This reanalyses the same public data as the original papers, so it shows computational
  reproducibility, not independent validation.
- These are case-control cohorts, not screening populations. AUC and sensitivity cannot be
  converted to positive predictive value, and reverse causation cannot be excluded.
- Age, BMI, medication and diet were not adjusted for. In the German cohort, CRC status overlaps
  completely with sampling relative to colonoscopy.
- All 40 Japanese CRC cases are recorded as stage III/IV. The Italian and US/Canada cohorts have
  no stage data.
- Thresholds for sensitivity were set on each test cohort's controls.
- Adenoma analyses are underpowered (15-47 adenomas per cohort). They do not show that adenomas
  lack microbial changes.
- No multiple-testing correction was applied.

## Scripts

| Script | Purpose |
| --- | --- |
| `crc_microbiome.py` | Species model and FOBT comparison on the French cohort |
| `crc_cross_cohort.py` | Cross-cohort and leave-one-study-out validation |
| `crc_adenoma.py` | Adenoma detection |
| `crc_checks.py` | Stage analysis and confounding checks |
| `crc_fobt.py` | FOBT combination recheck with thresholds fixed in advance |
| `mr/crc_mr.py` | Mendelian randomization of European exposures on colorectal cancer (note, section 3) |
| `mr/crc_mr_japan.py` | Japanese anthropometric, lipid and blood-pressure exposures with positive controls (note, section 1) |
| `mr/crc_diabetes_aspirin_mr.py` | Glycaemic exposures and drug targets (note, section 1) |
| `mr/crc_coffee_tea_japan.py` | Japanese dietary habits; the *ALDH2* window is a constant here (note, section 2) |
| `mr/crc_drug_mr.py` | Drug-target Mendelian randomization |
| `mr/crc_smoke_japan.py` | Japanese smoking and sleep exposures |

Code comments and output labels are in Japanese.

## Running

Python 3.12 on Windows:

```
setup.bat
run.bat crc_cross_cohort.py
```

On other systems, install `requirements.txt` and run the scripts with Python. Scripts download the
data on first run. Data files are not included in this repository.

## Data sources

- Zeller et al. 2014 species profiles and FOBT results: [SegataLab/metaml](https://github.com/SegataLab/metaml)
- Wirbel et al. 2019 mOTUs2 profiles: [zellerlab/crc_meta](https://github.com/zellerlab/crc_meta)

Please cite the original papers when using these data:

- Zeller G, et al. Potential of fecal microbiota for early-stage detection of colorectal cancer.
  Mol Syst Biol 2014. https://doi.org/10.15252/msb.20145645
- Wirbel J, et al. Meta-analysis of fecal metagenomes reveals global microbial signatures that are
  specific for colorectal cancer. Nat Med 2019. https://doi.org/10.1038/s41591-019-0406-6
- Thomas AM, et al. Metagenomic analysis of colorectal cancer datasets identifies cross-cohort
  microbial diagnostic signatures and a link with choline degradation. Nat Med 2019.
  https://doi.org/10.1038/s41591-019-0405-7

## Contact

For research questions or collaboration, please use the
[contact form](https://docs.google.com/forms/d/e/1FAIpQLSfeIA-LyHiWelTsi6RDYBsgOEu_vGCZlO3AFYfEUyRW7xoJVA/viewform).
It cannot be used for medical advice. Please do not send patient information or personal health
details.

## AI use

AI (Claude) was used to write the analysis code and this document.

## License

The code is released under the [MIT License](LICENSE). The license covers this repository's code
only, not the third-party data it downloads.
