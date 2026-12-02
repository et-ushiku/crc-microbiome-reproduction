# Pitfalls in two-sample Mendelian randomization with Japanese biobank data

et-ushiku — independent researcher, no institutional affiliation.
Correspondence through this repository's issue tracker.

## Summary

Two-sample Mendelian randomization is easy to run on East Asian summary statistics and easy to get wrong in ways that produce confident, significant, publishable-looking numbers. This note records three failure modes met while running 63 exposure-to-colorectal-cancer analyses on public data, each with a worked numeric example and a check that a reader can run on their own analysis.

1. **A hospital-based biobank's controls are patients with its other target diseases.** Type 2 diabetes liability appears *protective* against colorectal cancer in BioBank Japan (OR 0.88, p = 2.9 × 10⁻¹⁰), and the inversion follows the outcome dataset rather than the exposure dataset. For systolic blood pressure, the positive control inverts too (SBP → T2D, OR 0.69), which disqualifies the SBP → colorectal cancer estimate from the same analysis (OR 0.64, p = 6.2 × 10⁻⁴). Other positive controls in the same biobank behave correctly, so this is exposure-specific and cannot be handled by a blanket caveat.
2. **ALDH2 needs a much wider exclusion window in East Asians than the locus itself.** Excluding chr12:111.0–113.5 Mb (GRCh37) leaves linkage-disequilibrium proxies of rs671 in the instrument set and manufactures diet effects: fish intake → colorectal polyp, IVW OR 1.77 (p = 0.011), and tofu → polyp, MR-Egger slope 13.98 (p = 0.0020). Widening the window to chr12:108–115 Mb removes the same estimates entirely (1.07, p = 0.70; 4.04, p = 0.13).
3. **The order of instrument filtering, and which IVW was used, silently change the answer.** Removing palindromic variants *after* distance-based pruning deletes whole loci whose lead variant happens to be palindromic — 121 of 926 loci for BMI, of which 110 would have survived had the two steps run in the other order. And multiplicative random-effects IVW versus fixed-effect IVW moved one p-value from 7.8 × 10⁻⁶ to 1.4 × 10⁻⁹ on identical data. Neither is wrong; neither is usually reported.

None of the exposure-outcome results here are new. The intended contribution is the failure modes and the checks.

## Data and definitions

All data are publicly downloadable summary statistics. No individual-level data were used and no ethics approval was required.

| Role | Source |
| --- | --- |
| Japanese outcomes and exposures | BioBank Japan: Sakaue et al. 2021 (220 traits), Matoba et al. 2019 (smoking), Matoba et al. 2020 (dietary habits), via the GWAS Catalog and JENGER |
| European outcome | GECCO/CORECT/CCFR colorectal cancer, Fernandez-Rozadilla et al. 2023, GCST90255676 (European only, excluding the UK Biobank; 73,673 cases and 86,854 controls) |
| European exposures | GIANT BMI (Yengo et al. 2018), waist-to-hip ratio (Pulit et al. 2019), Pan-UK Biobank continuous traits |
| Replication outcome | FinnGen R11 |

**Instrument selection.** Variants at p < 5 × 10⁻⁸ (a secondary threshold of 5 × 10⁻⁶ is reported separately and labelled as such), pruned by distance at ±500 kb within each chromosome taking the lowest p-value first, with palindromic variants (A/T, C/G) removed. No linkage-disequilibrium reference panel was used; distance pruning stands in for clumping, which is a limitation stated in full below.

**Estimator.** Inverse-variance weighted with multiplicative random effects: the standard error is multiplied by √φ with φ = max(1, Q/(n − 1)), where Q is Cochran's statistic over the per-variant ratio estimates. MR-Egger and the weighted median are reported alongside. Instrument strength is reported as F = β²/SE² from the exposure GWAS.

**Japanese analyses additionally exclude**, before pruning, chr12:108–115 Mb (GRCh37; 107.5–114.5 Mb on GRCh38) around *ALDH2*, chr4:99.5–100.8 Mb around *ADH1B*, and any variant directly associated with the outcome at p < 5 × 10⁻⁸. The reason for the first of these is the subject of the second section below.

## 1. The controls in a hospital-based biobank are patients

BioBank Japan recruited participants through collaborating hospitals around a set of target diseases. For any one of those diseases, the control group is therefore made up largely of people who have one of the *other* target diseases. If an exposure raises the risk of several of them, cases and controls are both enriched for it, and the estimate is pulled toward — or past — the null.

The clearest instance here is type 2 diabetes liability as an exposure for colorectal cancer.

| Exposure → outcome | Instruments | OR (95% CI) | p |
| --- | --- | --- | --- |
| T2D (BBJ) → colorectal cancer (BBJ) | 106 | 0.878 (0.843–0.914) | 2.9 × 10⁻¹⁰ |
| T2D (BBJ) → colorectal polyp (BBJ) | 106 | 0.894 (0.851–0.939) | 8.6 × 10⁻⁶ |
| T2D (FinnGen) → colorectal cancer (BBJ) | 177 | 0.889 (0.842–0.939) | 2.2 × 10⁻⁵ |
| HbA1c (BBJ) → colorectal polyp (BBJ) | 417 | 0.892 (0.813–0.980) | 0.017 |

A genetically higher liability to diabetes protecting against colorectal cancer, at p = 3 × 10⁻¹⁰, is not a credible biological result; the European analyses of the same exposure are null. The informative detail is the third row: **replacing the exposure GWAS with a European one leaves the inversion in place.** What the two inverted estimates share is the outcome dataset, not the exposure dataset.

### The check: a positive control whose direction you already know

The practical defence is to run, in the same dataset and with the same pipeline, an exposure-outcome pair whose direction is not in doubt, and to treat a wrong sign as disqualifying for that exposure. In this analysis two positive controls behaved correctly and one did not.

| Positive control (all in BBJ) | OR (95% CI) | p | Verdict |
| --- | --- | --- | --- |
| BMI → type 2 diabetes | 1.779 (1.436–2.203) | 1.3 × 10⁻⁷ | correct direction |
| *HMGCR* (statin proxy) → type 2 diabetes | 2.419 (2.001–2.923) | 6.4 × 10⁻²⁰ | correct direction |
| Systolic blood pressure → type 2 diabetes | 0.685 (0.570–0.824) | 5.8 × 10⁻⁵ | **inverted** |

Because the blood-pressure positive control inverts, the blood-pressure estimate for the disease of interest from the same run — SBP → colorectal cancer, OR 0.637 (0.492–0.825), p = 6.2 × 10⁻⁴ — cannot be interpreted, however significant it looks. Reported without its positive control, it would read as a protective effect of hypertension.

That BMI and *HMGCR* pass while SBP fails is the part worth emphasising: **the problem is exposure-specific, so it cannot be dealt with by a general caveat in a discussion section.** It has to be tested per exposure.

### What is demonstrated and what is not

Demonstrated: several estimates in this biobank invert; the inversion tracks the outcome dataset; and a positive control detects it for the exposure where it occurs.

Not demonstrated: that the control composition is the cause. That explanation fits the recruitment design and fits which exposures fail, but this note contains no test of it. An equally untested alternative is differential ascertainment of the outcome itself — people already under hospital care are screened more, so a colorectal cancer or polyp diagnosis is more likely to be recorded in exactly the participants most likely to carry metabolic risk. Separating the two would need the recruitment metadata, which is not in the summary statistics.

## 2. *ALDH2* needs a window far wider than the gene

rs671 (*ALDH2* Glu504Lys) is common in Japan, absent in Europe, and reduces alcohol consumption sharply in carriers. Two properties make it dangerous for any MR analysis in an East Asian sample. Linkage disequilibrium around 12q24 is long-range, so variants megabases away still carry the rs671 signal; and because alcohol affects so much, rs671 is associated with blood pressure, BMI, lipids, dietary habits and several cancers at once. A variant that survives pruning while still tagging rs671 is therefore a near-perfect pleiotropic instrument: strong, and wrong.

It is also directly associated with the outcome used here. In this dataset the rs671 A allele gives OR 0.867 (0.835–0.900), p = 8.8 × 10⁻¹⁴ for colorectal cancer and OR 0.789 (0.752–0.829), p = 2.3 × 10⁻²¹ for colorectal polyp. Any leakage of that signal into an instrument set imports an effect of this size.

### What leaks, and what it produces

The first version of this analysis excluded chr12:111.0–113.5 Mb, which contains the gene comfortably. Variants at roughly 109.5, 110.07, 110.57 and 113.52 Mb survived. Re-running the Japanese dietary analysis with that narrow window, against the identical pipeline with the window widened to chr12:108–115 Mb, gives the following (instruments at p < 5 × 10⁻⁶; the diet GWAS have too few genome-wide significant variants to analyse at 5 × 10⁻⁸):

| Exposure → outcome | Estimator | Narrow window (111.0–113.5 Mb) | Wide window (108–115 Mb) |
| --- | --- | --- | --- |
| Fish → colorectal polyp | IVW | **OR 1.769, p = 0.011** (14 instruments) | OR 1.070, p = 0.70 (11) |
| Tofu → colorectal polyp | MR-Egger slope | **OR 13.98, p = 0.0020** (12) | OR 4.04, p = 0.13 (9) |
| Tofu → colorectal polyp | weighted median | **OR 1.789, p = 0.024** (12) | OR 1.107, p = 0.68 (9) |
| Natto → colorectal polyp | IVW | OR 1.731, p = 0.060 (8) | OR 1.047, p = 0.81 (6) |
| Fish → colorectal cancer | MR-Egger slope | **OR 2.323, p = 0.038** (14) | OR 1.404, p = 0.50 (11) |

With the narrow window, this analysis would have reported that fish intake raises the risk of colorectal polyps, at a conventional significance level, in a Japanese population. It does not. The whole effect is rs671 arriving through linkage disequilibrium, and the extra instruments in each row — 14 against 11, 12 against 9, 8 against 6 — are the leak itself.

A note on provenance: the values in the table were regenerated for this write-up by re-running the current code with only the window changed, so they are reproducible from the released code. The analysis log from the time the error was found recorded the same failure with different numbers (coffee OR 0.87, tofu 2.40, fish 2.31), because the pipeline has since been corrected in other respects as well. The log values are not reproducible from the current code and are not used here.

### The check

Exclude chr12:108–115 Mb (GRCh37) or 107.5–114.5 Mb (GRCh38) before pruning, not after, and exclude *ADH1B* (chr4:99.5–100.8 Mb) on the same reasoning. Then confirm the exclusion worked rather than assuming it: for each surviving instrument, look up its association with alcohol consumption in the same population, and look up its association with the outcome. If an instrument for a diet or anthropometric trait is also strongly associated with drinking, it is an rs671 proxy whatever its distance from the gene. A window is a convenience; the test is the association.

## 3. Two choices that are never reported, and both move the answer

Neither of these is specific to Japanese data. Both were found by re-deriving the author's own published figures from the raw summary statistics rather than from the saved intermediate files.

### The order of instrument filtering discards loci

The pipeline pruned by distance first and removed palindromic variants afterwards. Those two steps do not commute. When the lead variant at a locus is palindromic, pruning keeps it, the palindromic filter then deletes it, and **the locus disappears instead of falling back to its next-best variant.**

| Exposure | Variants at p < 5 × 10⁻⁸ | Loci after pruning | Loci deleted by the palindromic filter | Instruments analysed | Of the deleted loci, recoverable under the reversed order |
| --- | --- | --- | --- | --- | --- |
| BMI | 41,103 | 926 | 121 | 798 | 110 (907 analysed) |
| Waist-to-hip ratio | 16,342 | 486 | 65 | 415 | 56 (470 analysed) |

Reading the BMI row: pruning leaves 926 loci, the palindromic filter deletes 121 of them leaving 805, and 798 of those 805 are present in the outcome GWAS and enter the analysis. Of the 121 deleted loci, 110 held a non-palindromic variant that the reversed order would have kept; the remaining 11 were palindromic throughout and are lost either way (for waist-to-hip ratio, 56 of 65). Reversing the order makes the p-values smaller, not larger: BMI → colorectal cancer moves from p = 7.8 × 10⁻⁶ to 5.5 × 10⁻⁶ and waist-to-hip ratio from 6.1 × 10⁻⁶ to 4.0 × 10⁻⁷, with the odds ratio moving by 0.007 for BMI and 0.013 for waist-to-hip ratio. The dropout depends on allele coding, which is unrelated to the exposure-outcome relationship, so this costs power without introducing bias, and estimates reported under the first order are conservative. That is a benign conclusion — but it is a conclusion, and it is only available to a reader who is told the order.

### Which IVW

Multiplicative random-effects IVW inflates the standard error by √φ with φ = max(1, Q/(n − 1)). With substantial heterogeneity the two variants are not close. In the instrument set actually reported for BMI → colorectal cancer (798 variants), Q = 1465.2 on 797 degrees of freedom (p = 4.5 × 10⁻⁴²), I² = 45.6%, φ = 1.84 and the standard error is inflated 1.36-fold; for waist-to-hip ratio (415 variants) Q = 900.6 on 414 degrees of freedom, I² = 54.0%, φ = 2.18 and the inflation is 1.47-fold. These figures belong to a specific instrument set: computed instead on the reversed-order sets of the previous subsection they come out as I² = 44.3% and 54.3%, which is close enough to be quoted by mistake and far enough to make a comparison incoherent if the two halves of it come from different sets.

| Estimator | BMI → colorectal cancer (798 instruments) | Waist-to-hip ratio → colorectal cancer (415) |
| --- | --- | --- |
| Multiplicative random effects | OR 1.134 (1.073–1.198), p = 7.8 × 10⁻⁶ | OR 1.217 (1.118–1.326), p = 6.1 × 10⁻⁶ |
| Fixed effect | same OR, p = 1.4 × 10⁻⁹ | same OR, p = 2.6 × 10⁻¹¹ |

Nearly four orders of magnitude for BMI and more than five for waist-to-hip ratio, on identical data. A reader who reproduces the analysis with the other variant will conclude that something is broken. "IVW" on its own does not identify the estimator, and with I² near 50% it is not a detail.

### The check

State the filtering steps in the order they run, the estimator including the heterogeneity treatment, Q and I², and the instrument-strength distribution rather than only its mean. For the two analyses above, F has a median of 45.2 (minimum 28.4) and 40.3 (minimum 28.8), with no instrument below 10; a table of F values was blank in the first version of the author's own results and had to be reconstructed.

## A checklist

Each item names the failure it catches rather than a principle, because all three failures above passed every principle the author believed they were following.

1. **Run a positive control for every exposure, in the dataset you are using, and report it next to the result.** Catches: a dataset whose control group makes that particular exposure uninterpretable. A pair whose direction is settled in the literature is enough; a wrong sign disqualifies that exposure in that dataset rather than calling for a caveat.
2. **In East Asian samples, exclude chr12:108–115 Mb (GRCh37) and chr4:99.5–100.8 Mb before pruning, then verify each surviving instrument against alcohol consumption in the same population.** Catches: rs671 reaching the instrument set by long-range linkage disequilibrium and manufacturing diet, blood-pressure and lipid effects.
3. **Exclude variants directly associated with the outcome, and say at what threshold.** Catches: an instrument that is an outcome variant wearing an exposure's label.
4. **Write down the filtering steps in the order the code runs them, then test whether a different order changes the instrument count.** Catches: whole loci deleted by a filter that was only meant to delete variants.
5. **Name the estimator, not the family. Report Q, I², and what was done about heterogeneity.** Catches: a reproducer getting a p-value four orders of magnitude from yours and concluding one of you is wrong.
6. **Report the distribution of F, not its mean, and the minimum.** Catches: weak-instrument bias hiding behind a healthy average.
7. **Re-derive your headline numbers from the raw summary statistics, not from your own saved intermediate files.** Catches: everything above. Each of the three failure modes in this note was found this way and none was found by re-reading the code.

The last item is the one that generalises. A pipeline that runs without error, agrees with its own saved outputs, and reproduces its own figures can still be wrong in all three of the ways described here, because none of them produces an error, a missing value, or a disagreement with anything the pipeline itself wrote down.

## What this note is not

- **No new data and no new exposure-outcome claim.** Every dataset is public and every substantive result that survives the checks above is already in the literature: adiposity raises colorectal cancer risk, alcohol does so in East Asians through *ALDH2*. Nothing here should be cited as evidence for or against an exposure.
- **Not a demonstration of the mechanism in section 1.** Control composition is a hypothesis consistent with the recruitment design and with which exposures fail. Differential ascertainment of the outcome is an equally untested alternative. The summary statistics do not distinguish them.
- **No linkage-disequilibrium reference panel.** Distance pruning at ±500 kb substitutes for clumping throughout. For section 2 this is conservative in the sense that proper clumping on an East Asian panel would remove the rs671 proxies more reliably — which is to say the leak described here is partly an artefact of not having a panel, and a reader who has one should still verify rather than assume.
- **Not systematic.** These are three failures encountered in one project, not a survey of what can go wrong. The absence of an item from the checklist says nothing.
- **One analyst, no peer review, no replication by anyone else.** The code is released so that this can be checked rather than taken on trust. Three errors were found and corrected in the author's own prior write-ups during the preparation of this note; others may remain.
- **No clinical implication.** Nothing here should influence the care of any patient.

Several of the numbers in this note exist because an earlier version of the author's own analysis was wrong. That is the reason for writing it down: the failures were not caught by code review, by the pipeline's internal consistency, or by agreement with the author's own saved results.

## Data, code and reproducibility

Repository: https://github.com/et-ushiku/crc-microbiome-reproduction
Archived at Zenodo, DOI [10.5281/zenodo.24760625](https://doi.org/10.5281/zenodo.24760625) (this concept DOI always resolves to the latest version; the v1.0.0 release is [10.5281/zenodo.24760626](https://doi.org/10.5281/zenodo.24760626)).

The analysis is plain Python 3 with NumPy, pandas and SciPy; no R and no MR package. Summary statistics are not redistributed — each source is downloaded from the GWAS Catalog, JENGER or the Pan-UK Biobank release by the scripts themselves, under the licence of that source. The GECCO colorectal cancer statistics (GCST90255676) require the data provider's academic-use terms to be accepted.

The scripts behind each section are in this repository: `mr/crc_mr.py` (European exposures, sections 3), `mr/crc_mr_japan.py` (Japanese anthropometric, lipid and blood-pressure exposures with their positive controls, section 1), `mr/crc_diabetes_aspirin_mr.py` (diabetes and glycaemic exposures, section 1), `mr/crc_coffee_tea_japan.py` (Japanese dietary habits, section 2), `mr/crc_drug_mr.py` and `mr/crc_smoke_japan.py` (the remaining exposures referred to in the count of 63).

To reproduce the two tables that depend on a deliberate error: the window in section 2 is a single constant in `mr/crc_coffee_tea_japan.py`, and the figures given were produced by changing it from 108–115 Mb to 111.0–113.5 Mb and nothing else. The filtering order in section 3 is likewise one line in `mr/crc_mr.py`; the reversed-order figures were produced by applying the palindromic filter before pruning instead of after.

| What a reader needs | Note |
| --- | --- |
| Disk | about 20 GB for the summary statistics |
| Runtime | minutes per analysis after download; the downloads dominate |
| Accounts | none, except accepting the GECCO terms |
| Platform | tested on Windows 11 with Python 3.12.10 |

Code comments and output labels in these scripts are in Japanese.

Corrections and disagreements are welcome through the repository's issue tracker.

---

*Prepared with the assistance of Claude (Anthropic) for code, analysis and drafting; the author is responsible for the content.*
