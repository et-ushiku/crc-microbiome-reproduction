# Gut microbiome detection of colorectal cancer: a reproduction study

Independent reanalysis of public fecal metagenomic data, checking published results on detecting
colorectal cancer (CRC) from the gut microbiome.

**This work reproduces and checks published findings. It claims no new discovery and no clinical
use. It has not been peer reviewed, and it must not be used for diagnosis or health decisions.**

日本語の概要: 公開データを使い、腸内細菌による大腸がん検出の既報結果を再現・検証した解析です。
新しい発見や臨床利用を主張するものではなく、査読も受けていません。診断や健康上の判断には使用しないでください。
日本語版の全文: [README.md](README.md)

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
0.649 / 0.663 / 0.664, agreeing to two decimal places.

The main finding was then tested **without calling a predictor at all**. Counting anchor residue
preferences directly in 483,014 eluted peptides that mass spectrometry showed were presented on HLA
(MHCMotifAtlas, 135 alleles), C-terminal anchor degradation points the unfavourable way in 106 of 127
alleles (sign test p = 3.75e-15, median log2 -0.669), in all four robustness conditions. At P2 the
direction reverses (93 of 127 favourable, median +0.354), and that cancellation between the two
anchors is why overall presentability shows no difference. MHCMotifAtlas comes from the same lab as
MixMHCpred, so it is not independent of MixMHCpred; what it contains is measurement rather than
prediction, and it is independent of MHCflurry and BigMHC.

There is still no experimental evidence that T cells actually respond. The work is exploratory and
has no clinical implication.

- Japanese: https://claude.ai/artifact/MM82RvEx3aEqh9AbpkYYGv
- English: https://claude.ai/artifact/2D6dBnce1i1n1ySAkgGKGE

Both documents are currently private and will not open without access. The code for that analysis
is not in this repository.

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
