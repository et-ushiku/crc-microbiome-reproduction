# 腸内細菌による大腸がん検出: 再現研究

公開されている便のメタゲノムデータを再解析し、腸内細菌から大腸がん (CRC) を検出できるという既報の結果を
再現・検証したものです。

**本研究は既報の再現と検証です。新しい発見や臨床利用を主張するものではありません。査読を受けておらず、
診断や健康上の判断に使用してはいけません。**

English: [README.en.md](README.en.md)

## 結果のまとめ

| 解析 | 結果 |
| --- | --- |
| フランスの単一コホート、菌種モデル | AUC 0.86 |
| 便潜血検査 (FOBT) を併用、閾値を事前固定、2コホート | 感度 44%〜63%、特異度 97%〜93% |
| 1コホートで学習し別コホートで検証 | 平均 AUC 0.68 |
| 1研究ずつ除外して検証 (9コホート・8か国・824人) | 平均 AUC 0.82 |
| 同じ解析から採便時期の交絡を除いた場合 | 平均 AUC 0.80 |
| ステージ0-II / ステージIII-IV、特異度90%での感度 | 66% (96/145) / 66% (118/178) |
| 腺腫 vs 対照 | AUC 0.41〜0.64、検出できない |

詳細は [`results/`](results/) にあります。

## 関連レポート

同じプロジェクトの別解析として、コリバクチン (*pks*+ 大腸菌が作る遺伝毒素) が残した変異が
MHC クラスI に提示されやすいかを調べたものがあります。

提示されやすさ全体には差がありませんでした。一方で、**変異残基が C末端アンカーに座る割合は大きく下がります**
(13.7% 対 19.6%、オッズ比 0.649)。コリバクチンが変異後残基を小型・極性に寄せ、アンカーに必要な嵩高い疎水性を
減らすためです。その帰結として、嵩高い疎水性を要求する対立遺伝子が不利になり、**最も不利なのは日本人で最多の
HLA-A\*24:02** (アレル頻度 36.5%、3つの予測器すべてで最下位付近、オッズ比 0.828 / 0.771 / 0.663) でした。
逆に HLA-B\*40 群だけは有利ですが、群としての有意性は3本中1本でしか得られません。

主な所見は、訓練データもアルゴリズムの系統も異なる3つの予測器 (MHCflurry 2.3、MixMHCpred 3.0、BigMHC EL) で
再現しています。C末端アンカー劣化のオッズ比は 0.649 / 0.663 / 0.664 と小数第2位まで一致しました。

さらに、**予測器を一度も通さない検証**も行いました。質量分析で実際に HLA に乗っていたと確認された溶出ペプチド
483,014本 (MHCMotifAtlas、135アレル) からアンカーのアミノ酸嗜好を直接数えると、C末端アンカーの劣化は
127アレル中106で不利の向きに出ます (符号検定 p = 3.75e-15、中央値 log2 -0.669)。頑健性の4条件すべてで同じ
向きです。一方 P2 では向きが逆 (93/127 が有利、中央値 +0.354) で、2つのアンカーが相殺することが、
提示されやすさ全体に差が出ない理由を説明します。なお MHCMotifAtlas は MixMHCpred と同じ研究室の資源であり、
MixMHCpred からは独立ではありません (中身は予測ではなく測定であり、MHCflurry と BigMHC からは独立です)。

ただし T細胞が実際に反応するかどうかの実験的な裏付けはありません。探索的な結果であり、
臨床的な意味はまだありません。

- 日本語版: https://claude.ai/artifact/MM82RvEx3aEqh9AbpkYYGv
- 英語版: https://claude.ai/artifact/2D6dBnce1i1n1ySAkgGKGE

どちらも現在は非公開で、アクセス権がないと開けません。この解析のコードはこのリポジトリには入っていません。

## 限界

- 既報と同じ公開データを再解析しているため、示せるのは計算上の再現性であり、独立した検証ではありません。
- 症例対照コホートであって検診集団ではありません。AUC や感度から陽性的中率は計算できず、逆因果も
  否定できません。
- 年齢・BMI・服薬・食事は調整していません。ドイツのコホートでは、大腸がんの有無が大腸内視鏡検査との
  前後関係と完全に重なっています。
- 日本の大腸がん症例40例はすべてステージIII/IVと記録されています。イタリアと米国・カナダのコホートには
  ステージの情報がありません。
- 感度を出すための閾値は、検証側コホートの対照群で決めています。
- 腺腫の解析は検出力が足りません (コホートあたり腺腫15〜47例)。腺腫で細菌の変化が起きないことを
  示したものではありません。
- 多重比較の補正は行っていません。

## スクリプト

| スクリプト | 内容 |
| --- | --- |
| `crc_microbiome.py` | フランスのコホートでの菌種モデルと FOBT の比較 |
| `crc_cross_cohort.py` | コホート間の検証と、1研究ずつ除外した検証 |
| `crc_adenoma.py` | 腺腫の検出 |
| `crc_checks.py` | ステージ別の解析と交絡の確認 |
| `crc_fobt.py` | 閾値を事前固定した FOBT 併用の再確認 |

コード内のコメントと出力のラベルは日本語です。

## 実行方法

Windows の Python 3.12:

```
setup.bat
run.bat crc_cross_cohort.py
```

他の環境では `requirements.txt` を入れて、スクリプトを Python で実行してください。データは初回実行時に
ダウンロードされます。データファイルはこのリポジトリには含めていません。

## データの出典

- Zeller et al. 2014 の菌種プロファイルと FOBT の結果: [SegataLab/metaml](https://github.com/SegataLab/metaml)
- Wirbel et al. 2019 の mOTUs2 プロファイル: [zellerlab/crc_meta](https://github.com/zellerlab/crc_meta)

これらのデータを使う場合は、元の論文を引用してください。

- Zeller G, et al. Potential of fecal microbiota for early-stage detection of colorectal cancer.
  Mol Syst Biol 2014. https://doi.org/10.15252/msb.20145645
- Wirbel J, et al. Meta-analysis of fecal metagenomes reveals global microbial signatures that are
  specific for colorectal cancer. Nat Med 2019. https://doi.org/10.1038/s41591-019-0406-6
- Thomas AM, et al. Metagenomic analysis of colorectal cancer datasets identifies cross-cohort
  microbial diagnostic signatures and a link with choline degradation. Nat Med 2019.
  https://doi.org/10.1038/s41591-019-0405-7

## 連絡先

研究に関する質問や共同研究のご相談は
[問い合わせフォーム](https://docs.google.com/forms/d/e/1FAIpQLSfeIA-LyHiWelTsi6RDYBsgOEu_vGCZlO3AFYfEUyRW7xoJVA/viewform)
からお願いします。医療上の助言には使えません。患者情報や個人の健康情報は送らないでください。

## AI の利用

解析コードとこの文書の作成に AI (Claude) を使いました。

## ライセンス

コードは [MIT ライセンス](LICENSE) です。ライセンスの対象はこのリポジトリのコードだけで、
ダウンロードされる第三者のデータは含みません。
