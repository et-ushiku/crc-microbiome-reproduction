# OSF Preprints 提出フォームに貼る内容

提出画面の各欄にそのまま貼れる形で用意したもの。
要件は OSF の公式ヘルプ（article 376）と Terms of Use を読んで確認した。

## 先に知っておくこと

- **事前審査がある。** 「OSF 上のコミュニティ運営のプレプリントサーバーはすべて同じ
  アップロード手順に従い、**事前審査（pre-moderation）の方針に従う。提出物は
  モデレーターが受理または却下するまで非公開の保留状態に置かれる**」
  （endorsement は不要。arXiv を止めていた関門はここには無い）
- **DOI は受理後に付く。** 「受理された場合、プレプリントには DOI と恒久 URL が付与され、
  引用できるようになる」
- **取り下げはできるが削除はできない。** 「プレプリントはユーザーが削除することはできないが、
  取り下げは可能で、資料についてのメタデータが残る」
- **サーバーは提出時に1つ選ぶ。** OSF は「コミュニティ運営のプレプリントサーバーの
  ネットワーク」で、受理基準は各サービスの管理者が決める。この note は研究実践・
  再現性についての内容なので **メタサイエンス系のサービス（MetaArXiv など）が内容に合う**
  が、各サービスの範囲は提出画面の一覧で確認すること（ここでは未確認）
- **氏名**: Terms は「OSF の利用者は実在の研究者のみを表すものであり、組織・団体・
  非研究者を表してはならない」「いかなる形でも身元や所属を偽ってはならない」とする。
  実名要求とは書かれていないが、筆名の可否も書かれていない（arXiv と同じ未解決点）
- 所属メールは不要。所属欄は任意

## 提出するファイル

PDF を推奨（「PDF のような非専有の形式を使うのが望ましい」）。2通り:

1. `preprint/mr-pitfalls-japan.tex` を Overleaf に上げて 1 回コンパイル → PDF
   （表が整って論文らしく出る。推奨）
2. Claude Docs の草稿を Export メニューから PDF で保存

**要約（abstract）はファイルに含めても、フォームに別途入力が必要。**
貼り付けか手入力のみで、ファイルからは取り込まれない（20 文字以上）。

## Title

```
Pitfalls in two-sample Mendelian randomization with Japanese biobank data
```

## Abstract（そのまま貼る。数式記号は平文に直してある）

```
Two-sample Mendelian randomization is easy to run on East Asian summary statistics and
easy to get wrong in ways that produce confident, significant, publishable-looking
numbers. This note records three failure modes met while running 63
exposure-to-colorectal-cancer analyses on public data, each with a worked numeric
example and a check that a reader can run on their own analysis.

First, a hospital-based biobank's controls are patients with its other target diseases:
type 2 diabetes liability appears protective against colorectal cancer in BioBank Japan
(OR 0.88, p = 2.9e-10), and the inversion follows the outcome dataset rather than the
exposure dataset. A positive control whose direction is already known detects this, and
it has to be run per exposure: in the same biobank, BMI and HMGCR positive controls
point the right way while systolic blood pressure inverts.

Second, ALDH2 needs an exclusion window far wider than the locus itself in East Asian
samples. A window of chr12:111.0-113.5 Mb (GRCh37) leaves linkage-disequilibrium
proxies of rs671 in the instrument set and manufactures diet effects - fish intake to
colorectal polyp, IVW OR 1.77, p = 0.011 - that vanish when the window is widened to
chr12:108-115 Mb.

Third, the order of instrument filtering and the choice of IVW variant silently change
the answer. Removing palindromic variants after distance-based pruning deleted 121 of
926 loci for BMI, 110 of which the reversed order would have kept. Multiplicative
random-effects versus fixed-effect IVW moved one p-value from 7.8e-06 to 1.4e-09 on
identical data.

None of the exposure-outcome results are new, and nothing here should influence the care
of any patient. The intended contribution is the failure modes and the checks. All three
were found by re-deriving the author's own figures from raw summary statistics rather
than from saved intermediate files, which is the one check that generalises.
```

## Subjects（最低1つの上位分野が必須）

- 上位: **Life Sciences**
- 下位（選べる範囲で）: Genetics and Genomics / Epidemiology
- 統計の下位分野も選べるなら: Physical Sciences and Mathematics → Statistics and Probability

## Tags

```
Mendelian randomization
instrumental variables
BioBank Japan
ALDH2
rs671
colorectal cancer
GWAS summary statistics
selection bias
linkage disequilibrium
reproducibility
research methods
negative results
```

## License

**CC-BY 4.0** を推奨（OSF の推奨は CC-0 1.0 か CC-BY 4.0、任意）。
リポジトリのコードは MIT なので矛盾しない。
帰属を求めないなら CC-0 でもよい。

## Contributors

et-ushiku（単著）。共著者なし。

## Author assertions — 使った公開データ

フォームは「使ったデータの DOI または恒久リンク」を尋ねる。

| データ | 識別子 |
| --- | --- |
| コードと中間結果（この note の全数値の出どころ） | DOI 10.5281/zenodo.24760625 |
| GECCO/CORECT/CCFR 大腸がん | GWAS Catalog GCST90255676 |
| BioBank Japan（220 形質、Sakaue 2021） | GWAS Catalog、JENGER |
| BioBank Japan 喫煙（Matoba 2019）／食習慣（Matoba 2020） | GWAS Catalog、JENGER |
| GIANT BMI（Yengo 2018） | GIANT consortium 配布 |
| ウエスト・ヒップ比（Pulit 2019） | 著者配布 |
| Pan-UK Biobank 連続形質 | Pan-UKB 公開版 |
| FinnGen R11 | FinnGen 公開版 |

**要約統計そのものは再配布していない**（各提供元のライセンスで取得する）。
GECCO（GCST90255676）は提供者の学術利用条件への同意が必要。

## Supplements

OSF プロジェクトを作らず、外部リンクで足りる場合はこれを書く。

```
Code and intermediate results: https://github.com/et-ushiku/crc-microbiome-reproduction
Archived: https://doi.org/10.5281/zenodo.24760625
```

## Conflict of interest

```
None. No funding was received for this work. The author has no financial or
non-financial competing interests.
```

## 既発表論文の DOI

なし（未発表。査読を受けていない）。

## 生成 AI の利用について（本文末尾にも同じ記載あり）

```
Prepared with the assistance of Claude (Anthropic) for code, analysis and drafting;
the author is responsible for the content.
```

## 倫理・人を対象とする研究

公開済みの要約統計のみを使用。個人レベルのデータは使っていない。倫理審査は不要。
