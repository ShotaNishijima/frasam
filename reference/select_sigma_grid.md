# 観測誤差やプロセス誤差のステップ形式のモデル選択（複数の変数について）

`devide_sigma`関数を順々に実行し、AIC規準で最適なモデルを探索

## Usage

``` r
select_sigma_grid(
  samres,
  grid = expand.grid(var = c("varC", "varF", "varN", "index.key")[1:2], X = 1:2),
  stopAIC = TRUE,
  check_converge = TRUE,
  SEmax = 10,
  sigma_range = c(1e-04, 10),
  ...
)
```

## Arguments

- samres:

  sam object

- grid:

  'var'と'X'からなるdata.frame

- stopAIC:

  AICが小さくならなかった時点で計算をやめるか（default: TRUE)

- check_converge:

  TRUE（既定値）の場合、`check_fit_sam`を通ったモデルのみ選択する。

- SEmax:

  固定効果の標準誤差の上限。`check_fit_sam`の`se_max`に渡す。

- sigma_range:

  報告された標準偏差の許容範囲（下限、上限の順で両端を含む）。
  `check_fit_sam`に渡す。モデル選択には`check_converge = TRUE`の場合に適用する。

- ...:

  `check_fit_sam`に渡す追加の診断引数。`verbose`の既定値は
  `FALSE`。`se_max`を指定した場合は`SEmax`より優先する。

## Value

`tbl_sigma`（`fit_ok`に適合チェックの合否を記録）、
`bestres`、各ステップの候補を保存する`reslist`からなるリスト。

## Details

各ステップで適合チェックを通り、AICが有限の候補から最小AICのモデルを選ぶ。
候補がなければ探索を終了する。初期モデルも同じ基準で判定し、合格モデルが
一つもない場合は`bestres`を`NULL`とする。最適化の収束コードは
`require_optimizer_convergence = TRUE`の場合に合否判定に使う。
