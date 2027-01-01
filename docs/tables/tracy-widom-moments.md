# Moments and quantiles of the Tracy–Widom distributions

To 14 digits. For `F₄(√2 x)`, which some authors call `F₄(x)`, divide the mean and the quantiles by `√2` and the variance by 2. In the library: `mean`, `var`, `skewness`, `kurtosis` and `quantile` of `tracy_widom(β)`.

Every digit is confirmed by integrals over the densities from Fredholm determinants, and by Newton's method for the determinant.

Also as [CSV](tracy-widom-moments.csv). Made by `examples/tables.jl tracy-widom-moments`.

|  | β = 1 | β = 2 | β = 4 |
|---:|---:|---:|---:|
| mean | -1.2065335745820 | -1.7710868074116 | -3.2624279028552 |
| variance | 1.6077810345814 | 0.81319479283296 | 1.0354474415454 |
| skewness | 0.29346452408652 | 0.22408420361073 | 0.16550949435226 |
| excess kurtosis | 0.16524293845556 | 0.093448087660983 | 0.049195156593900 |
| quantile 0.001 | -4.6541982444218 | -4.2922364009759 | -6.1787033118020 |
| quantile 0.01 | -3.8954326730642 | -3.7244459464005 | -5.5075720159322 |
| quantile 0.05 | -3.1803799769377 | -3.1941667321581 | -4.8865521720355 |
| quantile 0.1 | -2.7824279056953 | -2.9013509384759 | -4.5462798134874 |
| quantile 0.25 | -2.0881483362155 | -2.3948986777635 | -3.9625514604332 |
| quantile 0.5 | -1.2685746165811 | -1.8049124089366 | -3.2906171448981 |
| quantile 0.75 | -0.39199433181828 | -1.1838728963829 | -2.5928769771232 |
| quantile 0.9 | 0.45014328905825 | -0.59685129711735 | -1.9420665373565 |
| quantile 0.95 | 0.97931605346955 | -0.23247446976400 | -1.5420599011356 |
| quantile 0.99 | 2.0234492813802 | 0.47763604739080 | -0.77031424429373 |
| quantile 0.999 | 3.2721960590021 | 1.3144194800862 | 0.12781849324499 |
