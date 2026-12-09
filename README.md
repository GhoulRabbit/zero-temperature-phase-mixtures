# Prescribing zero-temperature phase mixtures in one-dimensional spin chains

Zirun Nie · Qiuzhen College, Tsinghua University · 9 December 2026 · Version 1.0

[Read the paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/zero-temperature-phase-mixtures/) · [TeX source](paper.tex)

## Which phase mixtures can cooling select in a one-dimensional spin chain?

On the full shift with q spin values, a nonnegative Lipschitz energy can realize any nonempty compact connected set of mixtures of the q constant configurations as its exact set of zero-temperature Gibbs limits. The energy-minimizing simplex is the same for every target. The construction gives uniform pressure, phase-weight and domain-wall estimates throughout cooling.

For three spin values the limiting weights can trace precisely a circle strictly inside the probability triangle. Every limit charges all three constant configurations. The equal mixture at the center is never a limit.

For computable Lipschitz energies the attainable weight sets are exactly the nonempty connected Π⁰₂-computable compact sets. Nonconvergence of Gibbs measures is Σ⁰₃-complete already on a uniformly computable binary family with a common Lipschitz bound.

## 一维自旋链降到零温会选中哪些相混合？

固定自旋种数，用一维、相互作用随距离指数衰减的模型，可以让降温时的全部极限恰好构成概率单纯形里任意预先指定的非空紧连通集。三种自旋时，可以只选中三角形内部一条圆周上的混合比例，圆心和三个纯相都被排除。所有这些模型有相同的能量最小化测度。 零温吉布斯态的极限集合能是圆周吗？第 4 节给出了一种显式构造。

## Relation to earlier results

Gayral, Sablik and Taati posed and classified the decision problem of chaoticity for two-dimensional finite-range models (Theorem 63). Their realization uses an affine encoding. The present question asks for the actual phase probabilities of a one-dimensional, infinite-range Lipschitz chain on a fixed full shift. Bissacot, Garibaldi and Thieullen gave the binary double-well renewal formula and examples of nonselection. The results above specify the entire set of Gibbs limits and control every sufficiently low temperature. [Gayral, Sablik and Taati](https://doi.org/10.1088/1361-6544/addbb8) · [Bissacot, Garibaldi and Thieullen](https://doi.org/10.1017/etds.2016.57).

## Verification

The finite checks compare exact energy and occupation counts on 9,761 labeled periodic spin configurations and 90 numerical observables from independent block-transfer and renewal calculations. They also test 1,566 parameter combinations in the cutoff estimates and 1,800 exact rounding steps. The general theorems are proved in the paper. Independent review and Lean formalization are pending. Run `python verify.py` with Python 3 and NumPy. [Verification code](verify.py) · [Recorded output](verification.txt).

PDF SHA-256 `21f0aaaed2ef16a6275eba55cfbb696c9cbee5247cb48b4cf57ad2d6ddcb99b3`.

## Citation

Zirun Nie. Prescribing zero-temperature phase mixtures in one-dimensional spin chains. Preprint, version 1.0, 9 December 2026. https://ghoulrabbit.github.io/zero-temperature-phase-mixtures/
