# A common native interior for disjoint Salem power lanes

Let $\beta>1$ be a Salem number, $r$ a positive integer, and $\gamma=\beta^r<\sqrt2$. Write $K=\mathbb Q(\beta)$, $O_0=\mathbb Z[\gamma]$, and
$$
             L=\bigcap_{a=0}^{r-1}\beta^a O_0.
$$
All the powers $\beta^r$ generate $K$. Otherwise another conjugate of $\beta$ would have the same $r$th power as its unique expanding conjugate. Thus $O_0$ is of finite index in $\mathbb Z[\beta]$, and $L$ is a full lattice in the real embedding space of $K$. Denote the two real coordinates of $y$ by $y_+,y_-$ and the tuple of its unit-circle embedding coordinates by $y_0$.

There are constants $R,b,c>0$ and an integer $s\ge1$, depending on $\beta,r$, with the following property. For all sufficiently large integers $m$, every $y\in L$ satisfying
$$
 |y_+-R\gamma^m|,\ |y_--R\gamma^m|\le b\gamma^m,
       \qquad \|y_0\|\le cm                                             \tag{1}
$$
has, for every $0\le a<r$, a binary representation on the sites $a+rj$ with $|j|\le m+s$. All $r$ representations give the same prescribed order element $y$. The different lane orders $\beta^aO_0$ are accounted for in the definition of $L$.

Indeed the [single binary window for a Salem number below the square root of two, (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class) supplies constants $C_0,b_0,c_0>0$ such that the binary sums in $\gamma^j$, $|j|\le m$, cover every $O_0$-point of the box with real centers $C_0\gamma^m$, real margins $b_0\gamma^m$ and neutral radius $c_0m$. We have absorbed its fixed factor $\gamma$ into the constants. The coefficients $\beta^a$ multiply the two real scales by $q_{a,+}=\beta^a$ and $q_{a,-}=\beta^{-a}$ respectively and act isometrically on the neutral coordinates.

The gaps between successive sums of distinct nonnegative powers of $\gamma$ tend to zero by [Feng, Theorem 1.4](https://arxiv.org/abs/1109.1407), since $\gamma<\sqrt2$ and $\gamma^2$ is Salem. The same holds when only strictly positive powers are allowed by multiplication by $\gamma$. Choose a single $R$ so large that for every $a$ and both signs there is such a finite sum $U_{a,\pm}$ with
$$
             |R/q_{a,\pm}-C_0-U_{a,\pm}|<b_0/4 .
$$
Take $s$ at least the largest exponent in these finitely many sums. In the positive end of lane $a$ use the exponents $j=m+i$ for each power $\gamma^i$ in $U_{a,+}$. Use $j=-m-i$ for $U_{a,-}$ at the negative end. These two finite sets avoid the entire middle $[-m,m]$. In the expanding real coordinate the positive end adds exactly $q_{a,+}\gamma^m U_{a,+}$ and the negative end adds $O_{\beta,r}(\gamma^{-m})$. The roles are reversed at the second real embedding. The two ends contribute $O_{\beta,r}(1)$ in neutral norm. Choose $b\le b_0\min_{a,\pm}q_{a,\pm}/4$ and $c\le c_0/2$. After subtracting the two end words from any point of (1) and dividing by $\beta^a$, the result lies in $O_0$ and belongs to the middle box for large $m$. The cited native theorem fills it. This proves (1).

A fundamental cell of $L$ is bounded and every side of (1) tends to infinity. Hence for all large $m$ the box contains $\gg_{\beta,r}\gamma^{2m}m^{[K:\mathbb Q]-2}$ distinct nonzero common order endpoints. Multiplying all lane representations by the same sufficiently large positive power of $\beta$ removes negative exponents and preserves their disjointness. To equalize their sizes, place $r$ copies of the whole pattern in integer translates separated by more than its width. Assign the $r$ original rows to the new rows by one cyclic permutation at each translate. Each new row represents the same sum of translates of $y$ and uses each of the original cardinalities exactly once. Therefore the largest number $R(\beta)$ of pairwise disjoint, nonempty, equal-cardinality binary representations of a common value satisfies
$$
       R(\beta)\ \ge\ \left\lceil\frac{\ln 2}{2\ln\beta}\right\rceil-1 .
                                                                        \tag{2}
$$
This gives the same inverse-logarithmic order as the real-place upper bound $R(\beta)\le\lceil1/(\beta-1)\rceil$. The constants in (1) and the admissible width from which it holds depend on the fixed source. The coefficient $\ln2/2$ in (2) comes from the available native interior theorem, and leaves room below the upper coefficient one. [Fractional and integral packing bounds](how-many-disjoint-positive-representations-can-share-one-value.md)
