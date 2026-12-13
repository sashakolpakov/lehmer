# Prime averages of the quadratic excess at a growing binary width

Write $`K_j(x)`$ for the size of the binary subset-sum set on $`1,x,\ldots,x^{j-1}`$. Fix $`0\lt u\lt \ln 2`$. Let $`T(x)`$ be the first positive $`j`$ with $`K_j(x)\lt e^{uj}`$, or infinity if none exists. At primes $`X\lt p\le2X`$ retain $`x\in\mathbb F_p^\times`$ with $`\mathrm{ord}_p(x^2)>p^{1/3}`$. Let $`B_X(m)`$ be the dyadic prime average of the sum of the Legendre symbols $`\chi_p(x)`$ over retained marks with $`K_m(x)\lt e^{um}`$. Let $`S_m`$ be the number of monic irreducible nontorsion unit polynomials whose root $`\alpha`$ satisfies $`K_m(\alpha)\lt e^{um}`$ and is a square in $`\mathbb Q(\alpha)`$. Then for positive constants depending on $`u`$,
```math
 B_X(m)\le S_m+o(1)
 \quad(1\le m\le c_u(\ln X)^{1/3}(\ln\ln X)^{2/3}),                  \tag{1}
```
and the following two-sided approximation permits exact recovery by rounding:
```math
 B_X(m)= S_m+o(1)
 \quad(1\le m\le c'_u\,\ln\ln X/\ln\ln\ln X).                         \tag{2}
```
Both errors are uniform in their indicated ranges. One may replace the condition at $`m`$ by any nonnegative weights $`a_j\le1`$ on the first widths $`T(x)=j\le m`$, with the same replacement in the definition of $`S_m`$. The weights can depend on $`m`$ and $`X`$. For fractional weights (2) means absolute approximation. The prime ideal estimates used in these bounds concern extensions of relative degree at most two. [The fixed-width character identity and the Mahler criterion](quadratic-residues-among-slow-binary-multipliers.md)

## Exact transfer before counting primes

A strict deficit at width at most $`m`$ forces a nonzero signed word difference $`F`$ of degree below $`m`$. Its primitive factors other than the initial monomial are monic unit polynomials up to sign. For any two such words $`F,G`$, the product of the distinct nonmonomial factors of $`FG`$ has degree at most $`2m`$ and Mahler measure at most $`m`$, by Parseval, Jensen and multiplicativity. Its absolute discriminant is at most $`\exp(Cm\ln(2m))`$. Indeed for a squarefree monic polynomial of degree $`b`$ and measure $`M`$, normalizing each Vandermonde row by $`\max(1,|z_i|)^{b-1}`$ and applying Hadamard gives $`|\mathrm{disc}|\le b^b M^{2b-2}`$.

Consequently if $`\ln X>Cm\ln(2m)`$, distinct labels from any two words cannot share a reduced root at any prime in the dyad. A candidate and a word it does not divide cannot share one either. Every prime-field mark having a deficit through width $`m`$ has a unique native label, and its binary partitions through width $`m`$ are exactly its native ones. This argument uses the maximum discriminant over pairs, without a union bound on the number of words. A cyclotomic label has conductor at most $`2m^2`$ since $`\varphi(b)\ge\sqrt{b/2}`$, so its roots fail the order test.

All remaining native labels have $`\ln M(P)\le H_u`$ with a constant depending only on $`u`$. Indeed their largest atom at the deficient width $`j`$ is at least $`1/K_j(\alpha)>e^{-uj}`$, while the native atom bound is $`m_j(\alpha)\le e^{-jI(\ln M(P))}`$ with $`I(H)`$ increasing to $`\ln2`$. Write $`A`$ for the number of retained native labels with positive weight, including nonsquares. Their degrees are below $`m`$. Uniformly for the selections above,
```math
                  A\le \exp(C_u\,m/\ln(2m)).                             \tag{3}
```
This uses the bounded-measure polynomial census summed through degree $`m`$. The finite cap $`e^{H_u}`$ is allowed even when $`H_u>1`$. [Bounded-measure polynomial census](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Native atom bound](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For any fixed label of degree $`d`$, at a prime where the order test removes a root, the prime divides one of the nonzero norms $`|N(\alpha^{2j}-1)|`$ for $`j\le(2X)^{1/3}`$. Their logarithms are at most $`d\ln2+2jH_u`$. Summing and charging at most $`d`$ roots at each prime gives mean loss $`O_u(d^2 X^{-2/3}+dX^{-1/3})`$ per label. Thus throughout $`m\ln(2m)\le c\ln X`$ the total change to any signed mean upon dropping the order restriction for the nontorsion labels is $`X^{-1/3+o_u(1)}`$.

## The sign of the possible real-zero term

Put $`K=\mathbb Q(\alpha)`$ of degree $`d`$ and $`E=K(\sqrt\alpha)`$. For a square label $`E=K`$; for a nonsquare this is an abelian quadratic extension. A degree-one prime of $`K`$ over a rational prime $`p`$ corresponds to a reduced root of $`P`$ once $`p`$ exceeds $`|\mathrm{disc}(P)|`$. Its signed contribution for a nonsquare label is the value of the nontrivial quadratic character of $`\mathrm{Gal}(E/K)`$ at its Frobenius. For a square label every contribution is one. The relative discriminant of $`E/K`$ divides $`4\mathcal O_K`$ because $`\alpha`$ is a unit and $`T^2-\alpha`$ has discriminant $`4\alpha`$. From the absolute discriminant bound above and the abelian conductor-discriminant formula,
```math
     \ln(D_K\mathcal Q\,d^d)\ll_u d\ln(2d),\qquad
     \mathcal Q=\max_{\chi}N_{K/\mathbb Q}\mathfrak f_\chi .
```
Prime ideals of degree at least two in the dyad have underlying rational prime at most $`\sqrt{2X}`$; their number is $`O(d\sqrt X)`$.

Apply the Thorner–Zaman formula for abelian extensions at $`X`$ and $`2X`$. Its secondary term for each Frobenius element $`g`$ is the negative of the possible exceptional real character evaluated at $`g`$, times $`\mathrm{Li}(x^\beta)/[E:K]`$. For a nonsquare label subtract the count at the nonidentity from the count at the identity. The main terms cancel and so do the exceptional terms if the exceptional character is trivial. If it is the nontrivial character the difference has secondary term $`-\mathrm{Li}(x^\beta)`$. For a square the main term is $`\mathrm{Li}(x)`$ and a possible zero again contributes $`-\mathrm{Li}(x^\beta)`$. In every case the coefficient of the exceptional profile is nonpositive. [Thorner and Zaman, Theorem 1.4 and the definition of its exceptional character](https://arxiv.org/pdf/1803.02823#page=4)

Write $`\Delta_X f=f(2X)-f(X)`$ and
```math
       b_X(\beta)=\frac{\Delta_X\mathrm{Li}((\,\cdot\,)^\beta)}
                         {\Delta_X\mathrm{Li}}
        =\frac{\int_X^{2X} t^{\beta-1}\,dt/\ln t}
               {\int_X^{2X}dt/\ln t}.
```
For each selected label put $`v_P=1`$ for the single-width count, or $`v_P=a_{T(\alpha)}`$ for the first-width statistic. Include $`P`$ in $`\mathcal Z`$ exactly when it has a surviving term as above, with zero $`\beta_P`$. With the appropriate weighted $`S_m`$ and $`Y=\ln X`$, Theorem 1.4 gives, when $`Y\ge C_u m\ln(2m)`$,
```math
 B_X(m)=S_m-\sum_{P\in\mathcal Z}v_P b_X(\beta_P)
 +O_u\!\left(A\!\left[e^{-c_uY/[m\ln(2m)]}
                      +e^{-c_u\sqrt{Y/m}}\right]+X^{-1/3+o_u(1)}\right).
                                                                         \tag{4}
```
Here the absolute errors for prime ideals are bounded by the ordinary log integral times the sum of the two exponentials, uniformly even in the presence of a zero. Dyadic differencing preserves that bound. Replacing the rational-prime normalization $`\Delta_X\mathrm{Li}`$ by the true prime count gives an additional $`O(Ae^{-c\sqrt Y})`$ by the classical prime number theorem with remainder. The higher-degree prime-ideal and order losses fit the last error displayed. Equation (4) remains valid for arbitrary subsets of the available labels with nonnegative weights at most one whenever the corresponding finite-field statistic uses the same labels.

Dropping the secondary sum and using (3) proves (1): in its range both exponential rates exceed $`2C_u m/\ln(2m)`$ for large $`m`$ after reducing $`c_u`$. The remaining absolute error tends to zero uniformly. For (2), Stark's bound as given in (1.4) of the same paper yields $`(1-\beta_P)^{-1}\le \exp(C_u m\ln(2m))`$: the absolute degrees of both fields are at most $`2m`$ and their log discriminants are $`O_u(m\ln(2m))`$. In the range of (2), with $`c'_u`$ small, $`1-\beta_P\ge(\ln X)^{-1/2}`$. Each profile is at most $`\exp(-\sqrt{\ln X})`$, which absorbs (3). [Thorner and Zaman, equations (1.2)–(1.4), including Stark's bound](https://arxiv.org/pdf/1803.02823#page=2)

For any $`X'\ge2X`$ and the same weights and width at both scales, $`b_{X'}(\beta)\le b_X(\beta)`$ since $`t^{\beta-1}`$ decreases. Equation (4) therefore gives $`B_{X'}(m)\ge B_X(m)-o(1)`$ uniformly in the range (1). The counts may be negative at the smaller scale if a nontrivial exceptional character contributes. The larger-window statement gives an upper bound without assuming that there are no such characters.

The upper bound can count the square roots themselves at half the log-measure cap. A contributing $`\alpha=b^2`$, with $`b\in\mathbb Q(\alpha)`$, satisfies $`\mathbb Q(b)=\mathbb Q(\alpha)`$ and $`\ln M(b)=\frac12\ln M(\alpha)\lt \frac12 I^{-1}(u)`$. The two square roots give distinct minimal polynomials: a conjugation sending $`b`$ to $`-b`$ would fix $`\alpha`$ and hence the whole field. Distinct contributing labels have disjoint pairs of square-root polynomials. If $`J`$ bounds the degrees of the selected labels, the one-sided finite-prime estimate is thus
```math
 B_X(m)\le \tfrac12 N(J,\tfrac12 I^{-1}(u))+o(1)
```
in the range (1), with $`N`$ the polynomial count through degree $`J`$ and the indicated log-measure cap. For sufficiently small $`u`$ the native all-unit estimate yields $`J\ll m u/F(\ln(1/u))`$ and $`I^{-1}(u)\ll u`$; here $`F(v)=v^{3/2}/\sqrt{\ln v}`$. This is a bound on the signed mean itself, even though the fields and the first-width bin vary. [Height-sensitive count and the native degree estimate](counting-polynomials-of-small-log-mahler-measure.md)

## A rate for the convergent first-width test

Fix $`0\lt w\lt e^{-u}`$. Give each eligible residue its weight $`w^{T(x)}`$ and let $`B_X`$ be its signed dyadic mean over all widths. Let $`S=\sum_P w^{T(\alpha)}`$ over the square-in-its-field nontorsion labels having finite first width. Then for suitable positive constants depending on $`u,w`$,
```math
 -O_{u,w}\!\left(\exp\!\left[-c_{u,w}\frac{\ln\ln X}{\ln\ln\ln X}\right]\right)
 \ \le B_X-S\le\
 O_{u,w}\big(\exp[-c_{u,w}(\ln X)^{1/3}]\big).                         \tag{5}
```
Indeed the number of deficient marks at width $`j`$ is $`O_u(j e^{uj})`$ at every prime, by summing the fair-word collision probabilities over the roots of nonzero signed differences. Truncating the modular sum after $`m`$ therefore costs $`O_{u,w}(m(we^u)^m)`$. The native first-width tail decays exponentially by (3). For the upper estimate take $`m=\lfloor(\ln X)^{1/3}\rfloor`$ in (4). Then $`\sqrt{Y/m}\asymp Y^{1/3}`$ and $`\ln A=O_u(Y^{1/3}/\ln Y)`$. For the lower estimate take $`m=\lfloor c'_u\ln\ln X/\ln\ln\ln X\rfloor`$ and retain the stronger explicit errors in the proof of (2). The largest gap in these estimates comes from the unknown signed secondary contribution at larger widths. The native square count itself can still grow at least linearly under the alternative in the fixed-width criterion.
