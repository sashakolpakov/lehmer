# One cusp coefficient against the mean over overlapping score windows

For $`j\ge1`$ let $`G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units, retaining multiplicities when powering the roots. Write $`h=\inf_P\ln M(P)`$ and fix rational numbers $`1<c<b`$. Set $`v_j=\min(1,G_j/b^j)`$. For any positive integer $`X`$ and $`X\le m\le2X`$ define

~~~math
 M=\lfloor10X/7\rfloor,\qquad w_m=b^m c^{-|m-M|},\qquad
 A_m=\sum_{j=m}^{m+X-1}v_j,\qquad B_m=\sum_{j=m}^{m+X-1}v_j^2,
~~~

and form the rational statistic

~~~math
 \mathcal R_X(b,c)=\frac{\sum_{m=X}^{2X}w_m^2 A_m^2}
                         {\sum_{m=X}^{2X}w_m^2 B_m},\qquad
 D(b,c)=\frac{1-(bc)^{-2}}{(1-c/b)^2}.
~~~

**Theorem.** If $`h<\ln c`$, then $`\limsup_X\mathcal R_X(b,c)\le D(b,c)`$. If $`h\ge\ln b`$, then $`\mathcal R_X(b,c)=X`$ at every width. At $`b=7/6`$, $`c=1001/1000`$ one has $`D(b,c)<13.24`$. Thus an upper limit of at least $`14`$ proves $`M(P)\ge1.001`$ for every nontorsion unit. On the optimal-benchmark branch the ratio equals $`X`$, since the degree-ten benchmark exceeds $`7/6`$. [Score bounds and root limit](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#uniform-control-beyond-the-matched-coefficients) · [Benchmark](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

At $`b=7/6`$, $`c=8/7`$, any $`X\ge100000`$ with $`\mathcal R_X(b,c)\ge1051`$ guarantees $`Y_n(x)>e^{n/55}`$ for every prime $`p`$ and multiplier of order at least $`n=\lceil\log_2p\rceil`$ with $`n\le8X`$. Here $`Y_n(x)`$ counts the distinct sums of subsets of the first $`n`$ powers.

The modular realization below divides the thresholds by an auxiliary prime $`q`$ when expressed as fractions of the total Fourier energy. In particular a fraction of $`14/q`$ along an unbounded sequence suffices for the first conclusion. This test uses the coefficients of the same Fourier power at different cusps and combines overlapping windows. Its predecessor used values of one block at the square torus. Proving the $`14/q`$ lower estimate for the unrestricted scores at unbounded widths remains open. [Single-block CM test](exact-benchmark-blocks-and-a-single-fourier-sample-for-a-positive-gap.md#one-sample-detects-an-arbitrary-positive-threshold)

## A finite weighted sum inequality

Set $`z_j=v_j`$ for $`X\le j<3X`$ and zero elsewhere. Extend the formula for $`w_m`$ to all integers and put $`\Sigma=\sum_j w_j^2 z_j^2`$. For $`0\le k<X`$ we have $`(bc)^{-k}\le w_{j-k}/w_j\le(c/b)^k`$. Apply the triangle inequality in Euclidean norm to the sum of the translated vectors $`(w_m z_{m+k})_m`$. This gives

~~~math
 \sum_{m=X}^{2X} w_m^2 A_m^2
    \le \left(\sum_{k=0}^{X-1}(c/b)^k\right)^2\Sigma
    \le(1-c/b)^{-2}\Sigma .                                    \tag{1}
~~~

For any integer $`0\le L<X`$ retain only $`j\in[X+L,2X-L]`$ and $`0\le k\le L`$ in the denominator, at starts $`m=j-k`$. Each retained term occurs there, giving

~~~math
 \sum_{m=X}^{2X} w_m^2 B_m \ge
 \frac{1-(bc)^{-2(L+1)}}{1-(bc)^{-2}}
          \sum_{j=X+L}^{2X-L} w_j^2 z_j^2 .                       \tag{2}
~~~

Take $`L=\lfloor X/100\rfloor`$. If $`h<\ln c`$, the scores satisfy $`\ln G_j=hj+o(X)`$ uniformly on $`[X,3X]`$ by the score root limit. Since $`h<\ln b`$, the clipping is inactive there for large $`X`$. Consequently

~~~math
 \ln\frac{w_j z_j}{w_M z_M}\le-(\ln c-h)|j-M|+o(X)
 \qquad(X\le j\lt3X).
~~~

Outside the central interval in (2) the distance from $`M`$ exceeds $`0.4X`$ for large $`X`$. The omitted square mass is $`o(\Sigma)`$ by comparison with the central summand. Equations (1) and (2) prove the upper limit. If $`h\ge\ln b`$ then $`G_j\ge e^{hj}\ge b^j`$, so every $`v_j=1`$ and the ratio is $`X`$.

For comparison, the trial weights $`v_j=b^{-j}`$ give the exact ratio $`(b+1)(1-b^{-X})/[(b-1)(1+b^{-X})]`$ at every width. Its limit is $`13`$ at $`b=7/6`$. Thus positivity and the weights alone permit a limit below the required threshold. Taking $`c`$ arbitrarily close to one brings $`D(7/6,c)`$ arbitrarily close to $`13`$, with the certified gap $`\ln c`$ positive at every fixed choice.

## A test for the first drop using the benchmark scores

Let $`T_j`$ be the integer score of the degree-ten benchmark polynomial, write $`\tau_0=M(P_0)`$, and set $`u_j=G_j/T_j`$. These rational weights need no choice of a target. Measure the smallest ratio on the overlapping windows by

~~~math
 K_X=\min_{X\le m\le2X}
 \frac{(\sum_{k=0}^{X-1}u_{m+k})^2}{\sum_{k=0}^{X-1}u_{m+k}^2},
 \qquad \delta=\ln\tau_0-h .
~~~

If no unit has measure below $`\tau_0`$, then $`K_X=X`$ for $`X\ge4096`$, since all these widths have $`G_j=T_j`$. If any unit has smaller measure, then $`\delta>0`$ and

~~~math
 \limsup_{X\to\infty}K_X\le
             \frac{e^\delta+1}{e^\delta-1}.                         \tag{3}
~~~

Consequently, ruling out a first drop is equivalent to proving that $`K_X`$ is unbounded. Arbitrarily slow growth along a subsequence suffices. More quantitatively, if $`\limsup K_X\ge L>1`$, then every nontorsion algebraic unit has measure at least $`\tau_0(L-1)/(L+1)`$. In particular, $`L=13`$ gives the lower bound $`6\tau_0/7>1.008`$. This condition applies to **every start** at each selected width.

For the proof in the drop case put $`\lambda=e^\delta`$. Uniformly on $`[X,3X]`$, $`\ln u_j=-j\ln\lambda+o(X)`$ by the root limits for both integer scores. Choose any $`1<t<\lambda`$. Use $`z_j=u_j`$ on the truncated interval from (1), and the weights $`w_j=\lambda^j t^{-|j-M|}`$. The proofs of (1) and (2) now hold with $`(b,c)=(\lambda,t)`$. Moreover $`\ln(w_j z_j/(w_M z_M))=-|j-M|\ln t+o(X)`$ on the interval. Thus the central sum in (2) is $`(1-o(1))\Sigma`$. The minimum of the individual window ratios is at most their average with positive weights $`w_m^2 B_m`$. It follows that $`\limsup K_X\le D(\lambda,t)`$ for every such fixed $`t`$. Letting $`t`$ decrease to one gives (3). For the sequence $`u_j=\lambda^{-j}`$ equality holds in the limit, so the constant in (3) is sharp given only the exponential rate. [Equality with the benchmark from width 4096](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

The modular coefficient formula below holds for $`u`$ in place of $`v`$. It identifies each window ratio in $`K_X`$ with the squared modulus of one specified coefficient divided by the mean squared modulus of the $`q`$ coefficients. In particular, proving that this multiple of the mean grows without bound at all starts along one sequence of widths would rule out every first drop. The modular transformation computes the multiple exactly. A lower bound on it using arithmetic properties of the minimizers remains open.

## The finite prime implication

Under the hypothesis $`Y_n(x)\le e^{n/55}`$ the full-width inverse gives a nontorsion unit of degree $`d<n/316`$ and log measure $`H<3/160`$. Testing this unit gives $`\ln G_j\le2d\ln2+jH`$. On $`X\le j<3X`$,

~~~math
 w_j z_j\le\exp(2d\ln2+jH-|j-M|\ln c),\qquad w_M z_M\ge1.
~~~

Take $`c=8/7`$ and $`n\le8X`$. Then $`2d\ln 2<0.03515X`$, using $`\ln2<0.694`$. For $`j\le1.01X`$ we have $`|j-M|\ge(10/7-1.01)X-1`$. As $`\ln(8/7)>2/15`$, the exponent is less than $`-0.001X`$ for $`X\ge100000`$. At $`j=1.99X`$ the exponent is bounded above by $`[0.03515+1.99(3/160)-(1.99-10/7)(2/15)]X<-0.001X`$, and thereafter decreases. The fraction of $`\Sigma`$ omitted in (2) is thus at most $`2X e^{-0.002X}<10^{-4}`$. Also $`(bc)^{-2(L+1)}=(3/4)^{2(L+1)}<10^{-4}`$. Equations (1) and (2) give $`\mathcal R_X(b,c)\le(16807/16)/(1-10^{-4})^2<1051`$. This proves the contrapositive. [Marked unit, degree and log-measure estimates](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

## An exact Fourier coefficient at a modular cusp

Take any prime $`6X+6<q<12X+12`$ and put $`N=3q`$. For $`0\le k<X`$ choose labels $`r_k=1+3k`$. Select a scalar $`a`$ by $`a\equiv1\bmod3`$, $`3a\equiv2\bmod q`$. For each start $`m`$ form the holomorphic weight-two modular form $`\sum_{k=0}^{X-1}v_{m+k} B_{r_k,N}`$ on $`\Gamma_1(N^2)`$. The kernel $`B_{r,N}`$ filters the two divisor indices $`u,\ell`$ of its Fourier terms $`uQ^{u\ell}`$ by $`u\equiv\pm r`$ and $`\ell\equiv\pm1\bmod N`$, with $`Q=e^{2\pi iz}`$.

Apply the scalar and principal-unit transformations of the kernel. Take Apply the scalar and principal-unit transformations of the kernel. q`$ times the coefficient of $`Q^1`$ after transformation. At scalar $`1`$ and nonzero shear $`s=1`$ the result is exactly $`A_m`$. At the chosen scalar $`a`$ and nonzero shear $`s`$, it equals

~~~math
 A_{m,s}=\sum_{k=0}^{X-1}v_{m+k}
        e_q\big((9s)^{-1}(1-a)(1-ar_k)\big),
 \qquad e_q(t)=e^{2\pi i t/q}.
~~~

Indeed $`u=\ell=1`$ is the only divisor pair. The mod-three filters leave just the positive first sign and negative second sign since all labels and scalars equal one modulo three. The earlier transformation formula applies to these labels: it only uses $`0<r_k<N/2`$ and an invertible change of Siegel indices. The frequencies $`(1-a)(1-ar_k)`$ are all distinct modulo $`q`$. As $`s`$ varies, $`(9s)^{-1}`$ runs over the nonzero Fourier parameters. The zero parameter is supplied by the actual scalar-one coefficient $`A_m`$. Finite Fourier orthogonality gives

~~~math
 |A_m|^2+\sum_{s\ne0}|A_{m,s}|^2=qB_m,\qquad
 \frac{\sum_m w_m^2|A_m|^2}
      {\sum_m w_m^2\big(|A_m|^2+\sum_{s\ne0}|A_{m,s}|^2\big)}
     =\mathcal R_X(b,c)/q .
~~~

Both sums in the fraction use $`X\le m\le2X`$. The weighted energy share is $`\mathcal R_X/q`$, and the intensity relative to the mean is $`\mathcal R_X`$. The comparison uses just the coefficient of $`Q=e^{2\pi iz}`$ in the indicated weight-two slash expansions.

For clarity about the local Fourier index, one may lift the determinant-one matrices with rows $`(a,-9qsa)`$ and $`(9qsa^{-1},a^{-1})`$ modulo $`9q^2`$ to $`\mathrm{SL}_2(\mathbb Z)`$. Their first columns give the scaling cusps. If this column is $`(u,v)`$, then $`v`$ is divisible by $`9q`$ and has exactly one factor of $`q`$, while $`u`$ is prime to $`q`$. Conjugating a translation of length $`t`$ gives diagonal entries $`1\pm uvt`$ and lower-left entry $`-v^2t`$. Hence the width on $`\Gamma_1(9q^2)`$ is $`q`$ (the negative sign in the projective group is ruled out by reduction modulo three). The cusp columns have distinct lower coordinates modulo $`9q^2`$ at fixed scalar and distinct upper coordinates modulo $`q`$ between scalars $`1`$ and $`a`$, even allowing a common sign. Within a scalar the upper coordinate fixes the sign. These invariants are preserved by $`\Gamma_1(9q^2)`$. Thus the samples belong to $`q`$ distinct cusps and $`Q`$ has local index $`q`$ at each. [Modularity of the kernels](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#selecting-a-coefficient-by-two-congruences) · [Transformed divisor coefficients](wild-inertia-and-a-cubic-height-bound-for-the-square-torus-ratio.md#a-principal-unit-and-its-transformed-kernels)
