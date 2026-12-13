# Which degrees can account for a slow four-subset prime return

Use the balanced four-subset experiment with a random $m$-bit prime. Write $Q$ for its success probability and $b=-(\log Q)/m$ when $Q>0$. Conditional on success, the degrees of the integral factors accounting for its successful scalar roots can be bounded in terms of the *observed* probability. For each fixed $A>0$ put $t=b+C_A\log(2m)/m$ with $C_A$ sufficiently large. Whenever $t$ is sufficiently small, except with conditional probability $O_A(m^{-A})$, each successful root is a reduction of a common nontorsion integral factor, and every such irreducible factor has degree $d$ and logarithmic Mahler measure $H$ satisfying

```math
  2H-C H e^{-c/H}+
        c\frac d m\log\frac{e}{\max(H,d/m)}\le t.                        \qquad (1)
```

Consequently $H\le t/2+Ct e^{-c'/t}$ and $d\le C m t/\log(e/t)$. The latter bound excludes all but a small fraction of the available degrees when a return has small width exponent. Bounds on the log measure at the remaining degrees still determine whether Lehmer's gap is positive. [Experiment and resultant comparison](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md)

## Two rank estimates for the same return

First assign labels independently on the $m$ sites, with probabilities $3/4$ for the unused site and $1/16$ for each of four labels. The two sums to be zero have digits $0,\pm e_1,\pm e_2$. For a fixed irreducible unit $F$ at a root $\alpha$, Fourier inversion uses the character torus of $\mathbb Z[\alpha]^2$. The digit characteristic function is
$\Psi(u,v)=3/4+(\cos(2\pi u)+\cos(2\pi v))/8$. It is nonnegative and is at most $`\exp[-(\|u\|^2+\|v\|^2)]`$ since $`1-\cos(2\pi u)\ge8\|u\|^2`$, where the norm denotes distance to the nearest integer. Thus the two-lane integral is at most the square of the scalar Gaussian-kernel integral over all $m$ consecutive sites. Conditioning on the prescribed four label counts costs $O(m^2)$ by Stirling's bounds.

For every integer $r\ge1$ put $\sigma^2=r/(2\pi^2)$ and $\tau=\sigma e^{-rH}$, and write $D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}$. Before conditioning on counts the negative logarithm of the return probability is at least

```math
       2\frac mr\log(D_\sigma/D_\tau)
            +2\min(d,m/r)\log D_\tau .                                   \qquad (2)
```

Indeed use the scalar Gaussian progression bound twice, retaining its rank. On residues modulo $k=re$, $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$, a progression of length $l$ has rank $\min(l,d/e)$. The sum of these ranks divided by $r$ is $\min(m/r,d)$ since the lengths differ by at most one. Each rank removes a factor $D_\tau$ from the upper bound for the Gaussian relation mass. [Rank in the reflected Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Scalar Gaussian kernel with arbitrary variance](how-often-a-disagreement-mask-has-too-many-returning-signs.md#a-scalar-fourier-bound)

Taking $r$ nearest $1/(2H)$, for small $H$ the first term of (2) is $\ge 2mH-CmH e^{-c/H}$ by Poisson summation, and the second is $\ge c\min(d,mH)\log(e/H)$. Independently take $r=\lceil m/d\rceil$. The $D_\tau$ terms then cancel exactly, giving a lower bound of $2(m/r)\log D_\sigma\ge c d\log(e m/d)$ for every $1\le d\le m$ and every $H$. For the last inequality $m/r\ge d/2$, and $\log D_{\sqrt{r/(2\pi^2)}}\ge c\log(e r)$: this follows from Poisson summation for large $r$ and strict positivity on the finite remaining range.

Fix a large absolute $K$. For $d\le K mH$, the extra term in the first choice of $r$ pays at least $c_K d\log(e/H)$. For $d>K mH$, half the degree bound from the second choice of $r$ covers $2mH$ on taking $K$ large enough. In both cases a specified $F$ has probability at most

```math
 C m^2\exp\left[-m(2H-C H e^{-c/H})
                -c d\log\frac{e}{\max(H,d/m)}\right].                    \qquad (3)
```

## Accounting for all factors

The bounded-measure catalogue has at most $\exp[O(d/\log(2d))]$ candidates at each degree up to any fixed small log-measure cutoff. Retaining half of the degree term in (3) pays for this entire catalogue with a summable residual in $d$, since the logarithm is at least one. Consequently the probability of even one low-measure common factor whose left side of (1) exceeds $t$ is $O(m^2 e^{-mt})$, for a possibly smaller absolute $c$ in (1). The integral factor bound also applies without choosing a scalar root. Above the fixed cutoff the probability of any common factor is $O(m^{C}e^{-c_0m})$ by exposing the support and first signing in the equivalent two-sign test, applying the prescribed-mask atom bound to the second, and conditioning on the four exact counts. The probability of an accidental eligible root is $O(m\log(2m)2^{-m})$ by the same nonzero-resultant charge for fixed input words. Divide these bounds by $Q$, taking $t$ below a sufficiently small absolute constant. This proves (1). [Catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Conditional signing and accidental-prime bounds](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md#transfer-to-the-prime-test)

To invert (1), first $H=O(t)$ for $t$ small, and substituting back gives the claimed exponential remainder in the upper bound on $H$. Write $y=d/m$. If $y\le H$, the degree logarithm is at least $\log(e/(C t))$. If $y>H$, the degree constraint reads $y\log(e/y)\le Ct$, whose inverse gives $y\le C't/\log(e/t)$ by monotonicity on $(0,1]$. Both estimates concern the same factors.

For example, if $h_m$ is the least nontorsion log measure through degree $m$ and $h_m$ is small, summing (3) gives
$Q\le C m^{C}(\exp[-2m h_m+C m h_m e^{-c/h_m}]+e^{-c_0m})$.
The function $2H-C H e^{-c/H}$ is increasing below a small fixed cutoff, and the degree term pays for counting all its factors. This removes the fixed relative loss in the coefficient of $m h_m$. A width-independent positive constant is still needed in the exponent.
