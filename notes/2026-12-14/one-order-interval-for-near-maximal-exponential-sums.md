# One multiplicative-order interval suffices for near-maximal exponential sums

For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$. For $x\in\mathbb F_p^\times$ of multiplicative order $r$, write

```math
 N(p,x)=\#\left\{\xi\in\mathbb F_p:
    \left|\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)\right|\ge a-1\right\}.
```

The following two estimates have **the same set of admissible exponents** $c>0$.

1. At every sufficiently large prime, $N(p,x)\le p e^{-ca}$ for every $x$ with $r\ge n$.
2. On a set of primes of natural density one among primes, $N(p,x)\le p e^{-ca}$ for every $x$ with $\sqrt p<r\le(p-1)/2$ at all sufficiently large primes of that set.

In particular, a uniform positive exponent in the one specified interval solves the full problem. The interval still has an open uniform estimate. For the lower range, every sufficiently large prime already satisfies $N(p,x)\le p(5/6)^a$ whenever $n\le r$ and $\varphi(r)\le 2n\ln2/\ln(6/5)$. This includes every eligible order up to $7.6n$. [Proof at small totient](near-maximal-frequency-counts-at-orders-with-small-totient.md)

## How a failed exponent gives a fixed polynomial

We use (B2) of the supplied manuscript *Near-maximal exponential sums modulo a prime — consolidated work* (14 December 2026). At $a\ge512$, a violation for $0<c\le\ln(6/5)$ gives a monic irreducible polynomial $P$ of degree $d$, constant term one and a root $x$ modulo $p$, with $0<H=\ln M(P)<c$. Here $M(P)$ is the product of $\max(1,|z|)$ over its complex roots. The statement and the underlying Fourier bound are recorded in the companion note. The following argument fixes this one $P$ and then varies the prime. [Precise obstruction and Fourier estimate](near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

For every sufficiently large prime $\ell$ and each root $z$ of this fixed $P$ modulo $\ell$, the width $a_\ell=\lfloor\log_2\lceil\log_2\ell\rceil\rfloor$ satisfies

```math
 \frac{N(\ell,z)}{\ell}\ge C_P\,a_\ell^{-s/2}\exp(-H a_\ell),             \tag{1}
```

where $s$ counts the complex roots of modulus one. To see this, lift the first $d$ phases $\xi z^j/\ell$ to $[0,1)$ and extend them by the recurrence $P$. Monicity makes their reductions modulo one the required phases. Express the real lifts in the basis $\alpha_i^j$ of solutions, where the $\alpha_i$ are the distinct roots of $P$. The initial lifts are bounded, so the coefficients lie in a fixed box depending only on $P$. Put $B_i=(\sum_{j<a_\ell}|\alpha_i|^{2j})^{1/2}$, starting the sum at zero. Partition each real coefficient coordinate into intervals of length $1/(20dB_i)$, using two coordinates per complex pair. The number of boxes is $O_P(\prod_i B_i)$, and $\prod_i B_i=O_P(a_\ell^{s/2}\exp(Ha_\ell))$. Two lifts in the same box have a difference with Euclidean norm at most $\sqrt2/20$ on the whole prefix. The cosine inequality $\cos(2\pi t)\ge1-2\pi^2t^2$ puts their frequency difference in the counted set. Subtracting one fixed frequency from every member of the largest box proves (1). This is the fixed-polynomial box argument of Section 6 of the supplied manuscript.

## Putting roots in the order interval

More generally fix an integer $m\ge1$ and a real $B>0$. Take a root $\alpha$ of $P$, the number field $K=\mathbb Q(\alpha)$, and $E=K(\zeta_m,\alpha^{1/m})$. Write $e=[E:K]\le m\varphi(m)$. For $m=2$ this just adjoins a square root. Apart from finitely many primes, a degree-one prime of $E$ over $\ell$ gives a root $z$ of $P$ in $\mathbb F_\ell$, a solution of $y^m=z$ in that field, and a primitive $`m`$th root of unity there. Thus $m\mid\ell-1$ and the order of $z$ divides $(\ell-1)/m$. At most $e$ degree-one primes of $E$ give the same pair $(\ell,z)$, since away from the index of $\mathbb Z[\alpha]$ each such root specifies a unique degree-one prime of $K$.

For every integer $j\ge1$, the nonzero integer $`R_j=|\mathop{\mathrm{Res}}(P,T^j-1)|`$ satisfies $\ln R_j\le d\ln2+jH$. If $h$ different roots of $P$ modulo $\ell$ have order exactly $j$, then $\ell^h\mid R_j$. For instance multiplication by $T^j-1$ on $\mathbb Z[T]/(P)$ has nullity at least $h$ modulo $\ell$ by polynomial gcd, so its determinant has this divisibility. Each root can be charged once, at its exact order. Therefore, with all rational primes $\ell\le X$ and $T=\lfloor B\sqrt X\rfloor$, the total weight $\ln\ell$ of the degree-one primes of $E$ whose marked roots have order at most $B\sqrt\ell$ is bounded by

```math
 e\sum_{j=1}^T\ln R_j+O_E(1)
 \le e\left(dT\ln2+\frac{H T(T+1)}2\right)+O_E(1).                    \tag{2}
```

The prime ideal theorem for the fixed field $E$ gives total degree-one weight $X+o_E(X)$ up to $X$. Prime ideals of residue degree at least two contribute $O_E(\sqrt X\ln X)$. Hence whenever $eB^2H<2$, a positive lower proportion of the degree-one weight comes from roots with

```math
                      B\sqrt\ell<\mathop{\mathrm{ord}}_\ell(z)
                                   \le(\ell-1)/m.                        \tag{3}
```

There are at most $[E:\mathbb Q]$ degree-one primes above any rational prime, so these roots occur at a positive lower proportion of rational primes as well. In each interval $(X,2X]$ the same proof uses $T=\lfloor B\sqrt{2X}\rfloor$ and leaves positive lower proportion whenever $eB^2H<1$. Only the fixed-field prime ideal theorem enters this count. A uniform field discriminant estimate is unnecessary because the prime grows after $P$ has been fixed.

## Equality of the admissible exponents

Take $m=2$, $B=1$. Every $P$ supplied by (B2) has $eH\le2H<2\ln(6/5)<1$. Thus a positive proportion of primes in every sufficiently large dyad has a root in (3). On these roots (1) exceeds $\exp(-ca_\ell)$ for all sufficiently large $\ell$, since $H<c$ and $P$ is fixed. A uniform upper bound on a density-one set in the order interval rules out this possibility. This proves the reverse implication for every $c\le\ln(6/5)$. The forward implication follows from $\sqrt p\ge n$ for large $p$.

There is even a fixed source ruling out every $c\ge\ln(6/5)$ in both statements. Let $Q(v)=v^5+v^4-5v^3-5v^2+4v+3$. Its signs at $-2,-3/2,-1,0,1,2,61/30$ are respectively negative, positive, negative, positive, negative, negative, positive. Four roots therefore lie strictly between $-2$ and $2$, and the fifth lies strictly between $2$ and $6/5+5/6$. The monic integral polynomial $T^5Q(T+T^{-1})$ has just one root outside the unit circle, of modulus between one and $6/5$. Its irreducible factor has $0<H<\ln(6/5)$, so (1)–(3) apply. This completes the comparison for all $c>0$.

For any other fixed $B,m$, the existence of some positive exponent on (3) likewise implies the existence of some positive exponent for all orders. Indeed a failure of the full positivity assertion supplies $P$ with $H$ arbitrarily small by (B2). One may impose both $H<c$ and $m\varphi(m)B^2H<1$ before counting primes. The independent-phase theorem gives equality of the numerical optimal exponents for every fixed $m$, even with the lower cutoff $p^{1/2+\eta(p)}$ for any prescribed $\eta(p)\ge0$ tending to zero. Indeed fix a source $P$ with $0<H<\ln(6/5)$. Every root of $P$ modulo a sufficiently large prime $\ell$ has order at least $n_\ell=\lceil\log_2\ell\rceil$, since a smaller order $j$ would imply $\ell\le R_j\le2^d e^{jH}<\ell$. On the density-one prime set from the independent-phase theorem, all eligible multipliers up to that cutoff have $N(\ell,z)/\ell=\exp(-\tfrac12 a_\ell\ln a_\ell+O(a_\ell))$. This contradicts (1) at every reduction of the fixed $P$ for all sufficiently large $\ell$. The positive proportion of primes carrying degree-one primes of $E$ therefore still gives roots above the new cutoff and at most $(\ell-1)/m$. The same applies to the explicit degree-ten source above. This proves equality of the admissible exponents. Any fixed multiple $B\sqrt p$ lies below a cutoff of this form. [Density-one independent-phase estimate](the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md)

There is also an elementary all-prime criterion with an upper endpoint of growing index. One can test the same exponent only on $\exp((\ln p)^{1/4})<r\le(p-1)/(\ln p)^{1/4}$. Its proof counts prime divisors of polynomial values and produces infinitely many primes for each fixed source. The density-one qualification above uses the stronger prime count and applies to its own order interval. [Elementary order interval with two moving cutoffs](large-orders-of-growing-index-for-reductions-of-a-fixed-unit.md)

## A narrower interval using the previous high-order result

For a fixed $0<\theta<1$ and integer $m\ge1$, one can also test **existence** of a positive exponent just on $p^\theta<r\le(p-1)/m$. This assertion uses the earlier research result on placing small-measure units at orders above any fixed power. The square-root interval above has an independent proof.

Indeed if full positivity fails, (B2) supplies nontorsion units of arbitrarily small positive logarithmic measure. Fix $\theta<\theta'<1$. The earlier finite-list result, applied with the fixed splitting requirement $\mathbb Q(\zeta_m)$, then gives a finite list of units of $H<c/(2m)$ such that on a positive lower dyadic proportion of primes $p\equiv1\bmod m$ some listed unit reduces to $z$ of order $>p^{\theta'}$. The residue $x=z^m$ has order greater than $p^{\theta'}/m>p^\theta$ and at most $(p-1)/m$. Its characteristic-zero source is the $`m`$th power of one unit on the fixed list. Its logarithmic measure is at most $mH<c/2$, by the conjugate product formula. Apply (1) to each of the finitely many resulting minimal polynomials. This violates the proposed exponent $c$ on a positive lower dyadic proportion of primes. The fixed parameters may for instance be $\theta=99/100$ and $m=2$. The argument gives an equivalence of positivity and leaves the actual pointwise upper bound in this narrower interval open. [Earlier finite-list result and splitting requirement](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes)
