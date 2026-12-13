# Counting primes with small binary support at prescribed orders

Let $n=\lceil\log_2 p\rceil$ and let $Y_p(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in the additive group of the prime field. Write $q$ for the multiplicative order of $x$. There is an absolute $\delta_0>0$ such that, for every fixed $0<\eta<1/2$, the number of pairs $(p,x)$ with $p\le X$ satisfying

```math
  (\log_2p)(\log_2\log_2\log_2 p)\le q\le p^\eta,
                  \qquad Y_p(x)\le p^{\delta_0}
```

is at most $X^{2\eta+o(1)}$. In particular, for every $\epsilon>0$ and $0<\eta<\min(1/2,\epsilon/2)$, the number of such primes is $O_{\epsilon,\eta}(X^\epsilon)$ with the **same** $\delta_0$. For any prescribed $g(p)\to0$ the corresponding count with upper order limit $p^{g(p)}$ is $X^{o(1)}$.

At odd primes the width above is exactly the number of coefficients in a binary polynomial of maximum allowed degree $\lfloor\log_2 p\rfloor$. Supports increase with degree. The displayed test therefore uses the original words and lower order cutoff of the bad-prime formulation. Theorem 4(c) requires the bound through order $p-1$ and allows its growth exponent to depend on $\epsilon$. [Breuillard and Varjú, definition and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## One list of algebraic units for the whole prime interval

Take $X=2^{n-1}$ and $X<p<2X$. Let $b$ be the greatest number of sites in the word on which all binary sums are distinct. A slow reading has $2^b\le Y_p(x)\le p^{\delta_0}$, so $b/n\le\delta_0$. Use the measured-rank theorem with $C=1/\ln2$. Once $\delta_0$ is sufficiently small, its every-prime conclusion supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree at most $3b$ and $\ln M(P)\le C_1 b/n$. Its order hypothesis is $q>Kb$ for an absolute $K$. This follows uniformly from the displayed lower cutoff since $q/n\to\infty$. No exceptional pairs are charged at this step. [Every-prime measured-rank lift and its order hypothesis](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

Every polynomial needed in the interval belongs to the same list of polynomials of degree at most $3\delta_0 n$ and measure at most $\exp(C_1\delta_0)$. The bounded-measure polynomial count puts the size of this list at most $\exp(C_2 n/\ln n)$ for large $n$. Keep only its monic irreducible nontorsion unit polynomials. The constants hereafter may be fixed once $\delta_0$ is fixed. [Bounded-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Counting multiplicative orders

Take a complex root $\alpha$ of a listed polynomial, put $d=\deg P$ and $H=\ln M(P)$. The nonzero integer $N(\alpha^j-1)$ satisfies

```math
                \ln|N(\alpha^j-1)|\le d\ln2+jH\qquad(j\ge1).
```

This follows by bounding each conjugate factor by $2\max(1,|\sigma\alpha|)^j$. If $P(x)=0\bmod p$ and $x^j=1$, evaluation at $x$ defines a surjection $\mathbb Z[\alpha]\to\mathbb F_p$ whose kernel contains $\alpha^j-1$. The kernels are distinct maximal ideals for distinct pairs $(p,x)$. The Chinese remainder theorem shows that the product of their residue field sizes divides the absolute norm, which is the index of the principal ideal in $\mathbb Z[\alpha]$. In particular this counts each root separately even at primes dividing the discriminant of $P$.

Sum over $j\le Q$ and over the list. Writing $L=\ln X$, the number of slow pairs of order at most $Q$ above the lower cutoff is at most

```math
       \exp(C_3 L/\ln L)\left(Q+\frac{Q^2}{L}\right).                 \tag{1}
```

Indeed every such pair is counted at its exact order. The same proof works for the weaker lower condition $q>K\delta_0 n$. Taking $Q=(2X)^\eta$ proves the estimate on each dyadic interval. Summation over the dyads preserves the exponent. For the subpower order assertion, use each fixed positive $\eta$ as an eventual upper bound and then send $\eta$ to zero. This combines the every-prime lift with the subexponential census. The elementary first-moment comparison at a root of unity gives an independent $O(X^{2\eta+\delta}\ln\ln X/\ln X)$ dyadic estimate at threshold $p^\delta$. [Cyclotomic first-moment bound](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

## Exact orders above the square root

For a prescribed list $\mathcal Q\subseteq[1,2X]$ of integers on the dyad, the pair count with eligible order in that list is at most

```math
    \exp(C_4 L/\ln L)
        \sum_{q\in\mathcal Q}\min\left(1+\frac{q}{L},\ 1+\frac Xq\right).           \tag{2}
```

The first term is the norm bound at $j=q$. For the second, $p\equiv1\bmod q$ allows at most $1+X/q$ integers in the interval. At each of those primes a listed polynomial has at most $d$ scalar roots. The extra factor $d=O(L)$ is absorbed into the common exponential factor. Take the better bound separately at each order. In particular one prescribed order per dyad costs at most $X^{1/2+o(1)}$ pairs, and an individual order $q\ge X^{1-\rho}$ costs at most $X^{\rho+o(1)}$. Formula (2) still charges each different order. Large orders varying freely with the prime, including $q=p-1$, are the unresolved part of the bad-prime count.
