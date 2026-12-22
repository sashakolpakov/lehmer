# The time to cover the prime cycle and its Abel limit

Fix an integer $\ell\ge68$. At each $n$-bit prime $p$ take $m=\ell n$, $x$ of order at least $m$ and

~~~math
     A=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
     K(p,x)=\min\{q\ge1:qA=\mathbb F_p\}.
~~~

Here $qA$ consists of sums of $q$ independent elements of $A$. Thus $K$ is the least digit cap giving every residue. Use the maximum $`K_n`$ over these inputs, or one for an empty list.

## The two possible growth rates

For a nontorsion algebraic unit $\alpha$ write $H=\ln M(\alpha)$, $d=\deg\alpha$ and $\nu$ for the number of conjugates on the unit circle, counting both members of a complex pair. Set

~~~math
        s=\sup_\alpha \frac{(\ln2-\ell H)_+}{d}.
~~~

If $s>0$ only finitely many units attain it, and we set $\kappa$ equal to the least $\nu/d$ among them. Indeed every score at least $s/2$ has bounded degree and measure, hence there are only finitely many such polynomials by the coefficient bounds. The supremum is then a maximum. Set $\kappa=0$ if $s=0$.

**Theorem.** With constants depending only on $\ell$,

~~~math
 \boxed{\begin{aligned}
    s=0&\quad\Longrightarrow\quad K_n\le\lceil256\ln(8m)\rceil,
    \\ s>0&\quad\Longrightarrow\quad
              \ln K_n=sn-\kappa\ln n+O_\ell(1).
 \end{aligned}}                                                       \tag{1}
~~~

The alternatives also hold if the maximum is restricted to order greater than $p^{1/3}$ as well as at least $m$. In the second case at a positive proportion of all $n$-bit primes some such multiplier realizes the second line up to the bounded error, for every sufficiently large $n$.

## Reduction to finitely many polynomials at a positive rate

If $qA$ is proper and $q\ge256\ln(8m)$, the [logarithmic coverage estimate (7)–(8)](../2026-12-20/an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#full-coverage-with-a-logarithmic-number-of-copies) gives a nontorsion unit $\alpha$ reducing to $x$ with

~~~math
      mH<\ln p,\qquad
      d\le\frac{\ln p}{\ln((q+1)/(128\ln(8m)))} .                    \tag{2}
~~~

For the degree use that the minimal polynomial is a factor of the polynomial at the last equal pair there. This proves the first line of (1). In particular, for any fixed $c>0$ all $K(p,x)>e^{cn}$ are accounted for by a fixed finite list, by taking $q=K(p,x)-1$ in (2) for large $n$.

## Every fixed source

Fix one such unit with $`\ell H<\ln2`$. At every reduction to an $n$-bit prime, for large $n$,

~~~math
     \boxed{\displaystyle
          K(p,x)\asymp_{\alpha,\ell}(p e^{-mH}m^{-\nu})^{1/d}.}       \tag{3}
~~~

The order is at least $m$ since the nonzero norms of $\alpha^i-1$ for $`1\le i<m`$ have magnitude at most $`2^d e^{mH}<p`$. Binary readings reduce injectively since the nonzero norms of differences are at most $`m^d e^{mH}<p`$. Write $V=e^{mH}m^\nu$. The [native bounds (6)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) give $`|A|\asymp_\alpha V`$ and $`|qA|\ll_\alpha q^d V`$ for every $q$ by reduction. The latter inequality at coverage gives the lower bound in (3).

Conversely the [power law through the last proper set (7)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-power-law-up-to-the-last-proper-sumset) gives $`p>|qA|\gg_\alpha q^d |A|`$ for $q=K(p,x)-1$. This gives the upper bound. Thus for this fixed source

~~~math
          \ln K(p,x)=\frac{\ln2-\ell H}{d}n-\frac{\nu}{d}\ln n
                                +O_{\alpha,\ell}(1).                 \tag{4}
~~~

For the fixed maximizing source with least $\nu/d$ a positive proportion of primes at every large bit length have a root by the prime ideal theorem in its field. The norm product through $2^{n/3}$ in the [order estimate](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) excludes only $2^{2n/3+o(n)}$ primes. This proves the lower bound in (1). All maximizing inputs now have $\ln K(p,x)>sn/2$ eventually, so the finite list from (2) applies. Maximizing (4) on that list proves (1).

## What the two Abel coefficients measure

With $`F(z)=\sum_{n\ge1}(\ln K_n)z^n`$ for $`|z|<1`$, one has

~~~math
 \begin{aligned}
     \lim_{z\uparrow1}(1-z)^2 F(z)&=s,
     \\ \lim_{z\uparrow1}
         \frac{1-z}{\ln(1/(1-z))}
            \left(F(z)-\frac{sz}{(1-z)^2}\right)&=-\kappa .
 \end{aligned}                                                       \tag{5}
~~~

Indeed $`(1-z)\sum_{n\ge1}z^n\ln n=\ln(1/(1-z))+O(1)`$ by subtracting consecutive coefficients and using $\ln(n/(n-1))=1/n+O(n^{-2})$. Apply (1), with $`\ln K_n=O_\ell(\ln\ln(3n))=o(\ln n)`$ when $s=0$.

In particular, a zero lower limit in the first line for one $\ell$ would force at most logarithmic coverage at every length and prove the uniform gap. Conversely any positive gap gives this for all sufficiently large fixed $\ell$. The [ordinary binary inverse bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and fixed-unit embedding boxes give the corresponding equivalence with uniform exponential growth. The unresolved part is vanishing at a fixed $\ell$.
