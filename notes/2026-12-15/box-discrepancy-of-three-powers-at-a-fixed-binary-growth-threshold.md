# Box discrepancy of three powers at a fixed binary growth threshold

Let $n=\lceil\log_2 p\rceil$, and let $K_n(p,x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. There is an absolute $C$ and a set of primes of relative natural density one with the following property. At every sufficiently large prime in the set, suppose $x$ has multiplicative order at least $n$ and $K_n(p,x)<e^{n/16}$. Take any three distinct integer positions $i<j<k$ of span $T=k-i$. Let $\rho$ be the minimum of $\prod_{s=1}^3\max(1,|h_s|)$ over nonzero integer solutions of

~~~math
                  h_1x^i+h_2x^j+h_3x^k=0\pmod p .
~~~

Let $D$ be the supremum over axis-parallel boxes in $[0,1)^3$ of the absolute difference between the box volume and the proportion of the $p$ points $([tx^i]_p,[tx^j]_p,[tx^k]_p)/p$ in the box. Here $[a]_p$ is the least nonnegative residue. Put $E_p=\exp(C\log p/\log\log p)$. Uniformly in all these choices,

~~~math
              \rho\ge \frac{p}{(1+T)^3 E_p},\qquad
              D\le \frac{(1+T)^3 E_p}{p}.                         \tag{1}
~~~

In particular every triple of span $p^{o(1)}$ has discrepancy at most $p^{-1+o(1)}$, including unevenly spaced triples outside the original word. For each fixed $\delta>0$, finding a triple in the original word with discrepancy at least $p^{-1+\delta}$ certifies $K_n(p,x)\ge e^{n/16}$ at these primes when the order is at least $n$. The earlier result for equally spaced positions gives growing dimensions along sequences with subpower support. For arbitrary triples in the original word the earlier discrepancy bound has a factor equal to the effective support. Here the subpower loss holds already at the fixed ordinary growth threshold $1/16$. [Equally spaced projections](../2026-12-09/how-evenly-the-short-powers-of-a-slow-multiplier-sample-boxes.md) · [Three original positions and effective support](../2026-12-11/three-fourier-phases-at-high-order-multipliers-with-small-binary-support.md)

## Counting possible congruences

On $X<p\le2X$ put $Q=\log X$ and $L=\log Q$. Every $x$ as above reduces a root of a monic irreducible reciprocal polynomial $P$ of degree $d<n$ with nontorsion unit roots and $H=\log M(P)<7/25$. Over the entire dyad there are at most $\exp(C_0 Q/L)$ possible $P$. [All-prime lift at the fixed threshold](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Each such $P$ is coprime to every nonzero integer polynomial with at most three terms. Indeed a unit satisfying a binomial has a rational unit power and hence is torsion. For a trinomial $a+b\alpha^u+c\alpha^v=0$ with $0<u<v$ and $abc\ne0$, use the same identity at the conjugate $\alpha^{-1}$. Multiplication gives $\alpha^u+\alpha^{-u}=(c^2-a^2-b^2)/(ab)$, a rational algebraic integer. Its absolute value is at least three since $\alpha$ is nontorsion. The field $F=\mathbb Q(\alpha^u)$ is then real quadratic. With $e=[\mathbb Q(\alpha):F]$, the relative norm $w$ of $\alpha$ satisfies $w^u=\alpha^{ue}$. It has rational norm one by reciprocity. Its trace has absolute value at least three, so $M(w)\ge(3+\sqrt5)/2$. The power identity gives $h(w)=e h(\alpha)$ for the absolute logarithmic Weil height, hence $M(w)=M(P)$, contradicting $H<7/25$. [Reciprocal trinomial bound](../2026-12-11/three-fourier-phases-at-high-order-multipliers-with-small-binary-support.md#the-cost-in-mahler-measure-of-any-trinomial)

Subtract $i$ from all three positions. For a span cap $S\ge2$ there are $O(S^2)$ choices for the two resulting positive exponents. Up to height $1\le Y\le X$ there are $O(Y(1+\log Y)^2)$ coefficient vectors. This follows by summing $\lfloor Y/(ab)\rfloor$ over $1\le a\le Y$, $1\le b\le Y/a$, and allowing both signs and zero coordinates at constant cost. Each nonzero vector defines a polynomial $W$ of degree at most $S$ with coefficient sum in absolute values at most $3Y$. Its nonzero resultant with $P$ satisfies

~~~math
          \log|\mathop{\mathrm{Res}}(P,W)|
                 \le d\log(3Y)+SH\ll Q^2+S .
~~~

Every prime at which both polynomials vanish at the same residue divides this integer. Thus the number of primes hit in the dyad, allowing all the listed $P$, positions and coefficient choices, is at most

~~~math
       \exp(C_0 Q/L)\,Y(1+S)^3(1+Q)^3\,O(1).
~~~

Take $Y=X\exp(-A Q/L)/(1+S)^3$ with $A>C_0+3$. When $Y<1$ there are no tests. Union over the powers of two $S$ from two to the first power of two above $2X$. This discards $O(X\exp(-Q/L)/Q)$ primes, a vanishing fraction by the prime number theorem. At a surviving prime use the smallest cap at least $T$, and absorb the dyadic factors by increasing $C$. For $T>2X$ the lower bound is already at most one. Summation over dyadic prime intervals gives the claimed relative natural density.

## From congruences to boxes

On the grid $\mathbb F_p/p$ the normalized Fourier coefficient of an interval at a centered frequency $h$ has magnitude at most $1/\max(1,|h|)$, by the finite geometric sum. Its mean differs from the interval length by at most $1/p$ for half-open intervals. Character orthogonality bounds $D$ by $3/p$ plus the sum of the reciprocal coefficient products over nonzero centered solutions of the congruence.

Fix the nonzero coordinates and their signs. Group their absolute values into dyadic intervals $[H_s,2H_s)$, and write $V=\prod_s H_s$. An occupied block has $8V\ge\rho$. Divide its integer sides into dyadic subintervals with product of lengths the smaller of $V$ and the largest power of two strictly less than $\rho$ when $\rho>1$. Such lengths exist since every $H_s$ is a power of two. Within a subbox, two distinct solutions would give a difference of product height strictly less than $\rho$. Thus there are $O(V/\rho)$ solutions, including at $\rho=1$ by counting individual grid points. The block contributes $O(1/\rho)$ to the Fourier bound. There are $O((1+\log p)^3)$ blocks over all supports and signs. This proves (1) after increasing $C$ once more. The three-coordinate count leaves open the existence of an exceptional multiplier with nearly uniform three-coordinate projections. [Zaremba index bound, Theorem 1.52](https://www.math.unipd.it/~alvise/PHD_2024/LEZIONI/MONTECARLO/PDF_MONTECARLO/DICK_Lattice%20Rules.pdf#page=58)
