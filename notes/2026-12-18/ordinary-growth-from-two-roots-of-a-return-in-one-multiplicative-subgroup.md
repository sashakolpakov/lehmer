# Ordinary growth from two roots of a return in one multiplicative subgroup

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $F=U-V$ the difference of two independent fair binary polynomials of degree below $n$. Write $Y_n(x)$ for the number of ordinary binary sums at $x\in\mathbb F_p^\times$ and $C_n(x)=\Pr(F(x)=0)$. The collision entropy $-\ln C_n(x)$ is a lower bound for $\ln Y_n(x)$ by Cauchy–Schwarz.

Suppose $`r=\mathop{\mathrm{ord}}_p(x)`$ lies between $\sqrt p$ and $p^{3/5}$. Given a return $F(x)=0$, let $\eta$ be the probability that $F\ne0$ has another root $y\in\langle x\rangle$ such that

```math
 x^a y^b\ne1\qquad(0<\max(|a|,|b|)\le n^7).
```

The second root may vary with the returning word. On a density-one set of primes, uniformly in all these multipliers,

```math
               -\ln C_n(x)\ \ge\ \tfrac1{10}\ln p+\ln\eta-O(\ln n)
               \qquad(\eta>0).
```

In particular $\eta=p^{-o(1)}$ gives $Y_n(x)\ge p^{1/10-o(1)}$ at the original multiplier. Two roots suffice, wherever they lie in the subgroup. The condition is a test on the ordinary word at the given prime. It also applies when all the returning words share a reciprocal factor. [Earlier estimate using many roots in one segment](../2026-12-09/the-multiplicative-structure-of-the-roots-of-one-actual-binary-collision.md)

## A finite inequality for any fixed number of roots

Fix $k\ge2$ and put $L=n^{k(k+1)+1}$. For an integer $B$ with $1\le B\le p$ call a word qualifying if it is nonzero and has nonzero scalar roots $y_1=x,y_2,\ldots,y_k$ with these properties:

1. There is no nonzero integer vector $v$ with $\lVert v\rVert_\infty\le L$ and $\prod_i y_i^{v_i}=1$.
2. There is such a nonzero vector with $\lVert v\rVert_\infty\le B$.

Let $\eta$ be the conditional probability of qualifying given $F(x)=0$, including the identical word pair in the conditioning event. Outside $O_k(X/(\ln X)^2)$ primes per dyad $X<p\le2X$, simultaneously for all $x$, all $B$, and all $\eta>0$ so obtained,

```math
             -\ln C_n(x)\ge \ln p-(k+1)\ln(2B)+\ln\eta-O_k(\ln n).
```

If the selected roots generate a group of order at most $r$, use $B=\lfloor r^{1/k}\rfloor$. The $(B+1)^k>r$ exponent tuples in the cube $[0,B]^k$ have two equal products, proving property 2. Thus $r\le p^\rho$ gives a coefficient $1-(1+1/k)\rho$ in front of $\ln p$. The initial assertion takes $k=2$. This proves growth for the indicated fraction of returns. A lower bound on that fraction for all multipliers in the order interval remains open.

## Why a genuine relation between word roots has small coefficients

Trim the initial zero coefficients of a nonzero $F$ and normalize its leading sign. The resulting monic signed polynomial $W$ has constant term $\pm1$. Its roots are units of modulus at most two in every complex embedding, by leading-term dominance. Choose any $k$ roots $\alpha_1,\ldots,\alpha_k$ and write $K=\mathbb Q(\alpha_1,\ldots,\alpha_k)$, of degree $D\le n^k$. If they are multiplicatively dependent, there is a nonzero exact relation with exponents of magnitude at most $L$ for sufficiently large $n$, uniformly over $W$.

Indeed use the logarithms of the archimedean absolute values of the units of $K$, including all $D$ embeddings. The norm $\lVert v\rVert_1/(2D)$ on the log vectors gives the absolute logarithmic Weil height $h$, and the kernel consists of roots of unity. The unit logarithms form a lattice by Dirichlet's unit theorem. Every nonzero lattice vector has height at least $\delta=c/(n^k(\ln(3n^k))^3)$ with an absolute $c>0$, by Voutier's height bound, including bounded degrees. The chosen vectors have height at most $\ln2$ and span a real space of dimension at most $k-1$ under the dependence hypothesis. In a norm ball of radius $kJ\ln2$ in that space there are at most $(1+2kJ\ln2/\delta)^{k-1}$ lattice points, by packing disjoint open balls of radius $\delta/2$. Taking an integer $J\asymp_k \delta^{-(k-1)}$ with sufficiently large constant makes this number smaller than $(J+1)^k$. Two exponent tuples from $[0,J]^k$ therefore have the same log vector. Their quotient is a root of unity in $K$. Its order $s$ satisfies $\varphi(s)\le D$ and $s\le2\varphi(s)^2\le2n^{2k}$ by the prime-power formula for $\varphi$. Multiplying the difference vector by $s$ gives an exact relation with norm $O_k(n^{k(k-1)+2k}(\ln n)^{3(k-1)})\le L$ eventually. [Voutier's lower bound, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Counting primes of new relations for one word

For a fixed nonzero vector $v$ with $\lVert v\rVert_\infty\le B$ form the product over all ordered $k$-tuples of complex roots of $W$ of the nonzero values $\prod_i\alpha_i^{v_i}-1$, omitting exact zeros. The product, with value one if empty, is a nonzero rational integer by integrality and Galois invariance. The same modulus bound of two applies to the inverses by reversing $W$. The log absolute value of the product is therefore $O_k(n^k B)$.

Fix a place over $p$ in a splitting field of $W$. Every scalar root of $W\bmod p$ has a lift among the roots at this same place since $W$ is monic. Any lifts of a tuple satisfying property 1 are multiplicatively independent by the preceding bound. The vector in property 2 then supplies a nonzero factor divisible at this place. Thus $p$ divides one of the displayed integers. The bound for one word on the number of dyadic primes with any qualifying tuple anywhere among its roots is $O_k(n^k B^{k+1}/\ln X)$, by summing over at most $(2B+1)^k$ vectors. The zero word never qualifies.

Average this count over the common word law at each of the at most two widths in a dyad. For each power-of-two budget $B$, outside $O_k(X/(n^3\ln X))$ primes the probability that a word has any such tuple is at most $n^{k+3}B^{k+1}/X$, by Markov's inequality. Union over the $O(n)$ dyadic budgets through the next power of two above $2X$. For any integer budget round up to the next dyadic one. At every retained prime the probability $\eta C_n(x)$ is bounded by the unconditioned exceptional-word probability, uniformly in $x$. Taking logarithms proves the result.

For a common-root version, suppose a single tuple satisfying properties 1 and 2 consists of roots of every nonzero word returning at $x$. The qualifying probability before conditioning is at least $C_n(x)-2^{-n}$. In the positive range $r\le p^\rho$, $\rho<k/(k+1)$, this gives directly $Y_n(x)\ge p^{1-(1+1/k)\rho}/n^{O_k(1)}$. The test does not require factoring the returning polynomials in characteristic zero.

## A single subgroup test for reciprocal factors

Suppose instead that a nonzero returning $F$ has a monic irreducible reciprocal nontorsion factor $P$ over the integers with $P(x)=0\bmod p$. Assume distinct complex roots of $P$ have no root-of-unity quotient. If $\langle x\rangle$ contains a second scalar root of $P$ outside $`\{x,x^{-1},1,-1\}`$, the same $k=2$ bound applies to the conditional fraction of words with this property. Here one may omit the entire $n^7$ test. Choose the two lifts in this particular $P$ at the same place. They have the same positive absolute height. A multiplicative dependence forces equal absolute exponents after taking heights, so their quotient or product is torsion. The root-quotient hypothesis and reciprocity then make them identical or inverse, both excluded by reduction. Thus every relation supplied by the subgroup at this pair contributes to the nonzero product in the prime count. This proof also allows the factor $P$ to vary with the word.

In particular let $P$ be a common such factor of all nonzero returning words and let $`r=\mathop{\mathrm{ord}}_p(x)>2`$. The number of nontrivial inverse pairs of its roots in $\langle x\rangle$ is half the degree of

```math
 \gcd\left(P\bmod p,\ (T^r-1)/\gcd(T^r-1,T^2-1)\right).
```

Indeed $r\mid p-1$ so the second polynomial splits into distinct linear factors. A gcd of degree at least four gives $Y_n(x)\ge p/r^{3/2}n^{-O(1)}$ on the stated primes. When $P$ is a Salem polynomial, degree at least $2k$ in this same gcd gives $Y_n(x)\ge p/r^{1+1/k}n^{-O_k(1)}$. Choose one root from each of $k$ inverse pairs, with $x$ among them. The native lifts are multiplicatively independent, since one can send any specified member to the expanding Salem root while the other members go to the unit circle. Thus property 2 alone again suffices in the prime count. This lower bound measures growth at $x$ itself. [Independence of Salem reciprocal pairs and growth at mixed products](../2026-12-16/binary-subset-growth-at-products-of-distinct-salem-conjugates.md)
