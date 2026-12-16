# Ordinary binary growth from one short inverse at a separated power

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$ and $g=(\ln Y_n)/n$. Suppose that for one positive integer $k$ there are an integer polynomial $W$ of degree $m$ and a nonzero integer $t$ with

~~~math
 (1-x^k)W(x)=t\pmod p,\qquad \|W\|_1\le J,\qquad |t|\le J .
~~~

Here $J\ge2$ is fixed. Set $C_J=128(2J+1)^2\ln J$. If $k>C_Jm$, then along every sequence with $g\to0$ one has

~~~math
             \frac{(k+m)g}{n}\ge\ln2-o_J(1).                          \tag{1}
~~~

In particular, if $k\le An$ for a fixed $A$, every such multiplier has $Y_n\ge e^{c(A,J)n}$ for some $c(A,J)>0$. For $k\le n$, $J\le2^{14}$ and $n\ge256$ the explicit bound is $Y_n>e^{n/55}$.

The observation can also be made beyond the original word. Take $m=O(n)$ and $k\sim n f(n)$, where $f(n)\to\infty$. Then

~~~math
                  \liminf f(n)\frac{\ln Y_n}{n}\ \ge\ \ln2 .          \tag{2}
~~~

For example $f(n)=(\ln n)^{3/2}/(\ln\ln n)^2$ gives an ordinary-support rate of order at least $(\ln\ln n)^2/(\ln n)^{3/2}$ at the original prime. The conclusion also holds for arbitrarily slowly growing $f$. The bound applies when the stated inverse exists at the tested position.

For an unbounded family in the linear-width result, fix $W(T)=2+T+T^3+T^4$ and $t=1$. Each sufficiently large $k$ gives a real root $0<\alpha_k<1$ of $(1-T^k)W(T)-1$, by its values at zero and one. These are distinct algebraic units of bounded Mahler measure, so their degrees are unbounded. For each fixed $k$, primes splitting in the normal closure of $\mathbb Q(\alpha_k)$ have positive density. Among $X<p\le2X$, only $O_{\alpha_k}(\ln X)$ primes can yield order below $n$, since they divide the product of the cyclic resultants through $\lceil\log_2(2X)\rceil$, whose logarithm is $O_{\alpha_k}(\ln^2X)$. Thus the explicit exponent applies at infinitely many primes for each of these units. This takes $p$ large after $k$ is fixed. [Chebotarev's density theorem](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

## The reciprocal factor excludes a distant inverse

Suppose the same equation holds at a reciprocal nontorsion algebraic unit $\alpha$ of degree $d$, with $H=\ln M(\alpha)>0$. At any conjugate $z$ with $|z|\le1$ it gives $|1-z^k|\ge |t|/J$. For $|z|>1$ use the conjugate $1/z$ to obtain $|1-z^k|\ge (|t|/J)|z|^k$. The integral norm of $W(\alpha)$ is nonzero, so multiplication over the conjugates gives

~~~math
 (|t|/J)^d e^{kH}
   \le |N(1-\alpha^k)| \le |t|^d,\qquad kH\le d\ln J.              \tag{3}
~~~

Applying the equation at $\alpha^{-1}$ also gives $W(\alpha^{-1})=-\alpha^k W(\alpha)=t-W(\alpha)$. For nonconstant $W$ the Laurent polynomial

~~~math
                    W(T)+W(T^{-1})-t
~~~

is nonzero, has width $2m$, and has at most $2J+1$ nonzero coefficients. After multiplying by $T^m$ it is divisible by the minimal polynomial of $\alpha$. The coefficient bound for sparse multiples gives $d\le64(2m)(2J+1)^2H$. Together with (3) this forces $k\le C_Jm$. For constant $W$ the equation makes $\alpha^k$ a rational unit, hence equal to $1$ or $-1$, which contradicts nontorsion. [Sparse-multiple bound, equation (1)](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

Now suppose $g\to0$ at eligible primes. The all-prime inverse theorem supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\pmod p$, $d=\deg P=o(n)$ and $H=\ln M(P)\le g+O(e^{-c/g})$. It is reciprocal eventually by Smyth's theorem. By the preceding argument its resultant with $(1-T^k)W(T)-t$ is a nonzero integer when $k>C_Jm$. It is divisible by $p$, and evaluation at the complex roots of $P$ gives

~~~math
          \ln p\le d\ln(3J)+(k+m)H.
~~~

This proves (1). For (2) it is enough to consider subsequences on which $f(n)g$ stays bounded, so $g\to0$ and $k>C_Jm$ eventually. For the explicit claim, $g\le1/55$ would give a reciprocal marked unit with $d\le(\ln p)/12$ and $H<3/160$. Since $m<k\le n$, $J\le2^{14}$ and $\ln p\ge(n-1)\ln2$, the right side is at most $(\ln(3\cdot2^{14})/12)\ln p+3n/80<\ln p$. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Explicit constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

In (2) the word may have growing coefficient one-norm. If $J\ge2$ now varies with $n$, it suffices that $J^2\ln J=o(f(n))$. This still gives $C_Jm<k$ eventually. On any subsequence with $g=O(1/f(n))$, the measured inverse gives $d/n=O(g/\ln(1/g))$, hence $d\ln(3J)=o(n)$. The same resultant proof applies.

## A collision between two ordinary power blocks

Suppose $A(x)=x^k B(x)\ne0$ in $\mathbb F_p$, where $A,B$ are integer polynomials of degree at most $m$ and coefficient one-norm at most a fixed $J\ge2$. Assume

~~~math
       A(T)A(T^{-1})\ne B(T)B(T^{-1})
                     \quad\text{in }\mathbb Z[T,T^{-1}].
~~~

For ordinary binary polynomials this condition holds whenever the two sums use different numbers of bits, by evaluating at one. Both (1) and the positive exponential rate for $k=O(n)$ hold if $k>(1+512J^4\ln J)m$. Equation (2) holds at the same superlinear scale. Here the coefficient constant $3J$ in the resultant estimate improves to $2J$.

Indeed, if $A(\alpha)=\alpha^kB(\alpha)$ at a reciprocal marked unit, the common value is nonzero since a polynomial divisible by the mark vanishes at $x$. Applying the equation also at $\alpha^{-1}$ makes $\alpha$ a root of the displayed Laurent difference. Its width is at most $2m$ and its term count at most $2J^2$. The same sparse-multiple bound gives $d\le512m J^4 H$. At expanding conjugates $|B(z)|=|A(z)|/|z|^k\le J|z|^{m-k}$, and at all others $|B(z)|\le J$. Thus $1\le|N B(\alpha)|\le J^d e^{(m-k)H}$, which would force $k\le(1+512J^4\ln J)m$. The nonzero resultant argument proves the claims. When $m=0$ the nonzero Laurent difference is constant, so the lifted equality is already impossible. The argument strengthens the earlier two-block degree bound by retaining the factor $H$ in the degree estimate. [Reciprocal elimination for separated blocks](../2026-12-14/compressing-many-separated-blocks-in-a-binary-collision.md#a-resultant-for-any-number-of-packets)
