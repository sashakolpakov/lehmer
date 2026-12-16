# The first slope between two adjacent blocks of cyclic powers

For an odd prime $p$, put $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2n\rfloor$ and $Q=\ln p$. Let $S_m(x)$ be the ordinary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Retain $x\in\mathbb F_p^\times$ with $\operatorname{ord}_p(x)\ge n$ and $|S_b(x)|\le e^{b/4}$. Put

~~~math
 q=b,\qquad A=qn^2,\qquad B=2A+1,\qquad
 D_m=q(S_m(x)-S_m(x)),\qquad u_m=Ax^m/B.
~~~

Here $qD$ means the sumset of $q$ copies of $D$. Write $D_m^*=D_m\setminus\{0\}$, and let $m_{\rm hit}$ be the first width with $u_m\in D_m^*/D_m^*$. Let $m_{\rm all}$ be the first width with $D_m^*/D_m^*=\mathbb F_p^\times$. The integers $A,B$ are units modulo every sufficiently large $p$.

The short binary collision marks a nontorsion algebraic unit $\alpha$ at $x$. Write $d$ for its degree and $H=\ln M(\alpha)$. Uniformly on the retained inputs, for all sufficiently large primes,

~~~math
 \frac{Q-d\ln((A+B)qn^2)}{2H}+\frac12
 \ \le\ m_{\rm hit}\ \le\ m_{\rm all}\ \le\
                  \left\lceil\frac{Q}{2H}\right\rceil .                 \tag{1}
~~~

Thus two adjacent blocks detect $H$ to relative error $O(d\ln n/Q)$ using just one prescribed slope per width.

## Separation in the number field

Fix any nontorsion algebraic unit $\alpha$, $m,q\ge1$ and positive coprime integers $A,B$ with $A\ge qm$ and $B-A\ge qm$. Each digit block takes values in $qS_m(\alpha)$. For any number $k$ of consecutive blocks, the map

~~~math
 (t_0,\ldots,t_{k-1})\longmapsto
           \sum_{j=0}^{k-1}(A\alpha^m/B)^jt_j
~~~

is injective on tuples of block values. To prove this, subtract two different tuples and strip off the initial equal entries. Call the remaining differences $v_0,\ldots,v_h$, with $v_0\ne0$. Each is a polynomial of degree below $m$ in $\alpha$ whose coefficients have absolute value at most $q$. A vanishing sum, after clearing denominators, gives $B^h v_0\in A\mathbb Z[\alpha]$. Coprimality implies $z=v_0/A\in\mathbb Z[\alpha]$.

At an embedding sending $\alpha$ to $a$ with $|a|>1$, the first block gives $|\sigma z|\le(qm/A)|a|^{m-1}\le |a|^{m-1}$. For $|a|\le1$, the remaining blocks give

~~~math
 |\sigma z|\le \frac{|a|^m}{B}\sum_{j=1}^{h}(A/B)^{j-1}qm
              \le |a|^m\,\frac{qm}{B-A}\le |a|^m .
~~~

Since $\alpha$ is a unit, the product of the two bounds over all embeddings is $e^{-H}<1$. This contradicts the nonzero integral norm of $z$.

## The collision width

A signed difference of two different binary words of width $b$ marks a monic irreducible factor $P$ with $P(x)=0\bmod p$. At all sufficiently large retained primes the factor is nontorsion and unique across those differences, with $d<b$ and $0<H\le(\ln2)/2$. A signed polynomial vanishing at its root $\alpha$ has coefficient one-norm $s\le b$ and nonzero constant term after removal of an initial monomial. The all-width digit estimate gives $|qS_m(\alpha)|\ge e^{mH}$ since $q\ge s-2$. Also $H\gg(\ln(3b))^{-3}$ uniformly by the degree-height bound. [The marked factor and height bounds](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies) · [Uniqueness of the mark](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [All-width digit estimate](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md)

Suppose $m\le n^2$ and $u_m=w(x)/v(x)$ with $w(x),v(x)\in D_m^*$. Choose signed representatives with coefficients of absolute value at most $q$ and degree below $m$. Their values at $\alpha$ are nonzero since they reduce to nonzero residues at $x$. The preceding separation theorem gives $Bw(\alpha)-A\alpha^m v(\alpha)\ne0$. Its integral norm is divisible by $p$. Bounding each conjugate by $(A+B)qm\max(1,|a|)^{2m-1}$ gives

~~~math
                         Q\le (2m-1)H+d\ln((A+B)qm).                    \tag{2}
~~~

Now put $m_0=\lceil Q/(2H)\rceil$. The degree-height bound gives $m_0=O(n(\ln(3b))^3)<n^2$. Any nonzero native difference between two $q$-digit words at this width has absolute norm at most $(qm_0)^d e^{(m_0-1)H}<p$, since $d\ln(qm_0)=o(Q)$ and $(m_0-1)H<Q/2$. Reduction therefore preserves all distinct values, giving $|qS_{m_0}(x)|\ge e^{m_0H}\ge\sqrt p$. This integer is strictly larger than $\sqrt p$. For any $u\ne0$, some two different pairs in $(qS_{m_0}(x))^2$ have the same value of $s+ut$. Their differences give a nonzero numerator and denominator representing $u$. This proves the upper bound of (1). Applying (2) to the first hit now proves the lower bound. The quotient sets grow with $m$, so every width from $m_{\rm all}$ onward represents its prescribed slope as well.

## One width for every fixed target

Fix $0<\lambda\le1/4$. Every nontorsion algebraic unit has $H\ge\lambda$ if and only if every retained $x$ at every sufficiently large prime represents the prescribed slope at

~~~math
                      m=\left\lceil\frac{\ln p}{2\lambda}\right\rceil .
~~~

The condition has the same strength if imposed on any set of relative density one among the primes. In the forward direction the marked unit has $H\ge\lambda$ and (1) gives full coverage by the specified width. Conversely suppose a fixed unit has $0<H_0<\lambda$, of degree $d_0$. The primes splitting completely in its normal closure have positive density. At these primes its reductions have order at least $n$ outside a set of prime density zero. Indeed, up to $X$, a smaller order forces the prime to divide the product of the nonzero norms of $\alpha^i-1$ for $1\le i\le\lceil\log_2 X\rceil$. The logarithm of the absolute product is $O_\alpha((\ln X)^2)$. At all sufficiently large split primes its native bound $|S_b(\alpha)|\le(6b)^{d_0}e^{bH_0}<e^{b/4}$ also holds after reduction. [Native count](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies) · [Splitting-prime density](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

For this fixed unit the norm proof of (2) applies directly. Its right side is at most $(H_0/\lambda)Q+O_{\alpha,\lambda}(\ln n)<Q$. Thus each such reduction misses the prescribed slope. Taking $\lambda$ equal to the logarithm of the degree-ten benchmark gives its sharp test. Proving uniform membership for even one fixed positive $\lambda$ remains open.

## A sparse equality forces ordinary binary growth

At every prime with $\operatorname{ord}_p(x)\ge n$, suppose there are two integer polynomials $w,v$ of degree below $m\le12n$, each of coefficient one-norm at most four, such that

~~~math
                         5w(x)=4x^m v(x)\ne0\pmod p .
~~~

Then $|S_n(x)|>e^{n/55}$. In particular this applies when the two polynomials are signed differences of binary sums, each using at most four sites. The original $n$ positions alone have the asserted growth.

For $n\le255$ the bound already follows by adding one nonzero direction at a time, as in the cited all-prime inverse estimate below. For $n\ge256$, if $|S_n(x)|\le e^{n/55}$, that estimate gives a marked nontorsion unit of degree $d\le Q/12$ and height $H<3/160$. At this unit $5w(\alpha)-4\alpha^m v(\alpha)$ is nonzero. Indeed in a vanishing equality $w(\alpha)/4$ would be a nonzero algebraic integer. At expanding embeddings use $\|w\|_1/4\le1$ and at the other embeddings use $w(\alpha)/4=\alpha^m v(\alpha)/5$ with $\|v\|_1/5\le1$. Multiplication again bounds the absolute norm by $e^{-H}<1$.

The modular equality would then give $Q\le d\ln36+(2m-1)H<(\ln36)Q/12+9n/20<Q$. The final strict inequality follows from $\ln36<18/5$ and $Q/n>2/3$ for $n\ge256$. This proves the ordinary growth estimate even when all eight sites in the two blocks occur. [All-prime inverse estimate and the small widths](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)
