# How many subdivision orders can share one calibrated multiplier?

For an odd prime $p$ put $n=\lceil\log_2 p\rceil$ and $Q=2^{\lfloor\sqrt n\rfloor}$. Write $S_m(z)$ for the binary subset sums of $1,z,\ldots,z^{m-1}$ in $\mathbb F_p$. The ordinary sumset $q S_m(z)$ allows all digits from zero to $q$. Put $B_z=n S_n(z)$. All logarithms without a subscript are natural.

Use multipliers $x$ with $\mathrm{ord}_p(x)>\sqrt{8p}$ that satisfy the following size and dimension conditions.

~~~math
\begin{gathered}
 |B_x|\le p^{1/10},\qquad |2B_x|\le n|B_x|,\qquad
 d=\mathop{\mathrm{round}}\!\left(\log_2(|2B_x|/|B_x|)\right)
       \le \tfrac12\log_2 n,
 \\ p^{9/1000}\le |Q S_n(x)|\le p^{11/1000}.
\end{gathered}                                                       \tag{1}
~~~

For each positive integer $T$, count the residues $y$ satisfying

~~~math
 y^T=x,\qquad |B_y|\le p^{1/10},\qquad |2B_y|\le n|B_y|,\qquad
                         |Q S_{Tn}(y)|\le p^{15/1000}.                 \tag{2}
~~~

Write $c_T(x)$ for the count. The long word in (2) contains the original word at $x$ on every $`T`$th position.

**Theorem.** At every sufficiently large prime and every $x$ passing (1), the indices with $c_T(x)>0$ are precisely the divisors of one integer $L=L(x)$. There is a positive integer $w$ such that

~~~math
 c_T(x)=\begin{cases}\gcd(T,w)& T\mid L,\\0&T\nmid L,\end{cases}
 \qquad
 L<\frac{\log^3(3d)}{250}.                                           \tag{3}
~~~

Thus the finite group counts give an exact finite Dirichlet polynomial,

~~~math
 \sum_{T\ge1}\frac{c_T(x)}{T^s}
   =\prod_{\substack{q\mid L\\q\ {\rm prime}}}\;
      \sum_{j=0}^{v_q(L)} q^{\min(j,v_q(w))-js}.
~~~

If $d\le10^{19}$ then $L\le15$. In particular orders four and five cannot both pass at the same $x$ in this degree range. The two tests allow unrelated choices of their witnesses $y$.

## Reading the measure and identifying the field

The ordinary test on $B_z$ at either multiplier recovers a nontorsion algebraic unit $u$ marked at $z$ of degree $D\le\log_2 n+1/2$. Its minimal polynomial $P$ is monic, $P(z)=0\pmod p$, and its log Mahler measure $H=\log M(u)$ satisfies $H\le(1/10)\log 2+o(1)$ uniformly, by the count formula for $|B_z|$. The residue order is eligible at $y$ since $y^T=x$. At $x$ denote this unit by $\alpha$, and put $K=\mathbb Q(\alpha)$, so $[K:\mathbb Q]=d$. [Degree and count recovery, (6)–(7)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

For $m\ge D$ and $`q\ge 2\lceil\|P\|_1/2\rceil+2`$, the native word over $\mathbb Z[u]$ satisfies

~~~math
 (m-D)H\le\log |q S_m(u)|\le mH+O(D\log(2qm)).
                                                                    \tag{4}
~~~

The lower bound follows from integral rounding in the power zonotope and the lower Gram determinant estimate for its volume. The upper bound follows from the upper volume estimate and the sum of squares of its maximal minors. Any difference between two digit words that is nonzero in $K_u=\mathbb Q(u)$ has absolute norm at most $(qm)^D e^{(m-1)H}$. When that bound is less than $p$, reduction preserves the whole endpoint partition. Also $`\|P\|_1\le 2^D e^H=O(n)`$. Consequently (4) at $q=Q$ and $m=n$ applies at the anchor with exact reduction and yields

~~~math
 (9/1000)\log 2-o(1)\le H(\alpha)\le(11/1000)\log 2+o(1)<1/125.       \tag{5}
~~~

Here $H(z)=\log M(z)$ for an algebraic unit $z$. All errors as $p\to\infty$ are uniform in the tested residues. [Integral rounding and Gram bounds, (8)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

Take any $y$ passing (2), and write $u$ for its recovered unit. Set $m=\min(Tn,\lfloor(\log p)/(2H)\rfloor)$. Voutier's bound $H>2/\log^3(3D)$ shows that $m=O(n\log^3(3D))$. In particular $m\ge n$ eventually, $D\log(Qm)=o(\log p)$, and the norm bound lifts $Q S_m(y)$ exactly. If $m=\lfloor(\log p)/(2H)\rfloor$, (4) gives $\log|Q S_m(y)|\ge (1/2-o(1))\log p$, exceeding the budget in (2). Hence $m=Tn$ and (4) gives

~~~math
                 T H(u)\le (15/1000)\log 2+o(1).                      \tag{6}
~~~

The constant in this truncation is independent of the degree. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Let $P_1,P_2$ be the minimal polynomials of $\alpha,u^T$. Both vanish at $x$ modulo $p$. They have degrees $O(\log n)$ and bounded measures by (5), (6), since $H(u^T)=T H(u)/[\mathbb Q(u):\mathbb Q(u^T)]$. A nonzero resultant would therefore have absolute value divisible by $p$ yet log absolute value at most

~~~math
        (\deg P_1)\log\|P_2\|_1+(\deg P_2)H(\alpha)=O((\log n)^2).
~~~

Thus $P_1=P_2$. The degree index in the powering identity is one, since an index of at least two would give $T H(u)\ge 2H(\alpha)$, contradicting (5)–(6) and $15<2\cdot9$. The embedding taking $u^T$ to $\alpha$ now takes $u$ into $K$. The marked residue map on $\mathbb Z[\alpha]$ extends uniquely to $\mathcal O_K\to\mathbb F_p$. Indeed $p$ exceeds $`|\mathop{\mathrm{disc}}P_1|`$ for all sufficiently large $p$, by the Vandermonde bound $`|\mathop{\mathrm{disc}}P_1|\le d^d e^{(2d-2)H(\alpha)}`$, so the index of the order is invertible modulo $p$. The same argument applies to the order generated by $u$. Therefore the transported root reduces to the actual $y$ under the marked map.

## Every field root passes, and coprime indices combine

Conversely, take any $u\in K$ with $u^T=\alpha$. Both $u$ and $u^{-1}$ are algebraic integers, and $\mathbb Q(u)=K$ by inclusion in both directions. Thus $T H(u)=H(\alpha)$, and Voutier gives $T<H(\alpha)\log^3(3d)/2<\log^3(3d)/250$. Under the marked scalar reduction write $y=\bar u$. The norm estimate lifts the $n$-digit and $2n$-digit words at width $n$ and the $Q$-digit word at width $Tn$, since $d\log(QTn)=o(n)$ and $T H(u)=H(\alpha)$. Formula (4) and (5) now give the two support budgets of (2). Since the degree cap at the anchor gives $`\|P_u\|_1=O(\sqrt n)`$, the two-sided zonotope bounds at $n$ and $2n$ also give

~~~math
     |2B_y|/|B_y|=2^d\exp\!\big(O(d(\|P_u\|_1+1)/n)\big)\lt n.
~~~

This proves that (2) counts exactly the $`T`$th roots of $\alpha$ in $K$. Distinct roots give distinct residues. Their linear factors all divide $Z^T-\alpha$ over $\mathcal O_K$, and $Z^T-x$ is separable modulo $p$ because $x\ne0$ and $T<p$. When one root exists, the others are precisely its multiples by the $`T`$th roots of unity in $K$. Taking $w=|\mu(K)|$ gives their number.

The successful indices include one and are closed under divisors. They are finite by the bound on $T$. For each prime dividing their least common multiple $L$, select the largest power of that prime dividing a successful index. Each selected prime power has a root in $K$. If $a,b$ are coprime and $A^a=B^b=\alpha$, choose integers $i,j$ with $ib+ja=1$. Then $(A^iB^j)^{ab}=\alpha$. Iteration gives an actual $`L`$th root in $K$, with no condition on the roots of unity it contains. This proves (3) and its Euler product. For $d\le10^{19}$ the stronger degree certificate gives $H(u)>1/2000$ for the $`L`$th root. Since $H(\alpha)<1/125$, it follows that $L<16$. [Powered-discriminant certificate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md)

## Counting the roots using only one support at each preimage

For $1\le T\le\sqrt n/(\log n)^2$, omit both tests on $B_y$ from (2). The resulting count is still exactly $c_T(x)$. This range includes the entire cutoff (3) at large primes. In fact the long-word size distinguishes the first 89 field degrees by a single division and rounding.

To see this, extend the marked place of $K$ to a splitting field for $Z^T-\alpha$. Given any $y^T=x$, some root $u$ reduces to $y$ because reduction of the product of all linear factors is $Z^T-x$. Write $e=[\mathbb Q(u):K]$, so $D=de\le dT$, $TH(u)=e H(\alpha)$, and $H(u)\le H(\alpha)$. Now $D=O(\sqrt n/\log n)$ uniformly in the stated range, $`\|P_u\|_1\le 2^D e^{H(u)}<Q-3`$, and $D\log(QTn)=o(n)$. Fix $0<\tau<\log 2$. Apply (4) to the native word at

~~~math
                m=\min(Tn,\lfloor n\tau/H(u)\rfloor).
~~~

Here $m\ge D$ eventually, and this prefix lifts exactly because $mH(u)+D\log(Qm)<\log p$. Its lower bound and the full native word's upper bound give, uniformly in the roots,

~~~math
 \min\!\left(\frac{\log |Q S_{Tn}(y)|}{n},\tau\right)
                 =\min(eH(\alpha),\tau)+o(1).                          \tag{7}
~~~

In particular the budget $p^{15/1000}$ holds precisely for the roots in $K$, by the margins in (5). At those roots the two omitted tests were already proved above. More generally set $\tau=(99/100)\log 2$ and divide the measured log size by $\log |Q S_n(x)|$, whose value is $n(H(\alpha)+o(1))$. Since $89.5\cdot(11/1000)<99/100$, (7) gives the exact identity at every sufficiently large prime

~~~math
 \min\!\left(90,\mathop{\mathrm{round}}
       \frac{\log |Q S_{Tn}(y)|}{\log |Q S_n(x)|}\right)=\min(90,e).
~~~

Thus the finite-group assertion below can use the single budget at each root in a prescribed finite list of indices.

## The common bound still required

A uniform positive lower bound for the log Mahler measure of nontorsion units is equivalent to the following finite-group assertion. There is an absolute $k$ such that, on a density-one set of primes, every $x$ satisfying (1) has $c_T(x)=0$ for some $1\le T\le k$. Under a gap $H\ge h>0$, every passing $L$ satisfies $L<1/(125h)$ by (5), proving this direction.

If the gap fails, fix $k$ and set $`A=\mathop{\mathrm{lcm}}(1,\ldots,k)`$. Choose a nontorsion unit $\xi$ of arbitrarily small $H_0>0$ with all its positive powers of the same degree. One obtains such units by multiplying conjugates within each class of root-of-unity quotients, preserving the original measure. Set

~~~math
 b=\left\lceil\frac{\log2}{100 A H_0}\right\rceil,\qquad
 \alpha=\xi^{Ab}.
~~~

Choose $AH_0<(\log 2)/2000$, so $H(\alpha)/(\log2)\in[0.010,0.0105)$. Each $T\mid A$ has a root of $\alpha$ in $K=\mathbb Q(\xi)$. Fix this source before taking primes. Formula (4), the norm test and the fixed-degree doubling asymptotic show that all sufficiently large scalar reductions of eligible order pass (1). There the recovered polynomial is the minimal polynomial of this source, by the same small-resultant comparison. A positive proportion of primes in every sufficiently large dyadic interval supply such reductions. In fact degree-one prime ideals in $X<p\le2X$ have total weight $(1+o_{\alpha}(1))X$ with weight $\log p$. Residue orders at most $\sqrt{8p}$ cost at most the log norm of the product of $\alpha^j-1$ for $j\le4\sqrt X$, at most $(8H(\alpha)+o_{\alpha}(1))X$ since each factor costs at most $d\log 2+jH(\alpha)$. This is less than half the weight, and each rational prime has at most $d$ degree-one places. The converse in the preceding section now gives $c_T(x)>0$ simultaneously for $1\le T\le k$. [Normalization preserving measure and all power degrees](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Degree-one norm sieve](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#counting-unordered-tuples-keeps-the-total-loss-bounded-at-all-arities)

Unconditionally, if all indices through $k$ pass, then $`250\mathop{\mathrm{lcm}}(1,\ldots,k)<\log^3(3d)`$. In particular $k\le(3+o(1))\log\log d$ when $k\to\infty$, by the prime number theorem, and the inputs already have $d\le\tfrac12\log_2 n$. Formula (3) cuts off the series for every individual multiplier. A single cutoff valid as the measured degrees increase remains open.
