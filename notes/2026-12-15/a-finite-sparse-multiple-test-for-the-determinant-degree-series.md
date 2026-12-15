# A finite sparse-multiple test for the determinant degree series

Fix integers $k\ge2$ and $B\ge1$. At each degree $d\ge8$, start with the finite list of monic irreducible reciprocal noncyclotomic integer polynomials of degree $d$, with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. Keep a polynomial $P$ if it divides no nonzero integer polynomial with at most $k$ terms and coefficient magnitudes at most $B$. Write $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for its rational Gram ratio. Define

~~~math
 F_{k,B}(z)=\sum_{d\ge8} z^{d^2}
                      \sum_{P\ {\rm kept\ at\ degree}\ d} R(P)^{-d^2}.
~~~

1. Every coefficient is computable by integer arithmetic. For the sparse-multiple test it suffices to try exponent spans through $\lceil (k-1)d\log(kB)\log^3(3d)/2\rceil$, even though the definition allows every span.
2. The full uniform gap holds if and only if this smaller series has radius greater than one. More quantitatively, **one proved upper bound** $F_{k,B}(q)\le L$ at a specified $q>1$ gives an explicit last degree to check for the full list. Finite positive evaluations of the partial sums give lower bounds on $F_{k,B}(q)$. An upper bound on the infinite sum at such a $q$ remains open.

Taking $k=6,B=1$, for example, removes every factor of the six-term hosts $X^m(X^3-X-1)\pm(1-X^2-X^3)$ with $m>3$, including the three exceptional degree-ten factors at the critical determinant threshold. This filter can be applied before computing the Gram determinants. [Full degree series and its unconditional coefficient estimate](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md) · [The Gram matrices and normalized lists](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Factors in the six-term family](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md)

## Why there is a last exponent to test at each degree

Write $H=\log M(P)>0$. Take an inclusion-minimal vanishing subsum and remove its least monomial. Across any consecutive gap of length $v$ write the subsum as $U+X^e V$, where $\deg U\le e-v$. Minimality makes $V(\alpha)$ nonzero at every conjugate $\alpha$. At $|\alpha|\le1$ the coefficient sum gives $|V(\alpha)|\le kB$. At $|\alpha|>1$ use the other part of the relation to obtain $|V(\alpha)|=|\alpha|^{-e}|U(\alpha)|\le kB|\alpha|^{-v}$. Taking the integral norm gives

~~~math
             1\le |N V(\alpha)|\le (kB)^d e^{-vH}.
~~~

There are at most $k-1$ gaps. Hence the span is at most $(k-1)d\log(kB)/H$, and Voutier's bound $H>2/\log^3(3d)$ gives the stated horizon. Enumerate the supports and bounded coefficients through an integer upper bound on that horizon, then test their remainders modulo $P$. For fixed $k,B$ the number of divisibility tests per input grows at most polynomially in $d$. The original coefficient box still grows with $d$. This is the lacunary gap argument of Lenstra. Giesbrecht, Roche and Tilak also give algorithms for bounded-height sparse multiples under more general factorization hypotheses. [Lenstra, Proposition 2.3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1999a/art.pdf#page=4) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Computing sparse multiples of polynomials](https://arxiv.org/abs/1009.3214)

## Moving to the kept list without changing the degree

Set $C=\log(B\sqrt k)>0$ and $A=k(2B)^k(8k)^{12k^5}$. For any input root $\alpha$ of log measure $H$, there is an integer $t\ge1$ such that $\beta=\alpha^t$ has no sparse relation in the class. Its degree is exactly $d$ and

~~~math
 \log M(\beta)=tH\le H+2A\sqrt{CH}.                                      \tag{1}
~~~

To see this, count normalized minimal vanishing subsums at $\alpha$. For each list of $m$ nonzero coefficients, divide through by the constant term. The resulting nondegenerate unit equation has $m-1$ variables in a multiplicative group of rank $m-1$. The explicit solution bound of Amoroso and Viada, summed over $2\le m\le k$, is at most $A$. For each pattern let $a$ be the gcd of its positive exponents. Dividing all exponents by $a$ gives a polynomial at $\alpha^a$ with Mahler measure at most its coefficient Euclidean norm $B\sqrt k$. The no-torsion-quotient condition preserves the degree of every power, so $aH=\log M(\alpha^a)\le C$. A positive $t$ is bad precisely when it divides at least one such $a$. Each has at most $2\sqrt a$ positive divisors, giving (1) by taking the first good integer. Powers preserve both reciprocity and the nontorsion quotient condition. If $tH\le1/10$ the minimal polynomial of $\beta$ also lies in the original coefficient box, since its coefficients are bounded by $2^d e^{tH}$. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Normalized minimal relations and their gcds](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation)

There is also a logarithmic bound for the power. Put $G=\max(1,C/H)$. If every $t\le T$ is bad, then $\mathop{\rm lcm}(1,\ldots,T)$ divides the product of the recorded gcds and is at most $G^A$. Conversely each $\binom Tj$ divides that least common multiple. At a prime, each summand in Legendre's formula for its valuation is at most one and the summands vanish for prime powers above $T$. Thus the least common multiple is at least $2^T/(T+1)\ge2^{T/2}$ for $T\ge6$. Some good $t$ is therefore at most $\max(6,1+\lfloor2A\log_2 G\rfloor)$. Inequality (1) is convenient for inverting the bound explicitly.

## The stopping rule for the full list

Given the upper bound $F_{k,B}(q)\le L$, choose any $1<s<q$. Compute an integer $D\ge8$ with

~~~math
     D^2\ge\frac{\log\max(1,L)}{\log(q/s)},\qquad
     \frac{\log(D^2+D)}{D}\le\frac{\log s}{3}.
~~~

Both comparisons can use strict rational enclosures and upward rounding. The second left side decreases for $D\ge8$. For $d>D$ a kept $Q$ cannot have $R(Q)\le s$, since its single summand would exceed $L$. For any such $Q$ the finite Gram estimate is

~~~math
 \log R(Q)\le 2(1+1/d)\log M(Q)+\frac{\log(d^2+d)}{d}.
~~~

Consequently every kept $Q$ in these degrees has $\log M(Q)>(\log s)/4$. Put

~~~math
 \eta=\min(1/10,(\log s)/4),\qquad
 h=\min\big(\eta/2,\eta^2/(16 A^2 C)\big)>0 .
~~~

An arbitrary polynomial $P$ on the full list with $d>D$ and $H\le h$ would, by (1), give a kept $Q$ of the same degree with $\log M(Q)\le\eta$. This contradicts the preceding lower bound. Thus $R(P)\ge e^{2H}>e^{2h}$ on the entire tail. All remaining $P$ have $d\le D$ and are a finite exact determinant computation. Conversely a positive gap gives the full series radius greater than one, and deleting nonnegative terms preserves convergence. This proves the equivalence as well as the effective cutoff given $q,L$. The argument uses no estimate of how densely the kept degrees occur. [Full-series radius and Gram comparison](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

## Dyadic moment asymptotics survive the deletion

Write $b_d$ for the inner sum defining $F_{k,B}$. The degree weights remain positive on a sequence of bounded gaps. To see this, use the Salem factors of shifts of $X^3-X-1$, whose degrees have bounded gaps and whose log measures tend to $\log\rho>0$, where $\rho^3=\rho+1$. Choose a fixed positive integer $t$ with $t\log\rho>\log(B\sqrt k)$. For all sufficiently large members $\alpha$, the unit $\alpha^t$ has the same degree, and its measure exceeds $B\sqrt k$. It cannot vanish on any polynomial in the sparse class, because the measure of such a polynomial is at most its coefficient Euclidean norm. The measures of these powers are also bounded above by a constant depending only on $t$. Their minimal polynomials satisfy the original coefficient bound at sufficiently large degrees, since $\binom d{\lfloor d/2\rfloor}/2^d=O(d^{-1/2})$. Each such input has bounded $R$ by the finite Gram estimate. Thus $b_d\ge e^{-C_1 d^2}$ on these degrees with a fixed $C_1$. This argument uses powers of the same sources whose unpowered factors are deleted when $k\ge6$. [Degree gaps and measures of the Salem factors](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md#summing-the-occupied-degrees)

For each $l\ge0$ normalize the moments by $m_l=\sum_d b_d d^{2l}/\sum_d b_d$. Put $Q_j=m_{2l}/m_l^2$ for $l=2^j$, and $S_J=\sum_{j<J}(2^{-j}\log Q_j-\log4)$. The same moment asymptotic holds even after the deletion:

~~~math
 -O_{k,B}(1)\le S_J\le 6\log J-6\log\log J+O_{k,B}(1),\qquad
 \left(\prod_{j\lt J}Q_j^{1/2^j}\right)^{1/J}\longrightarrow4 .
~~~

Indeed $b_d\le c_d$ gives the full-series upper moment estimate, while an occupied degree at distance $O(1)$ from $\sqrt l$ gives the lower bound. The exact telescoping identity and the coefficient estimate from a bound for $S_J$ use only positivity. Consequently a uniform upper bound for $S_J$ on this restricted series gives a computable $F_{k,B}(q)\le L$ beyond one, and hence the stopping rule above. Explicitly, the dyadic moment estimate gives $b_d\le C_2 e^{-a d^2}$ above a specified degree. Choose any $1<q<e^a$ and bound the positive tail by a geometric series. Conversely convergence at one $q>1$ bounds these partial sums. Every moment at a fixed order can be enclosed by a finite rational computation. The mean limit four on this smaller series still permits unbounded cumulative excess. [Dyadic moment identity, rational enclosures and cumulative criterion](a-degree-cutoff-from-dyadic-moments-of-the-determinant-series.md)
