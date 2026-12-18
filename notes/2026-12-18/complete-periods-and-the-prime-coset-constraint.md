# Complete periods and the prime coset constraint

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $x,\xi\in\mathbb F_p^\times$ and $r$ the order of $x$. Write $[u]_p$ for the centered residue and put
~~~math
    E_L=\frac1{p^2}\sum_{j=0}^{L-1}[\xi x^j]_p^2,\qquad
    \lambda=e^\gamma\ln2=1.23454\ldots ,
~~~
where $\gamma$ is Euler's constant. Write $z_+=\max(z,0)$.

**Theorem.** For $n$ sufficiently large, $r\ge n$ and $L\ge3n$, at least one of the following holds.

1. There is a nontorsion algebraic unit of degree below $n$ reducing to $x$ at $p$ with Mahler measure less than $p^{1/L}$.
2. For an absolute $c>0$,
~~~math
      E_L\ge\frac{c}{\ln\ln n}\,(\ln n)^{-2(\lambda n/r-1)_+}.               \tag{1}
~~~
In the second alternative one can require $E_L\ge c_\varepsilon>0$ if $r\ge(\lambda+\varepsilon)n$ for fixed $\varepsilon>0$, or if $30\nmid r$. The bound (1) and these strengthenings hold unconditionally when $n\le r\le L$, even if $L<3n$.

In particular the power of $2n$ in the [all-order orbit test](one-short-orbit-and-the-exact-exponential-threshold.md) can be replaced by a power of $\ln n$ times $\ln\ln n$. A positive gap for nontorsion units is equivalent to the existence of one integer $K\ge3$ and a constant $c>0$ such that
~~~math
        E_{Kn}\ge c\,(\ln n)^{-2(\lambda-1)}/\ln\ln n
~~~
for all sufficiently large $n$ and all eligible $p,x,\xi$. Indeed a gap gives this by (1) with $2^{1/K}$ below the gap in measure. Conversely a fixed nontorsion unit of measure below $2^{1/K}$ gives exponentially small energy in every sufficiently late dyad by the [converse using the projected lattice](one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse). Whether such a $K$ exists remains open.

## A finite estimate for one full period

Set $y_j=[\xi x^j]_p/p$ on $\mathbb Z/r\mathbb Z$ and $\delta^2=E_r$. For each prime $q\mid r$, every sum of $y_j$ over a coset of the subgroup of order $q$ is an integer by the geometric series modulo $p$. Put $q$ in $A$ if some such sum is nonzero, and in $B$ otherwise. Then
~~~math
   S=\sum_{q\in A}\frac1q,\qquad
   R=\frac r{\varphi(r)},\qquad
   W=\sum_{q\in B}\frac{\ln q}{q-1}
~~~
satisfy the two bounds
~~~math
       \boxed{\displaystyle
           \delta^2\ge\frac S{1+S},\qquad
           \delta\ge\frac1{\sqrt R}\exp\left(W-\frac{\ln p}{\varphi(r)}\right).}       \tag{2}
~~~

For each $q\in A$ choose one coset with nonzero sum and multiply its indicator by the sign of that sum and by $1/q$. The sum $v$ of these vectors satisfies $\langle y,v\rangle\ge S$. Cosets for distinct primes intersect in at most one point since their subgroups have trivial intersection. Thus $`\|v\|^2\le S+S^2`$. Cauchy–Schwarz proves the first estimate, including the trivial case $S=0$.

For the second put $Y(T)=p\sum_{j=0}^{r-1}y_jT^j\in\mathbb Z[T]$, $d=\varphi(r)$, and let $\zeta$ be primitive of order $r$. The reduction of $\Phi_r$ modulo $p$ has $d$ distinct roots since $r\mid p-1$. On them $Y$ vanishes modulo $p$ except at $x^{-1}$, where its value is $r\xi\ne0$. Consequently $Y(\zeta)\ne0$, and the norm of $Y(\zeta)$ is divisible by $p^{d-1}$. Indeed the integral matrix of multiplication by $Y$ in $\mathbb Z[T]/(\Phi_r)$ has rank one modulo $p$.

For each $q\in B$, reduction of $Y$ modulo $T^{r/q}-1$ gives the zero polynomial by the vanishing coset sums. Hence the norm of $Y(\zeta)$ is divisible by
~~~math
                 |N(1-\zeta^{r/q})|=q^{d/(q-1)}
~~~
since $\zeta^{r/q}$ has order $q$ and $\Phi_q(1)=q$. These integer divisors are pairwise coprime and prime to $p$, even though the polynomial divisors share factors. Thus $|N(Y(\zeta))|\ge p^{d-1}\exp(dW)$. By the arithmetic-geometric mean inequality and Parseval,
~~~math
        d\,|N(Y(\zeta))|^{2/d}
             \le\sum_{j=0}^{r-1}|Y(\zeta^j)|^2
             =r p^2\delta^2 .
~~~
This proves (2).

## Which orders allow a vanishing energy

For any finite set $D$ of primes put
~~~math
        R_D=\prod_{q\in D}(1-1/q)^{-1},\qquad
        W_D=\sum_{q\in D}\frac{\ln q}{q-1}.
~~~
We use two estimates with absolute constants,
~~~math
         W_D\ge e^{-\gamma}R_D-O(1),\qquad
         R\le e^\gamma\ln\ln r+O(1).                                      \tag{3}
~~~
For the first, order the primes by increasing $q$. The cost per unit of $\ln R_D$ is
~~~math
             \frac{\ln q}{(q-1)\ln(1+1/(q-1))},
~~~
which increases with $q$. To see this, write the cost as $\ln(1+t)/(t\ln(1+1/t))$ with $t=q-1\ge1$. Its logarithmic derivative has the sign of
~~~math
          \frac{t}{\ln(1+t)}+\frac{1}{\ln(1+1/t)}-(1+t)>0
~~~
by $\ln(1+s)<s$. Thus filling the earliest primes first, allowing a fraction of the last prime, minimizes the cost by exchange. For a full initial segment through $z$, [Mertens' estimates](https://math.mit.edu/classes/18.785/2016fa/ProblemSet9.pdf#page=2) give $W_D=\ln z+O(1)$ and $R_D=e^\gamma\ln z+O(1)$. A fractional last step changes these by $O(1)$, which proves the first claim. For the second, the prime factors up to $\ln r$ contribute at most the full product up to that cutoff. The remaining at most $\ln r/\ln\ln r$ factors change its logarithm by $O(1/\ln\ln r)$. This proves (3).

When $\delta^2\le1/2$, (2) gives $S\le2\delta^2$ and $\ln R_A\le2S$. Therefore $R_B\ge R(1-4\delta^2)$, and (2)–(3) yield
~~~math
      \ln\delta\ge
         \left(e^{-\gamma}-\frac{n\ln2}{r}-O(\delta^2)\right)R
              -\tfrac12\ln R-O(1).                                        \tag{4}
~~~
If $r\ge(\lambda+\varepsilon)n$, then a sequence with $\delta\to0$ is impossible since the right hand side is bounded below. Also if a fixed prime $q_0$ is absent from $r$, applying (3) to $`D=B\cup\{q_0\}`$ replaces $e^{-\gamma}$ in (4) by $e^{-\gamma}q_0/(q_0-1)$ at a bounded additive cost. Each of $2,3,5$ gives $q_0/(q_0-1)>\lambda$, proving the assertion when $30\nmid r$.

It remains to consider $n\le r\le2n$ and $\delta^2\le1/2$, where $R\le e^\gamma\ln\ln n+O(1)$. If $\delta^2 R\ge1$, then $\delta^2\gg1/\ln\ln n$. Otherwise the $O(\delta^2)R$ term in (4) costs a bounded amount, so
~~~math
      \ln\delta\ge
            -(\lambda n/r-1)_+\ln\ln n-\tfrac12\ln\ln\ln n-O(1).
~~~
Together these bounds prove (1) for a full period. They apply to $E_L$ by monotonicity when $L\ge r$.

## Why a partial period cannot produce a small cyclotomic witness

Suppose along a sequence $n\to\infty$ we have $r>L\ge3n$ and $E_L\to0$. We prove the first alternative. The [one-orbit Hankel construction, equations (5)–(6)](one-short-orbit-and-the-exact-exponential-threshold.md#a-determinant-from-one-orbit) gives a first dependence of length $t+1$ with $t=o(n)$, since $1\le p E_L^{t/2}$. Here the smallness of $E_L$ ensures $t<L/2$ independently of any totient hypothesis. The primitive polynomial $F$ obtained there satisfies
~~~math
          F(x)=0\bmod p,\qquad
          M(F)^{L-2t}\le V\le p E_L^{t/2},
~~~
where $V$ is the covolume of the first $L-2t$ shifts in width $L-t$. In particular $M(F)<p^{1/L}$ since $\sqrt{E_L}<p^{-2/L}$ eventually. The first nonzero coefficient of $F$ is $\pm1$, since the measure is below two. Choose a primitive irreducible factor vanishing at $x$ modulo $p$. Its leading and constant coefficients are units because $x\ne0$ and its measure is below two. Suppose it is cyclotomic. Then $F$ has a root $\omega$ of order at least $r$.

Let $m=3n-t$ and project $\mathbb Z^m$ orthogonally off the first $m-t$ shifts of $F$. The covolume $V_m$ of these shifts is at most $V$, since each further Gram–Schmidt length is at least $M(F)\ge1$. The projected lattice has rank $t$ and determinant $1/V_m$. Indeed the shifts have a triangular minor of determinant $\pm1$ starting at the first nonzero coefficient. Completing by the other $t$ coordinate vectors gives a unimodular basis, and these $t$ vectors project to a basis of the image.

The number of distinct projected words with digits $0,\ldots,Q-1$ is at most
~~~math
                       V_m Q^t\binom mt^{1/2}.
~~~
Attach a half-open fundamental parallelepiped in those basis directions to every projected word. The translates are disjoint and lie in the projection of $[0,Q]^m$. The zonotope volume formula bounds its volume by $Q^t\binom mt^{1/2}$, since the squared maximal minors of the projection in orthonormal coordinates sum to one by Cauchy–Binet. [The same volume argument for complete periods](../2026-12-16/the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#counting-ordinary-values-before-reduction)

Equal projections give equal values at $\omega$. Its first $m$ powers are distinct, so for a sufficiently large fixed $Q$, the [uniform estimate for distinct roots of unity](../2026-12-15/the-sharp-wide-digit-entropy-of-distinct-roots-of-unity.md) gives at least $\exp(0.28m)$ different values. Hence
~~~math
      0.28m\le\ln V_m+t\ln Q+\tfrac12\ln\binom mt
             \le n\ln 2+o(n).
~~~
This contradicts $m=3n-o(n)$. The marked factor must therefore yield a nontorsion unit as claimed. By contradiction this proves an absolute positive lower bound for $E_L$ in the partial-period case whenever the first alternative fails.
