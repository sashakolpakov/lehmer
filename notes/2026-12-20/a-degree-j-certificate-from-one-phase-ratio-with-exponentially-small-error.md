# A degree bound from one phase ratio with exponentially small error

Let $j\ge4096$, $n\ge j^2$, $p$ an $n$-bit prime and $x$ of order at least $n$ modulo $p$. Use the single weight $b=2^{j/64}$ and distance to the nearest integer. Compute

~~~math
       L_s=\frac1p\sum_{a\bmod p}
                    \exp\left(-b\sum_{i\lt s}\|a x^i/p\|\right),
       \qquad g=\ln\frac{L_j}{L_{j+1}},\qquad c_*=\frac{\ln2}{3}.
~~~

## Finite certificate and exact infimum

If $`g+2^{-j/128}<c_*`$, there is a monic irreducible integer polynomial $P$ with unit constant term, no root of unity, and

~~~math
       \boxed{\displaystyle
           P(x)=0\bmod p,\qquad \deg P\le j,\qquad
                         \ln M(P)\le g+2^{-j/128}.}                   \tag{1}
~~~

In particular a single measurement with $`g+2^{-j/128}<c\le c_*`$ disproves the proposed universal lower bound $c$ for log measure. The coefficient of $g$ is one.

Conversely let $h$ be the infimum of log Mahler measures over nontorsion algebraic units. For every choice $j=j(n)\to\infty$ with $j^2\le n$,

~~~math
   \boxed{\displaystyle
      h=\inf_{j,n,p,x}\big(g+2^{-j/128}\big)
                       =\lim_{n\to\infty}\min_{p,x} g .}             \tag{2}
~~~

The infimum ranges over the finite inputs specified above. The second equality permits taking just $n=j^2$, with the limit then indexed by $j$.

The first step is to recover a monic relation from a **single** large Fourier coefficient. Controlling the tails conditionally lets us use a resultant at a prime of only $j^2$ bits. The second step uses the same polynomial at arbitrarily large primes to remove the cost of the first $j$ positions.

## Trimming the digits conditionally

Use the [integer digit law and diminishing increments](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle)

~~~math
     \pi_b(m)=\frac{2b(1-(-1)^m e^{-b/2})}{b^2+4\pi^2 m^2}.
~~~

Let $\mu_s$ denote the law of $\sum_{i<s}D_i x^i$ for independent digits of this law. Its maximum is at zero and equals $L_s$ since its characteristic function is the exponential in the test. Put $R=\lfloor2^{j/8}\rfloor$. For any residue $y$ and $s\le j+1$,

~~~math
  \Pr\left\{\sum_{i\lt s}D_ix^i=y,\ \max_{i\lt s}|D_i|>R\right\}
                      \le \varepsilon L_s,\qquad
        \varepsilon=4(j+1)b^2/R\le 2^{-j/16}.                        \tag{3}
~~~

Indeed deleting a single digit gives another distribution maximized at zero. Its maximum is at most $L_s/\pi_b(0)$ by reinserting the zero digit. Now $\pi_b(0)\ge1/(2b)$ and the single tail is at most $2b/R$ by summing inverse squares. Sum over the deleted digit. For the numerical estimate use $R\ge2^{j/8-1}$ and $8(j+1)\le 2^{j/32}$ for $j\ge4096$.

Under the probability weights proportional to $`\exp(-b\sum_{i<j}\|a x^i/p\|)`$ put $`t=\|a x^j/p\|`$. Then

~~~math
                 \mathbb E e^{-bt}=e^{-g},\qquad
                 \mathbb E\cos(2\pi t)=\mu_j(x^j)/L_j .
~~~

For $0\le t\le1/2$, $1-\cos(2\pi t)\le 3(1-e^{-bt})$. For $bt\ge2$ use the bound two, and otherwise use $1-\cos(2\pi t)\le2\pi t$ and $1-e^{-bt}\ge(1-e^{-2})bt/2$. If $`g<c_*`$ then $\mu_j(x^j)/L_j\ge1-3(1-2^{-1/3})>1/4$. By (3) there is a monic polynomial

~~~math
          Q(X)=X^j-\sum_{i\lt j}m_iX^i,\qquad
                     |m_i|\le R,\qquad Q(x)=0\bmod p.                \tag{4}
~~~

## Transfer to one polynomial

Take any monic irreducible factor $P$ of $Q$ vanishing at $x$. Put $d=\deg P$, $\alpha$ a root and $H=\ln M(P)$. Its constant term is nonzero. A cyclotomic factor would have order $m\ge n$ and degree $\varphi(m)>j$. Indeed $\varphi(m)\ge (2/6^{2/3})m^{2/3}$ by multiplying the prime-power bounds, since $q-1\ge q^{2/3}$ for primes $q\ge5$.

Every integer polynomial $U$ of degree at most $j$ and coefficient bound $R$ vanishes at $x$ modulo $p$ precisely when $U(\alpha)=0$. One direction is monic division. For the other, a nonzero resultant divisible by $p$ is impossible since

~~~math
       |\mathop{\rm Res}(P,U)|
             \le M(P)^j\|U\|_1^d
             \le ((j+1)R)^{2j}<2^{j^2-1}\le p .                     \tag{5}
~~~

Here $`M(P)\le M(Q)\le\|Q\|_1`$ and $\log_2(j+1)\le j/16$ in this range.

Let $L_s^\alpha$ be the probability of zero for the same digit law evaluated at $\alpha$ with exact algebraic equality. Every algebraic return reduces to a modular return. By (3) and (5),

~~~math
         (1-\varepsilon)L_s\le L_s^\alpha\le L_s
              \quad(s\le j+1),\qquad
         \left|\ln\frac{L_j^\alpha}{L_{j+1}^\alpha}-g\right|
                                                    \le2\varepsilon.   \tag{6}
~~~

This reasoning also proves (6) at any prescribed reduction of a fixed unit at an $n$-bit prime with $n\ge j^2$ when $j$ is large enough that $d\le j$ and $M(P)\le(j+1)R$. In that use there is no assumption on $g$.

## Removing the finite starting cost

Fix the polynomial $P$, the weight $b$ and $j$. The new auxiliary primes below have no prescribed bit length. There are arbitrarily large primes with a reduction of $\alpha$. For completeness, given finitely many primes, take their product $A$ and put $u=P(0)\ne0$. The integer polynomial $P(u A t)/u$ has constant term one and all other coefficients divisible by $A$. At a large integer $t$ its value has absolute value greater than one, hence has a prime divisor outside the list.

For each fixed width $N>j$ we can require the reduction $y$ at such a prime $\ell$ to have order at least $N$ by excluding the prime divisors of $u$ and of the nonzero norms of $\alpha^s-1$ for $s<N$. As $\ell\to\infty$ through these primes, the return probabilities at each fixed width tend to the algebraic ones. For every fixed digit word the return indicator agrees eventually by the norm argument, so this follows by dominated convergence. Thus $F_s^\alpha=-\ln L_s^\alpha$ has nonincreasing increments by the [prime-cycle inequality (4)](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle).

In addition exclude the finitely many prime divisors of the nonzero resultants of $P$ against monic irreducible polynomials of degree at most $N$ and log measure below $`c_*`$. There are finitely many such polynomials by the elementary coefficient bounds. Thus among these polynomials only $P$ itself can vanish at $y$. For $N\ge20000$ and $\ell$ sufficiently large the [ball estimate (1)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-finite-bound) on the first $N$ powers now gives

~~~math
                  \ln V_N\ge N\min(c_*,H).
~~~

Here $V_N$ uses integer digits of total absolute value at most $N$. As in the [short-prefix proof of (6)](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-ball-estimate-from-individual-digit-probabilities), the proof uses order at least $N$ and a lower bound on $\ln\ell$, both available. To see the cap $`c_*`$ directly, use weight $1/2$ in the lattice estimate there. The trivial branch gives $N/4$. The other gives $(N-2r)H'+r/2$ with $1\le r<N/2$, $`H'\ge\min(c_*,H)`$. This leaves at least $`1/2-2c_*`$ beyond the stated lower bound, enough to absorb $\ln(1-100/N)$.

By [translation of returning words (5)](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-ball-estimate-from-individual-digit-probabilities), passing first to the limit in $\ell$ gives

~~~math
           F_N^\alpha\ge N(\min(c_*,H)-\epsilon_b),\qquad
        \epsilon_b=\frac{2\pi}b+\ln\frac{1+e^{-b/2}}{1-e^{-b/2}} .
~~~

Now let $N\to\infty$ in the secant from $j$ to $N$. By concavity and (6),

~~~math
        g+2\varepsilon\ge F_{j+1}^\alpha-F_j^\alpha
                                   \ge\min(c_*,H)-\epsilon_b .
~~~

Since $\epsilon_b\le 8/b$ and $2\varepsilon+8/b\le2^{-j/128}$, the hypothesis of (1) forces $`H<c_*`$. Thus $P$ has unit constant coefficient and (1) follows.

## Canceling the initial digit cost in the opposite direction

Fix any nontorsion unit $\alpha$ of degree $d$ with log measure $`H<c_*`$. At every sufficiently large bit length take an [eligible reduction](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). Equation (6) applies for sufficiently large $j$. At each such $j$ use the same weight $b=2^{j/64}$ at every width in the following comparison. Independence in the power basis gives

~~~math
                  F_d^\alpha=-d\ln\pi_b(0)\ge d\ln(b/2).
~~~

At width $j$ at least half the probability has digits of magnitude at most $r=\lceil b j^2\rceil$, by the tail estimate. Their distinct readings number at most $e^{jH}(3jr)^d$ by the [norm packing bound (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). The maximum point mass occurs at the identity, by taking limits of modular probabilities for each algebraic reading. Thus

~~~math
        F_j^\alpha\le jH+d\ln(3jr)+\ln2 .
~~~

Applying concavity from $d$ to $j$ cancels the $d\ln b$ term even though $\ln b$ is proportional to the width. We obtain

~~~math
         g\le 2\varepsilon+\frac{F_j^\alpha-F_d^\alpha}{j-d}
            \le H+O_\alpha((\ln j)/j).
~~~

Taking the infimum over fixed units gives the upper limit in (2). The [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) gives $`h<c_*`$. Hence (1) gives the reverse bound for each corrected measurement, proving both equalities. The proof does not establish a positive lower bound independent of $j$.

## A local inverse bound at weight one

At $b=1$ put $u=g_j(1)$ in the [fixed-weight test](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-fixed-weight-and-an-exact-limit) and use $\mu_j$ for the corresponding integer digit sum distribution modulo $p$. Suppose $u\le1/100$. Then a nontorsion unit of degree at most $j$ reducing to $x$ exists with

~~~math
                         H\le 1536(u+2^{1-j/16})                       \tag{10}
~~~

provided the right hand side is less than $(\ln 2)/4$. The same conclusion holds with $u$ replaced by $\sqrt{(1-\mu_j(x^j)/\mu_j(0))/8}$ under the corresponding smallness assumptions.

Indeed the tilted mean of $`t=\|a x^j/p\|`$ lies between $u$ and $2u$. Hence $\mu_j(x^j)/\mu_j(0)=\mathbb E\cos(2\pi t)\ge1-4\pi u>1/4$. In the other direction $1-\cos(2\pi t)\ge8t^2$ gives $u\le\sqrt{(1-\mu_j(x^j)/\mu_j(0))/8}$. The proof of (3)–(6) still applies with $b=1$. In the auxiliary prime argument the lattice bound now gives $B_N(\ln\sqrt2)\ge N\min(H,(\ln2)/4)$, by precisely the same exclusion of other factors. The [fair digit mixture](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed) gives $F_N^\alpha\ge N\min(H,(\ln2)/4)/1536$ after passage to the algebraic limit. Taking the secant to infinity and applying (6) proves (10). In particular at weight one it also suffices to bound the mass at a **single specified residue** away from the mass at zero by a fixed fraction.
