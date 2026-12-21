# The loss on arbitrary families of rough strides

For an input $x$ let $`S_N(x)`$ be the natural logarithm of the number of distinct binary subset sums of $1,x,\ldots,x^{N-1}$. For **any** integer $a\ge2$ set

~~~math
       L_a(N,x)=1-\frac{S_{\lceil N/a\rceil}(x^a)}{S_N(x)} .
~~~

The stride selects positions of the original word, so $`0\le L_a\le1`$. As in the [prime stride test](a-summable-loss-for-prime-strides-inside-one-word.md#the-finite-inequality), use $2N$-bit primes $p$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. We may discard a vanishing proportion of primes and optionally impose, for any fixed $\epsilon>0$,

~~~math
      S_N(x)<\epsilon N,\qquad
      \left|S_{2N}(x)/S_N(x)-3/2\right|<\epsilon .
~~~

Uniform growth means $`S_v(x)\ge cv`$ for some absolute $c>0$ at all large $v$-bit primes for every multiplier of order at least $v$.

## One summable majorant on the primes

**Theorem.** If uniform growth fails there are numbers $`0\le\ell_a\le1`$ simultaneously for all $a\ge2$ with the following properties.

* For any fixed finite list of strides and any tolerance, at every sufficiently large $N$ a positive fraction of the primes admit a single eligible $x$ whose losses on the list agree with the $`\ell_a`$ within that tolerance. The fraction may depend on the list, the tolerance and the optional restrictions.
* For each integer $Y\ge2$ there are nonnegative weights $`b_q`$ on the primes $q\ge Y$ satisfying

~~~math
     \boxed{\displaystyle
         \ell_a\le \sum_{q\mid a,\ q\ {\rm prime}} b_q
           \quad\text{if all prime factors of }a\text{ are at least }Y,
         \qquad
         \sum_{q\ge Y} b_q\le C_Y
         =\frac12\left(1+\frac1{2Y-1}+\frac1{2Y(\ln Y)^2}\right).}   \tag{1}
~~~

In particular $`C_2<1`$, since $\ln2>2/3$. On any pairwise coprime family with prime factors at least $Y$, the **unweighted** sum of limiting losses is bounded by $`C_Y`$. Taking the tail of the single majorant at $Y=2$ gives

~~~math
         \lim_{Y\to\infty}\ \sup_{a:\ q\mid a\Rightarrow q\ge Y
                          \ {\rm for\ primes}\ q}\ell_a=0.           \tag{2}
~~~

There is no restriction on the number of prime factors or their multiplicities.

For example, let $`\mathcal A_Y`$ be any nonempty finite family of integers $a\ge2$ having no prime factor below $Y$. With an empty minimum assigned value one,

~~~math
    \lim_{Y\to\infty}\liminf_{N\to\infty}
                \min_{p,x}\max_{a\in\mathcal A_Y} L_a(N,x)
        =\begin{cases}
            1 & \text{under uniform growth},
            \\ 0 & \text{under failure}.
          \end{cases}                                                \tag{3}
~~~

The same holds with the inner upper limit. Under growth use $`2S_N(x)\ge S_{2N}(x)\ge 2cN`$ and $`S_{\lceil N/a\rceil}(x^a)\le(N/a+1)\ln2`$. Under failure use the first assertion of the theorem and (2). This works even for one prescribed stride at each scale. The limits are taken in the displayed order.

## A common power and its multiplicity layers

Use the [records, scalar product and estimates (3)–(6)](a-summable-loss-for-prime-strides-inside-one-word.md#the-cost-of-a-shorter-stride) in the prime stride proof. We recall the inputs and explain the extension to composite integers. Write $P$ for the minimal polynomial of the record unit $\alpha$, with log measure $H\to0$, degree $d$ and no degree loss at any power. Write $`P_a`$ for the minimal polynomial of $\alpha^a$. The record width $n$ satisfies

~~~math
      T=nH,\quad d=o(T),\quad n=O(d(\ln d)^4),\quad
      S_n(\alpha)=(2+o(1))T,\quad S_{2n}(\alpha)=(3+o(1))T .
~~~

Every nontorsion algebraic unit of degree at most $\lfloor d(\ln d)^5\rfloor$ has log measure at least $H'\sim H$. Write $e(F)$ for the excess at width $n$ divided by $T$, and $`v_F`$ for the optimizing vector divided by $\sqrt T$. For fixed finite lists of polynomials of degree $o(T)$, bounded log measure and bounded $e$ we have

~~~math
     \|v_F\|^2=2e(F)+o(1),\qquad v_{FG}=v_F+v_G+o(1),\qquad
       \langle v_F,v_G\rangle\le o(1)
                 \quad\text{for coprime integral }F,G .               \tag{4}
~~~

These rules include the signed quotient estimate and the [power and substitution rules (8)](a-single-square-root-for-all-coprime-strides.md#the-angular-part-gives-the-entire-excess-at-this-width). Fix a diagonal subsequence on which, for every $a\ge1$,

~~~math
    e(P_a)\longrightarrow E_a,\qquad
    S_{\lceil n/a\rceil}(\alpha^a)/T\longrightarrow s_a .
~~~

Thus $`E_1=1`$, $`0\le E_a\le1`$ and $`\ell_a=1-s_a/2`$ for $a\ge2$. Fix a finite family of strides with all prime factors at least $Y$, let $M$ be their least common multiple, and take nonnegative weights $`w_a`$. Put

~~~math
       D_a=(1+E_a-s_a)_+,\qquad
       \Delta=\max_{q\ {\rm prime}}\sum_{a:\ q\mid a} w_a .
~~~

By [the rotation formula (10)–(11)](a-single-square-root-for-all-coprime-strides.md#grouping-the-losses-by-the-exact-order-of-a-rotation), the deficits $`1-E_a`$ are sums of nonnegative masses over divisors $j>1$ of $a$, of total mass $`1-E_M`$ over the divisors of $M$ greater than one. Each such divisor has a prime factor, so

~~~math
       \sum_a w_a(1-E_a)\le(1-E_M)\Delta .                            \tag{5}
~~~

We may take integer weights by scaling and continuity. Assume $\Delta>0$. For the rest of the proof keep only $`D_a>0`$ and $`w_a>0`$, retaining the original $M,\Delta$. All errors tend to zero with the record while this finite data stays fixed.

The proof of (6) in the prime stride note, **before** its irreducibility step, applies at every fixed $a$. Indeed the width is $\lceil n/a\rceil$, the minimal polynomial $`P_a`$ has log measure $aH$, and the [cyclotomic removal lemma](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md) allows any fixed power. The remaining factor $`B_a`$ is monic integral with unit constant coefficient, degree $o(T)$ and only nontorsion roots. With $`h_F=\ln M(F)`$ denoting log Mahler measure, the bounds are

~~~math
   h_{B_a}\le(1-D_a+o(1))aH\lt aH',\qquad e(B_a)\le4+o(1),
   \qquad -\langle v_{P_a},v_{B_a}\rangle
                        \ge D_a+e(B_a)+o(1).                        \tag{6}
~~~

In particular the strict bound holds also with $aH$ on the right. It follows directly by keeping the measure term in the minimizing volume estimate

~~~math
            1+h_{B_a}/(aH)+e(P_aB_a)\le s_a+o(1)
~~~

and using $`E_a\le1`$.

Set $`m_a=M/a`$. Form the sorted layers $`G_{a,i}`$ of $`B_a`$ at power $`m_a`$. At $z\ne0$ the multiplicity in $`G_{a,i}`$ is the $`i`$th largest among the multiplicities in $`B_a`$ of all $`m_a`$th roots of $z$, including zeros. These are monic integral polynomials by Galois invariance. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
                 \sum_{i=1}^{m_a} e(G_{a,i})\le e(B_a)+o(1).         \tag{7}
~~~

Indeed take width $2n$ on the left before subtracting the degrees. The measure error divided by $T$ is $o(1)$, since $`h_{G_{a,1}}\le m_a h_{B_a}`$ and the degrees are $o(T)$. Monotonicity and the [fixed width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give (7).

No root $\beta$ of $`B_a`$ satisfies $`\beta^{m_a}=\alpha_i^M`$ for a conjugate $`\alpha_i`$ of $\alpha$. Such a root would have degree at least $d$ and absolute logarithmic height $aH/d$, contradicting (6). Thus all the layers are coprime to $`P_M`$ and $`G_{a,1}(X^{m_a})`$ is coprime to $`P_a`$. Since $`B_a`$ divides this substitution, (4) on the quotient and the adjoint relation between powers and substitutions give

~~~math
         c(G_{a,1}):=-\langle v_{P_M},v_{G_{a,1}}\rangle
             \ge -\langle v_{P_a},v_{B_a}\rangle+o(1)
             \ge D_a+e(B_a)+o(1).                                   \tag{8}
~~~

Here raising the roots of $`P_a`$ to the $`m_a`$th power preserves their distinctness.

## How often a common factor repeats

Take a root $z$ of an irreducible factor $R$ in any first layer. Set $K=\mathbb Q(z)$ and let $S$ consist of the primes $q\mid M$ such that $z$ has **no** $`q^{v_q(M)}`$th root in $K$, with $`v_q`$ the usual exponent of $q$. The set depends only on $R$.

Suppose $R$ occurs in $`G_{a,1}`$, and choose a preimage $\beta$ with $`\beta^{m_a}=z`$ of maximal multiplicity in $`B_a`$. Write $L=\mathbb Q(\beta)$. We need two facts.

1. Some prime of $S$ divides $a$. Otherwise put $`C=\prod_{q\mid a}q^{v_q(M)}`$ over primes and $v=M/C$. The coprime root orders give a $\gamma\in K$ with $\gamma^C=z$ by Bézout. Since $\gcd(v,a)=1$, choose integers $u,w$ with $uv+wa=1$. Then $\delta=\gamma^u\beta^w\in L$ satisfies $\delta^M=z^{uv+wa}=z$. This unit is nontorsion, with absolute height $1/a$ times that of $\beta$. Its log measure is at most $`h_{B_a}/a<H'`$, since its degree is at most $[L:\mathbb Q]$. That degree is within the record cutoff because $`[L:\mathbb Q]\le\deg B_a=o(T)`$. This is impossible.
2. Every prime $q\in S$ not dividing $a$ divides $[L:K]$. Indeed $`m_a`$ contains the entire $q$-part of $M$, so $L$ contains a $`q^{v_q(M)}`$th root of $z$. If $q\nmid[L:K]$, taking the norm and using Bézout would give such a root in $K$.

All $[L:K]$ conjugates of $\beta$ over $K$ have its full multiplicity in $`B_a`$. Thus, putting $`t_a=|\{q\in S:q\nmid a\}|`$, the first-layer multiplicity of $R$ persists in at least $`Y^{t_a}`$ layers. This is where retaining the layers after the first pays for overlap between strides.

## Pooling all the layers

Pool $`w_a`$ copies of every $`G_{a,i}`$ and sort multiplicities at each irreducible factor in decreasing order, giving polynomials $`U_1,U_2,\ldots,U_J`$, with $`J=\sum_a w_a m_a`$. They satisfy

~~~math
     \sum_{j=1}^J e(U_j)\le\sum_a w_a e(B_a)+o(1)=Z+o(1).             \tag{9}
~~~

Indeed any fixed sorting network on $J$ entries works simultaneously on every multiplicity, replacing a pair by its lcm and gcd. Each comparison preserves eligibility for (4) and increases total excess by at most $o(1)$ by [submodularity (7)](a-summable-loss-for-prime-strides-inside-one-word.md#a-factor-shared-by-four-powers). Now use (7).

Fix $R$ and an integer multiplicity threshold $h\ge1$. Let $\delta$ be the total weight of strides for which the first layer has multiplicity at least $h$ at $R$, and let $`J_h`$ be the number of pooled layers reaching that threshold. Write $`s=|S|`$. Among the contributing first layers each stride meets $S$, so $\delta\le s\Delta$. When $\delta>\Delta$ we have $s\ge2$. The weighted sum of $`t_a`$ over contributing strides is at least $s(\delta-\Delta)$. Consequently the elementary linear bound on $`Y^{t_a}`$ for integer $`t_a`$ and Jensen's inequality give, respectively,

~~~math
   J_h\ge\delta+(Y-1)s(\delta-\Delta),\qquad
   J_h\ge\delta Y^{s(1-\Delta/\delta)}
                     \ge\delta Y^{\delta/\Delta-1}
                 \qquad (\delta>\Delta).                            \tag{10}
~~~

Define a nonnegative function

~~~math
      f(x)=\begin{cases}
          1 & 0\le x\le1,
          \\ 1/(2Y-1) & 1\lt x\le 2Y,
          \\ 1/(x\ln Y) & x>2Y .
          \end{cases}
~~~

Then $`\delta/\Delta\le\int_0^{J_h/\Delta} f(x)\,dx`$. Up to $1$ use $`\delta\le J_h`$. Between $1$ and $2Y$ use the first bound in (10) with $s\ge2$ when needed. Above $2Y$ the integral equals $`2+\ln(J_h/(2Y\Delta))/\ln Y`$, which suffices by the second bound in (10) if $\delta>2\Delta$.

Set $`\lambda_j=\int_{j-1}^j f(x/\Delta)\,dx`$. Summing the preceding cumulative inequality over the positive integer thresholds gives, for every irreducible $R$,

~~~math
       \sum_a w_a\mathop{\mathrm{mult}}_R G_{a,1}
              \le\sum_j\lambda_j\mathop{\mathrm{mult}}_R U_j,
     \qquad
       \sum_j\lambda_j^2\le\Delta\int_0^\infty f^2
                            =2C_Y\Delta .                            \tag{11}
~~~

Only the cumulative integrals matter. The coefficients need not be decreasing.

Round the $`\lambda_j`$ up to rational multiples of $1/b$ for a fixed integer $b\ge1$. After clearing denominators the multiplicity inequality gives a polynomial quotient coprime to $`P_M`$. It is eligible for (4) by the signed combination estimate on the fixed list. Thus (8), (9), (11) and Cauchy–Schwarz give, with $`\lambda'_j`$ the rounded values,

~~~math
 \begin{aligned}
     \sum_a w_a D_a+Z
        &\le \sum_a w_a c(G_{a,1})+o(1)
         \le \sum_j\lambda'_j c(U_j)+o(1)
        \\ &\le 2\sqrt{E_M Z\sum_j(\lambda'_j)^2}+o(1)
         \le Z+E_M\sum_j(\lambda'_j)^2+o(1).
 \end{aligned}
~~~

First pass along the records, then send $b$ to infinity. This proves $`\sum_a w_a D_a\le2C_Y E_M\Delta`$. Combining with (5) and $`2\ell_a\le1-E_a+D_a`$ gives

~~~math
              \sum_a w_a\ell_a\le C_Y\Delta .                       \tag{12}
~~~

The estimate includes arbitrary overlaps of prime divisors.

## Passing to all strides and to prime cycles

For a finite family, minimize $`\sum_q b_q`$ over nonnegative prime weights covering the $`\ell_a`$ as in (1). The dual maximizes $`\sum_a w_a\ell_a`$ over nonnegative weights with $`\sum_{a:q\mid a}w_a\le1`$ for each prime $q$. By (12) and finite linear programming duality the minimum is at most $`C_Y`$. Exhaust the strides by finite lists, extend the weights by zero, and take a coordinatewise subsequence. Every covering constraint has only finitely many terms and every finite partial sum stays at most $`C_Y`$. This proves (1).

Finally, for any prescribed finite list take a late record approximating the limits, rounding its width up to a multiple of all the strides. This costs $O(1)$ in the logs for the fixed list. Apply the [repetition and reduction argument](a-summable-loss-for-prime-strides-inside-one-word.md#the-count-in-one-prime-cycle). Its auxiliary prime tends to infinity, so is coprime to every listed stride. Splitting positions modulo that prime therefore gives the same independent copies at every composite stride too. The full binary partition through length $2N$ survives on a positive fraction of primes, giving the simultaneous approximation and the optional restrictions. This proves the theorem.

The lower bound on losses needed to decide (3) remains open.
