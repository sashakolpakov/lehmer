# Counting the two-evaluation relations and an Abel test for their lengths

## The finite coefficients

The [single-pair test](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#two-evaluations-of-the-same-short-word) asks for a length $O(\ln n)$ at every eligible relation. Here we use an **average** of lengths and get a summability criterion. We also bound how often a positive fraction of relations can require a large length.

At each integer index $j=s\ge 2$ put

~~~math
 r=\text{least prime at least }10^7s^4,\quad
 b=\lceil r/10^7\rceil,\qquad q=2^b,\qquad n=2^{sb}.
~~~

Then $s^4\le b\le 2s^4$, $5\cdot10^6 b\le r\le2\cdot10^7 b$ and $\ln n=s\ln q$. Write $N=2s+1$. Draw $F\in\mathbb Z[X]$ uniformly by choosing its $N$ coefficients independently from $`[-q,q]_{\mathbb Z}`$. The zero polynomial is counted as ineligible.

Form $G$ as in the [integer test](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#passing-to-an-integer-divisibility-test), removing powers of $X$ and cyclotomic factors from the primitive gcd of $F(X),F(X^r)$. **Eligible** means $G\ne1$. For large $j$ this is precisely existence of an $n$-bit prime $p$ and an $x$ of order at least $n$ with $F(x)=F(x^r)=0$. Write $`p_j`$ for the probability of eligibility. The sampling is uniform on coefficient vectors, so a relation with many prime roots gets the same weight as any other eligible relation.

For an eligible $F$ let $m(F)$ be the first length with ternary polynomials $f,g$ of degree below that length such that

~~~math
                G\mid f-qg,\qquad \gcd(G,g)=1
                       \quad\text{over }\mathbb Q .                   \tag{1}
~~~

For the estimates below one can also use the first length giving $f(x)=qg(x)\ne0$ simultaneously at every eligible prime root, by the [comparison (14)](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#the-same-two-words-at-every-prime). The two lengths can impose different conditions at repeated factors. Use $+\infty$ if no such length exists.

Define the nonnegative numbers

~~~math
 \begin{aligned}
     \lambda&=(\ln 2)/10^7,\qquad
     T(F)=\frac{\lambda m(F)}{\ln n+\lambda m(F)},
     \\ a_j&=
     \begin{cases}
       \mathbb E[T(F)\mid F\text{ eligible}],&p_j\ge1/n,
       \\ 0,&p_j<1/n .
     \end{cases}
 \end{aligned}                                                        \tag{2}
~~~

The cutoff discards a scale only when the probability of the starting condition already has a power saving. Use $T(F)=1$ for infinite length. The average uses only the integer test (1) and the lengths are finite on all sufficiently large eligible inputs by the first-length theorem.

**Theorem.** The following three conditions are equivalent.

1. There is uniform exponential growth of binary sums at all sufficiently large primes, using the bit length and order at least the bit length.
2. There is an absolute $\epsilon>0$ with $`p_j\le n^{-\epsilon}`$ at arbitrarily large $j$.
3. The series $`\sum_{j\ge2}a_j/j`$ converges, equivalently $`\sup_{0<z<1}\sum_{j\ge2}a_j z^j/j<\infty`$.

Unconditionally,

~~~math
       \boxed{\displaystyle
        \sum_{2\le j\le J}\frac{a_j}{j}\le 3\ln\ln J+O(1),\qquad
        \sum_{j\ge2}\frac{a_j z^j}{j}\le 3\ln\ln\frac1{1-z}+O(1)
                          \quad(z\uparrow1).}          \tag{3}
~~~

More precisely the first sum is $`\ln(1/V_{J+1})`$ plus a convergent correction, where $`V_J`$ is given below. The log differences of the truncated, normalized negative log probabilities in (6) recover the individual terms up to an absolutely summable error. An absolute bound independent of $J$ remains open.

A [modified average](#a-correction-with-a-uniform-tail-estimate) recovers the log change between two indices with error bounded by a constant divided by the starting index.

There is also a pointwise statement for most relations. Fix $`0<\epsilon<1`$. Among the dyadic indices $j=2^i$ with $1\le i\le J$ and $`p_j\ge1/n`$, except for $O((1+\ln J)/\epsilon)$ of them, **all but a fraction $\exp(-c s^3)$** of the eligible polynomials satisfy

~~~math
                            m(F)\le(\epsilon/\lambda)\ln n             \tag{4}
~~~

for some absolute $c>0$. This is a conditional fraction among eligible polynomials only. If growth fails then $`p_j\ge1/n`$ at every sufficiently large index. Thus (4) by itself cannot exclude failure. We need to control the total contribution, including the exceptional indices.

## The probability of eligibility

For a monic irreducible polynomial $P$ of a nontorsion unit put $d=\deg P$, $`H_P=\ln M(P)`$ and $`h_P=H_P/\lambda`$. Define

~~~math
       z_j(P)=\frac{2d}{2s+1},\qquad
       v_j(P)=z_j(P)+(1-z_j(P))h_P,\qquad
       V_j=\min\left(1,\inf_{d\le s}v_j(P)\right).
~~~

Terms below one have $`H_P<\lambda`$, so the minimum below one is attained by boundedness of the coefficients at fixed degree and measure. For any factor with $`h_P<1`$, its cost decreases as $s$ increases, and more factors become available. Consequently

~~~math
  V_j\downarrow\min(1,H_*/\lambda),\qquad
        V_j\gg \left(\frac{\ln\ln(3j)}{\ln(2j)}\right)^3,                         \tag{5}
~~~

where $`H_*`$ is the infimum of the log measures. The lower bound follows by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), with the bounded degrees handled by finiteness. The limiting identity follows by holding each fixed $P$ as $j$ increases.

The counting estimate is

~~~math
  \boxed{\displaystyle
       \min\left(1,\frac{-\ln p_j}{N\ln q}\right)=V_j+O(s^{-3}).}     \tag{6}
~~~

At zero probability the truncated left side is one. This proves the equivalence with condition 2 since $N\ln q\sim2\ln n$.

For the upper bound on probability, each factor $P$ of $G$ has $d\le s$, $`H_P\le10^{-6}`$ and

~~~math
             L=P P_r\mid F,\qquad \ln M(L)=(r+1)H_P ,
~~~

where $`P_r`$ has the powered roots, by [the two-evaluation argument (3)](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#passing-to-an-integer-divisibility-test). There are at most $\exp(O(s^2))$ possible $P$ since each coefficient has magnitude at most $2^s e^{10^{-6}}$. The $N-2d$ coefficients of $F/L$ are integral and of magnitude at most

~~~math
                  2^{2s} M(F/L)\le 2^{2s}\sqrt N q e^{-(r+1)H_P}.
~~~

This follows by expanding in the roots. If the right side is below one there is no nonzero multiple. Otherwise count the possible integral coefficients and divide by $(2q+1)^N$. The probability of a nonzero multiple is at most

~~~math
            \exp\big(-N(\ln q)v_j(P)+O(s^2)\big),                     \tag{7}
~~~

using $`(r+1)H_P=h_P\ln q+O(1)`$. Sum (7) over $P$.

For the reverse direction let $`V_j<1`$ and choose an attaining $P$. The polynomial $L$ has $`\|L\|_1\le 2^{2s}\exp((r+1)H_P)`$. When $`\|L\|_1\le q`$ take all nonzero integer polynomials of degree at most $2s-2d$ with coefficients bounded by $`\lfloor q/\|L\|_1\rfloor`$. Multiplication by $L$ gives distinct eligible $F$. Their number is at least $`(q/\|L\|_1)^{N-2d}`$, giving the reverse bound in (7) with $`v_j(P)=V_j`$ and an error of size $O(s^2)$ in the logarithm. If $`\|L\|_1>q`$, then $`(1-h_P)\ln q=O(s)`$, so $`1-V_j=O(s^{-3})`$. This proves (6) in all cases.

In particular on every index with $`p_j\ge 1/n`$, we have $`V_j\le0.6`$ for large $j$. Applying (7) only to factors with $`v_j(P)>V_j+s^{-2}`$ and dividing by $`p_j`$ gives

~~~math
 \Pr\left\{\exists P\mid G:\ v_j(P)>V_j+s^{-2}\ \middle|\ F
                    \text{ eligible}\right\}\le e^{-c s^3} .        \tag{8}
~~~

Indeed the loss in the exponent is $N(\ln q)s^{-2}\gg s^3$, larger than both counting errors. Every irreducible factor of $G$ is covered by this estimate, including one with a repeated occurrence.

In fact outside this exception each factor has strictly smaller log measure than **any** nontorsion unit of lower degree. Otherwise use that competitor in $`V_j`$. Since $`h_P\le v_j(P)\le0.61`$, decreasing the degree by at least one and not increasing $`h_P`$ decreases the cost by at least $0.78/(2s+1)>s^{-2}$ for large $s$. In particular no distinct conjugates of such a factor have torsion quotient, by the [class-product argument](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#returning-to-the-finite-question).

There is also a stronger bound for the chance that $G$ has **two or more factors counted with multiplicity**. On the same retained indices this conditional probability is at most $`\exp(-c V_j s^5)`$. Indeed every powered factor has log measure $`rH_P\gg s^4(\ln\ln s/\ln s)^3`$ by the degree bound in (5). Hence no powered factor is an original factor of $G$, by (3) of the single-pair test. For two occurrences $`P_1,P_2`$ the product $`P_1 P_2 P_{1,r} P_{2,r}`$ therefore divides $F$, also for a repeated occurrence. Apply the counting argument (7) to that product, using $`z=z_j(P_1)+z_j(P_2)<1`$ and $`h=h_{P_1}+h_{P_2}`$. Its cost is $v=z+(1-z)h$. If $v>0.7$, then $`v-V_j\ge0.1`$. Otherwise $z,h\le0.7$, so

~~~math
 v-v_j(P_1)=(1-h_{P_1})z_j(P_2)+(1-z)h_{P_2}
                 \ge0.3\,v_j(P_2)\ge0.3\,V_j .
~~~

In either case the excess is at least a constant times $`V_j`$. The logarithm of the number of pairs and the counting errors are $O(s^2)$, which is absorbed in the stated estimate by (5).

## The sum of the lengths and the change of the minimum

Write

~~~math
    \widehat V_j=\min(1,-\ln p_j/(N\ln q)).
~~~

Each of these is positive, since the zero vector is ineligible. We prove

~~~math
       \boxed{\displaystyle
            \sum_{j\ge2}\left|\frac{a_j}{j}
                      -\ln\frac{\widehat V_j}{\widehat V_{j+1}}\right|
                         <\infty .}                                  \tag{9}
~~~

First replace $`\widehat V_j`$ by $`V_j`$ throughout (9). The cost is summable by (5)–(6) since $`\sum_j j^{-3}/V_j<\infty`$. If $`H_*\ge\lambda/2`$ we have $`V_j\ge1/2`$. Then $`p_j<1/n`$ for all sufficiently large $j$, since $(N/2)\ln q-\ln n=(\ln q)/2$ dominates the $O(s^2)$ counting error. In this case (9) follows by monotonicity of $`V_j`$ and its positive limit. If $`H_*<\lambda/2`$, then $`p_j\ge1/n`$ eventually by (5)–(6). Work on this tail.

For each eligible $F$ outside the exception in (8), select a factor $P\mid G$ maximizing $`d/H_P`$, and abbreviate

~~~math
           z=z_j(P),\qquad h=h_P,\qquad v=v_j(P)=h+z(1-h),
           \qquad u=\frac{z(1-h)}{V_j}.
~~~

Here $h,z\le v\le0.61$ for large $j$ since $`v<1`$ implies $`h<1`$. The [first-length estimate (5)](one-pair-of-binary-differences-for-every-prime-root-of-a-digit-relation.md#the-first-length-including-all-multiplicities) gives

~~~math
     \frac{\lambda m(F)}{\ln n}
           =\left(1+\frac{1}{2s}\right)\frac zh
                       +O\left(\frac{(\ln(2s))^7}{s^4}\right).
~~~

Thus $T(F)=z/(h+z)+O(1/s)$. This is uniform even for large $z/h$, since a relative increment of size $1/(2s)$ in $t\ge0$ changes $t/(1+t)$ by at most $1/(2s)$. Now

~~~math
         \frac z{h+z}-\frac{z(1-h)}v=\frac{zh^2}{(h+z)v}\le z .
~~~

Since $`v-V_j\le s^{-2}`$, we obtain

~~~math
               T(F)=u+O(z+1/s+s^{-2}/V_j).                           \tag{10}
~~~

The additive error $z$ is paid by the **ordinary** decrease of $`V_j`$. In fact $d\le s-1$ for large $s$ since $z\le0.61$. The same $P$ is admissible at both adjacent indices. Write $`\Delta_j=V_j-V_{j+1}`$. Using $j=s$, we have

~~~math
       \Delta_j\ge\frac{2z(1-h)}{2s+3}-s^{-2},\qquad
       \Delta_{j-1}\le\frac{2z(1-h)}{2s-1}+s^{-2}.                   \tag{11}
~~~

In particular $`z/s\ll\Delta_j+s^{-2}`$. Also $u=O(1)$ by (5) and $`v\le V_j+s^{-2}`$.

Define $`D_j=\Delta_j/V_j`$. Dividing (11) by $`V_j`$ and accounting for the factors $2s/(2s\pm O(1))$ gives

~~~math
       D_{j-1}-O(s^{-2}/V_j)\le u/s
                      \le D_j+O(s^{-2}/V_j).
~~~

Here we used $`V_{j-1}\ge V_j`$ on the left. Combine with (10), and average, using $0\le T(F)\le1$ on the exceptional fraction in (8). For a nonnegative sequence $`E_j\ll\Delta_j+j^{-2}/V_j`$ we get

~~~math
                  D_{j-1}-E_j\le a_j/j\le D_j+E_j ,
                   \qquad \sum_j E_j<\infty .                        \tag{12}
~~~

The difference $`D_j-a_j/j`$ has summable negative part. Its partial sums are bounded above by telescoping the other side of (12). Hence $`\sum_j|D_j-a_j/j|<\infty`$. Finally $`D_j=O(1/j)`$ by testing a minimizer at $j+1$ at index $j$, using $`z_{j+1}\le0.61`$ there. Thus $`\ln(V_j/V_{j+1})=D_j+O(j^{-2})`$, proving (9).

Consequently for some finite real constant $K$,

~~~math
                  \sum_{2\le j\le J}\frac{a_j}{j}
                          =\ln(1/V_{J+1})+K+o(1).                   \tag{13}
~~~

By (5) this proves the equivalence with condition 3, including the Abel formulation by monotone convergence. It also gives the first part of (3). To obtain the Abel bound take $J=\lceil1/(1-z)\rceil$. The remaining tail is at most $`\sum_{j>J}z^j/J\le1`$. This argument retains the possible unbounded growth of $`\ln(1/V_{J+1})`$.

## The exceptional scales

On an index with $`p_j\ge 1/n`$ compare the same factor at $j$ and $2j$ instead of $j+1$. Outside (8),

~~~math
       V_j-V_{2j}\ge \frac{2s}{4s+1}z(1-h)-s^{-2}.
~~~

Hence $`T(F)\ll\ln(V_j/V_{2j})+1/j`$ by the formula preceding (10) and $`V_j\gg j^{-1}`$, since $`z/(h+z)\le z/V_j`$ and $1-h\ge0.39$. This estimate is pointwise, with the same right side for every such $F$. It also applies if only finitely many indices are active, taking sufficiently large indices in the argument.

For $j=2^i$ the logarithms telescope, with total $O(1+\ln J)$ for $1\le i\le J$ by (5). All but $O((1+\ln J)/\epsilon)$ of these bounds are at most $\epsilon/2$. The inequality $T(F)\le\epsilon/2$ implies (4). This proves the assertion on exceptional scales.

The estimate (9) shows exactly where a boundedness argument is needed. A bound on the fraction of exceptional indices does not control their cumulative log decrease. Proving summability in (9) for the terms $`a_j/j`$ themselves would give uniform growth.

## A correction with a uniform tail estimate

One can also bound the accumulated error from any specified starting index without knowing the gap. Put $`W_j=\min(1/2,V_j)`$ and $`\widehat W_j=\min(1/2,\widehat V_j)`$. At indices with $`p_j\ge 1/n`$ replace $T(F)$ in (2) by

~~~math
  t=\frac{\lambda m(F)}{(1+1/(2s))\ln n},\qquad
  U(F)=1-\frac{2}{1+t+\sqrt{(1+t)^2-4t\widehat W_j}} .
~~~

Use the limiting value one at $t=\infty$. Write $`a'_j`$ for the resulting coefficients, keeping zero on the discarded indices. Uniformly in $B\ge A$ for large $A$,

~~~math
     \boxed{\displaystyle
        \sum_{j=A}^B\frac{a'_j}{j}
                  =\ln\frac{\widehat W_A}{\widehat W_{B+1}}
                          +O(1/A).}                                  \tag{14}
~~~

Indeed on the retained indices $`V_j\le s/(2s+1)+O(s^{-3})<1/2`$. For this proof use tolerance $`K_0/s^3`$ in (8) for a sufficiently large absolute $`K_0`$. The same proof gives an exceptional fraction $e^{-c' s^2}$, since $`K_0 N(\ln q)/s^3`$ dominates the absolute $O(s^2)$ counting errors. With the same factor as in (10), substituting $t=z/h$ and $v$ for $`\widehat W_j`$ gives precisely $z(1-h)/v$. To verify this solve $v=(1+t)h-th^2$ using the smaller root, which is $h$ since $`2th=2z<1+t`$. The expression is Lipschitz in both variables for $t\ge0$ and second argument between zero and $0.61$, since the square root is at least $\sqrt{0.39}(1+t)$. Thus $`U(F)=u+O(s^{-2}/V_j)`$ outside this smaller-tolerance exception. This removes the $O(z)$ in (10).

Write $`D'_j=(W_j-W_{j+1})/W_j`$. These numbers are $O(1/j)$ by testing a minimizer at $j+1$ whenever $`V_{j+1}<1/2`$. At a retained index, replacing $V$ by $W$ in (11) leaves the forward difference unchanged and can only reduce the backward difference. Thus (12) holds with primes on $D,a$ and error $`O(j^{-2}+j^{-3}/V_j)`$, whose sum starting at $A$ is $O(1/A)$. Here we use the improved $O(s^{-3})$ error in (11) before division by $`V_j`$, as well as the bounded coefficient $u$. At a discarded index $`W_j\ge1/2-O(1/j)`$ by (6). Thus the total of $`D'_{j-1}`$ over discarded indices $j\ge A$ is $O(1/A)$, by monotonicity up to the last such index, or by taking limits if there are infinitely many. Summing the two inequalities gives the sum of $`D'_j`$ up to an error $O(1/A)$, including the endpoint terms. Replacing by logarithmic differences and then by the measured endpoints costs $O(1/A)$ by (5)–(6). This proves (14).

The estimate concerns the error of measuring a change, and supplies no upper bound independent of $B$ for the log ratio itself.
