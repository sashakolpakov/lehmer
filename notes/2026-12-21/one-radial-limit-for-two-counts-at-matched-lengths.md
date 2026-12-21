# One radial limit for two counts at matched lengths

Uniform growth means that for some $c>0$, at all sufficiently large $n$-bit primes and every multiplier of order at least $n$, the number of distinct binary sums of its first $n$ powers starting at one is at least $e^{cn}$.

Here are two tests. In the first, **one radial limit inferior equal to zero** suffices. In the second, **a bounded mean on arbitrarily long intervals** suffices, with no requirement that the bound be small. Both use the same two counts in the additive group of a prime field.

## Matching the lengths

Fix an integer $j\ge2$. Put

~~~math
           B=\frac{j(j+1)}2,\qquad M(L)=\left\lfloor\frac{j+1}2 L\right\rfloor .
~~~

At an $n$-bit prime $p$ use $A=2^{\lfloor n/4\rfloor}$ and multipliers $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. With independent binary choices in each set, define

~~~math
 \begin{aligned}
     Y(L)&=\left|\left\{\sum_{i=0}^{L-1}\epsilon_i x^i\right\}\right|,
      & W(L)&=\left|\left\{\sum_{i=0}^{M(L)-1}
                             \epsilon_i(A+i)^{j-1}x^i\right\}\right|,
      & Q(L)&=\frac{W(L)}{Y(L)^B}.
 \end{aligned}                                                       \tag{1}
~~~

Each count is of distinct residues. Write $`\mathbb E_p`$ for the uniform average over primes of the indicated bit length, and set empty maxima and sums to zero.

**Two counts.** At $n=M(N)$ set

~~~math
     a_N=\mathbb E_p\max_x\min(1,Q(N)),\qquad
                  G_j(z)=\sum_{N\ge2}a_N z^N .
~~~

Uniform growth is equivalent to

~~~math
        \boxed{\displaystyle
          \exists j\ge2:\quad\liminf_{z\uparrow1}(1-z)G_j(z)=0 .}      \tag{2}
~~~

Under growth, for all sufficiently large fixed $j$, $`a_N\le e^{-\delta_j N}`$ eventually for some $`\delta_j>0`$. Under failure, for every fixed $j\ge2$, $`\liminf_N a_N>0`$. Thus (2) can equivalently be replaced by $`\liminf_N a_N=0`$ at one order.

**Two successive scales.** At $t\ge1$ put $N=j^t$, $n=M(jN)=BN$. Evaluate both ratios at the **same** $p,x,A$. Define

~~~math
     R_t=\mathbb E_p\sum_x\frac{Q(jN)}{Q(N)},\qquad
     b_t=\min(t,R_t),\qquad F_j(z)=\sum_{t\ge1} b_t z^t .             \tag{3}
~~~

The cap guarantees convergence inside the disk. It can be omitted for the interval test. Uniform growth is equivalent to either of the following conditions at **one** fixed integer $j\ge2$,

~~~math
   \liminf_{h\to\infty}\inf_{s\ge0}
                 \frac1h\sum_{t=s+1}^{s+h} b_t<\infty ,
       \qquad\quad s,h\text{ integers},                              \tag{4}
~~~

~~~math
   \liminf_{z\uparrow1}(1-z)F_j(z)<\infty .                          \tag{5}
~~~

Under growth $`F_j`$ is entire for all sufficiently large fixed $j$. Under failure both lower limits are infinite for every fixed $j$. In (4) it even suffices for the **geometric** means of $`1+b_t`$ to stay bounded on arbitrarily long intervals.

These tests leave a positive estimate to prove. For example, it would suffice to bound the mean in (4) for some fixed $j$ along a sequence of intervals whose lengths tend to infinity. Letting $j$ grow with the interval length does not establish that assertion.

## Why the exponents match

For a fixed nontorsion algebraic unit $\alpha$ of degree $d$, log measure $H$ and minimal polynomial $P$, write $\nu$ for the number of conjugates on the unit circle. Let $`S_i(L)`$ be the log number of binary remainders at length $L$ modulo $P^i$. When $jH\le1/200$, the [triangular exponent (1)](the-triangular-exponent-for-repeated-binary-readings.md) gives

~~~math
    \begin{aligned}
      S_1(L)&=LH+\nu\ln L+O_P(1),
      \\ S_j(M(L))&=jM(L)H+B\nu\ln M(L)+O_{P,j}(1).
    \end{aligned}
~~~

Consequently the positive numbers

~~~math
       q_P(L)=\exp\big(S_j(M(L))-B S_1(L)\big)
~~~

lie between $`e^{-C_{P,j}}`$ and $`e^{C_{P,j}}`$ for every $L\ge1$. The exponent $B=1+2+\cdots+j$ cancels the logarithmic term. Taking $M(L)$ within one of $BL/j$ cancels the linear term as well. This works independently of how many conjugates lie on the circle. In the [earlier length series](the-neutral-contribution-to-the-scalar-length-series.md) the surviving power $N^{-\nu}$ required a test involving arbitrarily high derivatives.

## The direction from uniform growth

Take any sufficiently large prime in the test. Its multiplier has order at least $n$. Split an ordinary word of length $n$ into blocks of length $L$ and a possible shorter last block. The number of possible sums is at most $Y(L)^{\lceil n/L\rceil}$ by adding the scaled block sums, so

~~~math
                    \ln Y(L)\ge c n/\lceil n/L\rceil\ge cL/2
                            \qquad(1\le L\le n).
~~~

For (2), $\ln W(N)\le M(N)\ln2\le(B/j)N\ln2$ gives exponential decay for large fixed $j$. For (3) use $\ln Y(N)\le N\ln2$, $W(N)\ge1$ and fewer than $2^n$ multipliers. Then

~~~math
                  R_t\le\exp\big(BN(3\ln2-cj/2)\big).
~~~

This tends to zero faster than exponentially in $t$ for sufficiently large fixed $j$, proving all the assertions in this direction.

## A lower bound for the number of roots per prime

Suppose growth fails. Then there are infinitely many distinct monic irreducible unit polynomials $P$ with $`0<jH\le1/200`$. Indeed the ordinary negative log collision probability is at most the log support. The [ordinary collision estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) applied along a sequence of vanishing log support rates gives monic unit polynomials of arbitrarily small positive log measure, from each of which one can take a nontorsion irreducible factor.

For each fixed such $P$, at large $n$ the **average number** of eligible roots $x$ of $P$ per $n$-bit prime is at least $1/3$. The lower bound is independent of degree. Here are the details since just a positive proportion of primes depending on $P$ will not suffice in (3).

Write $X=2^{n-1}$ and use the [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) in $\mathbb Q(\alpha,\sqrt\alpha)$. The degree-one prime ideals over $(X,2X]$ have total log weight $`X+o_P(X)`$ by the [prime ideal theorem, equation (1.2)](https://arxiv.org/pdf/1508.00887#page=2). Indeed higher residue degrees contribute only $`O_P(\sqrt X\ln X)`$ to the total log weight. They reduce $\alpha$ to a square. Those of order at most $\sqrt p$ have total log weight at most

~~~math
       2\sum_{l\le\sqrt{2X}}\ln
           |\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^l-1)|
                   \le 2HX+O_P(\sqrt X),
~~~

using the bound $lH+d\ln 2$ on each summand. Outside the finite set of primes dividing the index of $\mathbb Z[\alpha]$, one root $x$ determines a unique degree-one prime of $\mathbb Q(\alpha)$, with at most two primes above it in the extension. Thus the average number of eligible roots is at least $`(1-2H)/2-o_P(1)`$ by the prime number theorem. This leaves room for the exclusions below.

For all but $`o_P(X/\ln X)`$ of the primes, every such root gives

~~~math
             Q(L)=q_P(L)\qquad\text{for all }M(L)\le n.              \tag{6}
~~~

Indeed use the [scalar encoding (9)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#preserving-all-orders-in-one-scalar-sum) at word length $n$. To recall the argument, a ternary difference $f$ gives a polynomial in the shift with coefficients $`\binom{j-1}{r}(T\,d/dT)^r f(\alpha)`$ in reverse order. For each nonzero coefficient the log absolute norm is at most $`nH+O_{P,j}(\ln n)<d\ln A`$ for large $n$. Thus vanishing at $A$ forces the constant coefficient to be zero by divisibility by $A$ in $\mathbb Z[\alpha]$. Divide by $A$ and repeat. This proves that a zero reading is equivalent to divisibility by $P^j$ over the integers.

At most $`\exp(jnH+O_{P,j}(\ln n))`$ different coefficient lists occur by norm packing at each embedding, using $`2^j n^j\max(1,|\beta|)^n`$ at the conjugate $\beta$. Each nonzero scalar value has log absolute norm $`O_{P,j}(n)`$ and therefore costs only $`O_{P,j}(1)`$ primes in the interval. The same exclusions for ordinary differences use order one. As $`jH<\ln 2`$, the excluded proportion tends to zero. Padding by zeros handles all shorter lengths at once. Removing these primes costs $`o_P(1)`$ in the average root count since each has at most $d$ roots. This proves (6) with at least $1/3$ root per prime on average.

For a single fixed $P$ at least a fraction $1/(3d)$ of the primes therefore have a witness to (6). At $n=M(N)$ this gives $`a_N\ge e^{-C_{P,j}}/(3d)`$ eventually, proving the converse in (2).

## Telescoping removes the polynomial-dependent constants

Fix any $k$ distinct polynomials as above, forming a set $\mathcal P$. Their reductions have disjoint root sets at all sufficiently large primes by the nonzero pairwise resultants. Apply (6) to each at $n=Bj^t$. The contributions in (3) add, so for all sufficiently large $t$,

~~~math
          R_t\ \ge\ \frac13\sum_{P\in\mathcal P}
                                   \frac{q_P(j^{t+1})}{q_P(j^t)} .
~~~

The right side is bounded in $t$ for this fixed finite list. Hence the inequality holds also for $`b_t`$ once $t$ exceeds a threshold depending on the list. By arithmetic and geometric means,

~~~math
       \ln(1+b_t)\ \ge\ \ln(k/3)
            +\frac1k\sum_{P\in\mathcal P}
                     \big(\ln q_P(j^{t+1})-\ln q_P(j^t)\big).
~~~

On summing over any interval of $h$ consecutive positive integers the last term telescopes after the threshold. The omitted initial part has bounded length depending only on the list and $j$, and $`\ln(1+b_t)\ge0`$ there. Thus uniformly in $s\ge0$,

~~~math
         \frac1h\sum_{t=s+1}^{s+h}\ln(1+b_t)
                  \ge \ln(k/3)-O_{\mathcal P,j}(1/h).                \tag{7}
~~~

First let $h$ grow, then let $k$ grow. This proves divergence of the geometric means, and therefore the assertion on arithmetic means as well. This order of limits requires no uniform bound for $`C_{P,j}`$.

For (5) put $`D_h=\sum_{t=1}^h b_t`$. We have $`D_h/h\to\infty`$, hence by nonnegativity

~~~math
     (1-z)F_j(z)=(1-z)^2\sum_{h\ge1} D_h z^h\ \longrightarrow\ \infty
                           \qquad (z\uparrow1)
~~~

by comparison with any multiple of $h$ beyond a fixed cutoff. This is the Abelian step. The converse for this family comes from the two alternatives above. No conclusion about pointwise convergence of an arbitrary sequence from its Abel means is used.
