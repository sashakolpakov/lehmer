# Every interior position has vanishing relative phase energy

The [sparse entropy theorem](sparse-poisson-digits-carry-the-full-entropy.md#statement) forces a stronger phase bound in the interior than at the ends. It even suffices to test the phases against sparse signed relations. We give the finite inequality first.

## A finite estimate using only short signed relations

Let $a_0,\ldots,a_{n-1}$ be successive iterates of an automorphism of an abelian group, starting at any point. Let $L_m$ be the log number of binary sums on the first $m$ positions. Let $b_m(t)$ be the entropy of the sum of independent Bernoulli digits of mean $t$ on those positions.

Fix $1\le m\le n$, $0<q\le1/8$ and a positive integer $r$. Write

~~~math
       D=\frac{L_m-b_m(q)}{mq}+4q,\qquad
       B=\Pr\{\mathop{\mathrm{Bin}}(m-1,2q)\ge r\}.
~~~

Take any vector $z$ in $(\mathbb R/\mathbb Z)^n$ such that

~~~math
 \sum_i v_i z_i=0\pmod1\quad\text{whenever}\quad
 v\in\{-1,0,1\}^n,\quad
 \sum_i v_i a_i=0,\quad
 |\{i:v_i=1\}|,\ |\{i:v_i=-1\}|\le r .                           \tag{1}
~~~

For a consecutive interval $I$ write $`E_I(z)=\sum_{i\in I}\|z_i\|^2`$, using distance to the nearest integer.

**Finite inequality.** There is a single $0\le j<m$ such that for every interval $I=[a,a+m)$ inside the word and every $z$ satisfying (1),

~~~math
    \boxed{\displaystyle
        \exp\!\left(-8\pi^2 q\,\frac{E_I(z)}{\|z_{a+j}\|^2}\right)
                       \le 2\sqrt D+4B }                            \tag{2}
~~~

whenever $z_{a+j}\ne0$. In particular (2) bounds the fraction of **total** energy at every position $m-1\le i\le n-m$, by taking $a=i-j$ and increasing the numerator to the total energy.

### Differentiating the binomial average

Write $P$ for the law of the $m$-site sum at bias $t$ and $P_{i,b}$ for the law conditional on digit $i$ being $b$. Varying one parameter at a time in the finite distribution gives

~~~math
       b_m'(t)=\sum_{i\lt m}
          \big(D_{\rm KL}(P_{i,1}\Vert P)-D_{\rm KL}(P_{i,0}\Vert P)\big).
~~~

The second divergence is at most $-\ln(1-t)\le4q$ for $q\le t\le2q$. Integrate on this interval and use $b_m(2q)\le L_m$. For some $t$ and $j$ the first divergence is at most $D$. Thus for total variation distance,

~~~math
      \|P_{j,1}-P_{j,0}\|_{\rm TV}
          =\frac{\|P_{j,1}-P\|_{\rm TV}}{1-t}
          \le\frac{\sqrt{D/2}}{1-t}\le\sqrt D .
~~~

The same estimate holds on all translates of the interval at this relative position since the automorphism preserves all equalities of sums.

### Recovering a phase from a sum

On each fiber of the binary sum on $I$, the phase $\exp(2\pi i\sum_{l\in I}b_l z_l)$ is constant among words with at most $r$ ones by (1). Extend it arbitrarily by a unit complex number to the remaining fibers. Under either conditioning at $i=a+j$ the exceptional probability is at most $B$. Consequently the difference of conditional phase means has modulus at most $2\sqrt D+4B$. The same holds after multiplying $z$ by any integer.

Choose a positive integer $`u\le1/\|z_i\|`$ with $`u\|z_i\|\in[1/4,3/4]`$, for example by rounding $`1/(4\|z_i\|)`$ up. By independence the difference has modulus

~~~math
 |e^{2\pi i u z_i}-1|
     \prod_{l\in I\setminus\{i\}}
       \sqrt{1-4t(1-t)\sin^2(\pi u z_l)}
       \ \ge\ \exp\left(-8\pi^2q\, E_I(z)/\|z_i\|^2\right).
~~~

Indeed the first factor exceeds one. For $0\le x\le3/4$ we have $\tfrac12\ln(1-x)\ge-x$ by concavity of $\tfrac12\ln(1-x)+x$ and the endpoint values. This proves (2).

## Consequences at small log measure

Use either the [selected inputs in prime cycles](the-full-random-subset-and-fractional-moment-laws.md#statement), with $a_i=x^i$ and $H$ the log count per site, or a sequence of nontorsion algebraic units with $a_i=\alpha^i$, $H=\ln M(\alpha)\to0$ and $d\ln n=o(nH)$, $n\to\infty$. In the prime setting $H\to0$ under failure of uniform growth. Write $M=nH$ in both settings. Use $r=\lfloor\eta M\rfloor$ in (1) for any fixed $\eta>0$. Define

~~~math
    w_i=\sup_{z\ne0\text{ satisfying (1)}}
               \frac{\|z_i\|^2}{E_{[0,n)}(z)}
~~~

with empty supremum zero.

**Theorem.** For every fixed $0<\delta<1/2$,

~~~math
  \boxed{\displaystyle
      \max_{\delta n\le i\le(1-\delta)n} w_i=o(H),\qquad
      \max_{i\lt n}w_i=O_\eta(H),\qquad \sum_i w_i=o(M).
           }                                                        \tag{3}
~~~

In particular in the prime case this holds at **all** frequencies $z_i=h x^i/p\bmod1$, using integer representatives of the field elements. It also holds for phases from all characters at the unit. The first conclusion saves a factor tending to zero over a bound of order $H$.

For the interior choose $m=\lfloor\delta n\rfloor$ and $q=cH$ with $0<c<\eta/8$ fixed. The [entropy theorem](sparse-poisson-digits-carry-the-full-entropy.md#statement) and its embedding bound give $L_m\le mH+o(M)$ and $b_m(q)\ge mH-o(M)$. At the selected primes use the exact binary lift of log measure $H'\sim H$, taking $q=cH'$ in (2). Thus $D=o(1)$ and $B=o(1)$ since $M\to\infty$. Now apply (2).

For all positions use a block of length $l=\lfloor n/2\rfloor$ having the specified position $i$ as an endpoint. At bias $t=cH$ the mutual information of that digit with the block sum is

~~~math
              b_l(t)-b_{l-1}(t)\le L_l/l\le(1+o(1))H .
~~~

Indeed conditioning leaves a translated block of length $l-1$. The increments are decreasing since adding independent digits to the far end only loses information. Thus $D_{\rm KL}(P_{i,1}\Vert P)\le 2/c$ on this block. The affinity $\sum_y\sqrt{P_{i,1}(y)P(y)}$ is at least $e^{-1/c}$ by Jensen. By Cauchy–Schwarz, total variation is at most $\sqrt{1-e^{-2/c}}$. Dividing by $1-t$ gives $`\|P_{i,1}-P_{i,0}\|_{\rm TV}\le 1-\kappa`$ for some $\kappa>0$ depending only on $c$, eventually.

If the second estimate of (3) failed, along a subsequence $`\|z_i\|^2/(H E_{[0,n)}(z))`$ would tend to infinity. Under either conditioning the real phase sum in turns has variance at most $`t E_{[0,n)}(z)=o(\|z_i\|^2)`$ using centered representatives. The conditional centers on the circle are separated by $`\|z_i\|`$. By Chebyshev, disjoint arcs of radius $`\|z_i\|/3`$ would distinguish the two laws with error tending to zero. Recovery from the block sum costs another $o(1)$ by (1) and the binomial tail. This contradicts the total variation bound. Summing over the two ends and the interior and then sending $\delta$ to zero proves the last assertion.

## Rank of the short relations

Let $V$ be the real orthogonal complement of the signed relation vectors in (1), and let $\Pi$ be its orthogonal projection. For any nonzero $v\in V$, a sufficiently small multiple reduced modulo one satisfies (1) with exactly the same squared coordinate fractions. Taking the supremum for each position gives

~~~math
      \|\Pi e_i\|^2=\sup_{v\in V\setminus\{0\}} v_i^2/\|v\|_2^2\le w_i .
~~~

Use zero when $V=0$. Taking the trace gives

~~~math
         \boxed{\displaystyle \dim V=o(nH).}                         \tag{4}
~~~

In particular for every fixed $\eta>0$ there are $n-o(nH)$ independent relations between sums of at most $\eta nH$ distinct powers on each side. This statement concerns the real rank. Equation (3) also tests finite-order characters, whose phases need only solve the relations modulo one.

## The sum bound without shift structure

Take any list of $n$ elements of an abelian group with binary log support at most $M+o(M)$, where $M\to\infty$ and $M=o(n)$. Assume for arbitrarily small fixed $\lambda>0$ that independent Bernoulli digits of mean $p=\lambda M/n$ give a sum of entropy at least $M-o(M)$. Then with the same cutoff $r=\lfloor\eta M\rfloor$,

~~~math
                      \sum_i w_i=o(M).                              \tag{5}
~~~

This applies inside any set in the [prime cycle theorem](sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement) whose log support is asymptotic to the lower bound there and tends to infinity, taking $n$ here to be the size of that set.

Suppose instead $W=\sum_i w_i\ge\delta M$ for a fixed $\delta>0$. Take $\lambda,c>0$ sufficiently small in terms of $\delta,\eta$, with $\lambda$ as in the hypothesis. Use independent baseline bits $A_i$ of bias $p$ and extra independent bits $B_i$ with biases $p_i=c M w_i/W$. Let $U_i=\max(A_i,B_i)$ and let $S$ be its sum on the list. Conditional on $B$, the only lost baseline digits are at the ones of $B$. Each costs at most the binary entropy $h_2(p)$ by subadditivity. Hence

~~~math
       \mathsf I(B;S)\le o(M)+cM h_2(p)=o(M).                        \tag{6}
~~~

Reveal $B_i$ in order of decreasing $w_i$. Use indices $i$ with $w_i\ge\delta M/(2n)$, accounting for at least half of $W$. Pick a phase vector for each such $i$ with $`\|z_i\|^2\ge w_i E_{[0,n)}(z)/2`$ and positive energy. Given the previously revealed extra bits and either value of $B_i$, the real phase sum using centered representatives has variance at most

~~~math
   (p+p_i) E_{[0,n)}(z)
      \le (4\lambda+2c)\|z_i\|^2/\delta .
~~~

Earlier digits have variance at most $p$, later digits at most $p+p_i$ by the ordering. The two possible conditional means differ by $(1-p)z_i$ in turns. For sufficiently small $\lambda,c$, Chebyshev distinguishes the means on the circle with error at most $1/10$ under either value, given the past.

The phase is recoverable from $S$ whenever at most $r$ bits of $U$ are one. Under either conditioning on $B_i$ alone, this fails with probability $o(1)$ uniformly in $i$, since the other independent bits have total mean at most $(\lambda+c)M<\eta M/2$. Thus averaged over the common law of the past the two conditional sum laws have total variation distance at least $1/2$. Pinsker and Jensen give conditional mutual information at least $2p_i(1-p_i)(1/2)^2$ on average. Summing gives a positive multiple of $cM$, contradicting (6). This proves (5).

## What would suffice for uniform growth

It would suffice to construct, along any putative sequence of selected inputs, phases satisfying (1) with one interior fraction at least $c_0 H$ for fixed $c_0,\delta,\eta>0$. Alternatively it would suffice to show that the short signed relations have codimension at least $c_0 M$ there. The estimates above give necessary conditions on a counterexample. Neither construction has been established.
