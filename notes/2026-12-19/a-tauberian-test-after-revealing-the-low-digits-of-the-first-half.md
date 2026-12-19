# A Tauberian test after revealing the low digits of the first half

We can give the observer the total sum **and** a growing number of low digits of the first sum. Even optimal use of the same number of arbitrary hints leaves an exact convergence test. All series below have nonnegative terms. The key finite inequality is a lower bound on the conditional entropy of a whole layer of residues.

The [list-size version](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md) uses just finite sums in one prime cycle and in the failure regime eventually allows at least as many guesses.

## One experiment at each dyadic width

For each sufficiently large $j$ put $n=2^j$. Take a prime $p$ of bit length $(2n)^2$ and a multiplier $x$ of order at least $(2n)^2$ minimizing the entropy of the ordinary fair binary sum of length $2n$. Write $S_{2n}$ for this entropy in nats and $b_{2n}=S_{2n}/(2n)$. Use the analogous minima $S_l,b_l$ at other lengths. Ties can be resolved arbitrarily.

At the selected pair generate independent fair bits $B_i$ and read

~~~math
       A=\sum_{0\le i\lt n}B_i x^i,\qquad
       B=\sum_{n\le i<2n}B_i x^i,\qquad Z=A+B .
~~~

Choose a nonzero signed binary difference of length $2n$ vanishing at $x$, and a monic irreducible integer factor $P$ vanishing at $x$ modulo $p$. Such a difference exists by the [transfer of the minimizing partitions](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). Put $d=\deg P$. At a root $\alpha$ of $P$ the partition of all these words by their sum is exactly the prime-cycle partition. In particular the integer coefficient vector of the first-half polynomial reduced modulo $P$ is determined by $A$. This is a finite calculation using monic division. Write $[A]_q$ for this vector reduced coordinatewise modulo $q$, with a single possible value at $q=1$.

Let $m$ be the largest power of two at most $\sqrt{\ln2}/(16\sqrt{b_{2n}})$, taking $m=1$ if this bound is less than one. Thus $[A]_m$ reveals the low $\log_2 m$ bits of each of $d$ integer coordinates. Define

~~~math
       T_j=\mathsf H(A\mid Z),\qquad
       R_j=\mathsf H(A\mid Z,[A]_m),\qquad
       r_j=\min_{F}\mathsf H(A\mid Z,F(A,Z)),
~~~

where the minimum allows arbitrary functions with at most $m^d$ outputs, including a different partition at every total. Thus $r_j\le R_j\le T_j$.

**Theorem.** Each of the following conditions is equivalent to the others.

1. For some $\delta>0$ every sufficiently large prime of bit length $l$ and every multiplier of order at least $l$ give at least $e^{\delta l}$ ordinary binary sums at length $l$.
2. The series $\sum_j R_j/S_{2n}$ converges, where $n=2^j$ in its summand.
3. Even the series $\sum_j r_j/S_{2n}$ converges.
4. The Abel sums, $\sum_j z^j r_j/S_{2n}$, remain bounded as $z\uparrow1$. The same statement with $R_j$ works.

If growth fails, eventually at every dyadic width,

~~~math
      \boxed{\quad
       \mathsf H([A]_{2m}\mid Z,[A]_m)
                  \ge\tfrac78 d\ln 2,\qquad
       r_j\ge \frac{T_j}{1+2\ln m}.
      \quad}                                                        \tag{1}
~~~

The first inequality concerns the whole next layer of binary digits, with the already revealed digits known. It does not assume independent prediction errors. The second permits replacing all the low digits by optimal side information. In the failure case the partial sums in condition 3 through $J$ are bounded below by an absolute positive multiple of $\ln(1+\ln(1/b_{2^{J+1}}))$ minus a constant.

## Hiding a uniform digit in two readings

Here is the finite inequality behind (1), including the random masks of the [information threshold test](../2026-12-18/a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#a-finite-experiment). Work with a unit of degree $d<n$ and two consecutive blocks of length $n$. Retain every position independently with probability $0<u\le1$. The retained bits are independent and fair. Denote the two sums again by $A,B$, and all mask data by $\mathcal M$. Write $h_l(u)$ for the mean entropy of a length-$`l`$ sum given its mask. At every integer $q\ge2$, put $v=u/(q-1)$. Then

~~~math
       \boxed{\quad
        \mathsf H([A]_q\mid A+B,\mathcal M)
            \ge d\ln q-\frac{(q-1)^2}{u}
                         \big(h_{n+d}(v)-h_{n-d}(v)\big).
          \quad}                                                    \tag{2}
~~~

Here residues are taken in $\mathbb Z[\alpha]/q\mathbb Z[\alpha]$. When binary partitions lift, the same statement holds for prime readings with their residues defined by the lift.

Scale by $\alpha^{-n}$ to put the cut at zero. This just permutes residue vectors since $\alpha$ is a unit. Use $A$ for the rescaled left reading. Split the right sum into $B_0$ on $[0,d)$ and $B_1$ on $[d,n)$. Give the observer $B_0$ as well. Independently choose $V$ with independent uniform digits in $[0,q)$ on $[0,d)$ and put $C=\sum_i V_i\alpha^i$. Consider the richer observation

~~~math
                         (A+C,\ B_1-C,\ B_0).
~~~

It determines the total. Given this observation, $[A]_q$ and $V$ determine each other by the power basis. Thus it suffices to bound the information the observation gives about $V$.

Write $s=q-1$. At each digit independently choose a uniform subset of $V_i$ colors among $s$ colors. The $s$ binary incidence rows $V_a$ add to $V$ and each individual row consists of fair independent bits since $\mathbb E V_i=s/2$. Give the retained positions in both outside blocks $[-n,0)$ and $[d,n)$ independent uniform colors. Reveal the coloring and the two readings

~~~math
                A_a+C_a,\qquad B_{1,a}-C_a
~~~

for each color, with $C_a$ the reading of $V_a$. These imply the original two readings by addition. Conditional on the masks, coloring and all incidence rows, the exterior noises are independent. By subadditivity the joint information about the full array of incidence rows is at most the sum of the separate informations. This argument does not require independence between the incidence rows. The unused $B_0$ costs nothing by independence.

For either side of one color, its outside mask has density $v=u/s$. The information about its middle row is the entropy increase from adding $d$ full fair bits at the adjacent end. For the negative sign complement these bits and use a constant translation. Adding a random density-$`v`$ subset of the middle gives at least $v$ times the full increase in expectation. Indeed the gain at each new bit is its information in the sum and decreases when independent noise is added. In a fixed exposure order, conditional on retaining a bit its mean gain is at least its gain when every preceding bit is present.

Consequently the two costs together are at most

~~~math
      \frac{h_{n+d}(v)-h_n(v)+h_n(v)-h_{n-d}(v)}v
               \le\frac{2d\,h_{n-d}(u)}{v(n-d)} .
~~~

The last inequality uses decreasing entropy increments in length at density $v$ and $h_l(v)\le h_l(u)$. Summing the first fraction over the $s$ colors proves (2). The second bound gives, when $d\le n/2$,

~~~math
       \mathsf H([A]_q\mid A+B,\mathcal M)
            \ge d\ln q-\frac{4d(q-1)^2}{un} h_{2n}(u).
                                                                    \tag{3}
~~~

## What is still hidden after the hints

Suppose growth fails. By the [minimum entropy criterion](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), $b_{2n}\to0$. Since the first $d$ binary sites are injective at the unit, $d\ln 2\le S_{2n}$, so eventually $d\le n/2$. Take $u=1$ and $q=2m$ in (3). For large $n$ we have $8(2m-1)^2b_{2n}\le(\ln2)/8$, giving

~~~math
          T_j\ge\mathsf H([A]_{2m}\mid Z)
                 \ge d\ln m+\tfrac78 d\ln2.
~~~

Subtracting at most $d\ln m$ for the revealed lower digits gives the first assertion of (1) by the chain rule. Even an arbitrary hint in the definition of $r_j$ removes at most $d\ln m$ nats. Therefore

~~~math
              r_j\ge d/2,\qquad
              T_j\le r_j+d\ln m\le (1+2\ln m)r_j .
~~~

This proves (1). In particular, just one further layer already leaves a positive amount of information per coordinate. For a sharper comparison, apply (3) with $q=4m$. This gives $T_j\ge d\ln m+g d$ with $g=(3/2)\ln2$, since $8(4m-1)^2 b_{2n}\le(\ln2)/2$. In particular

~~~math
                         T_j\le (1+(\ln m)/g)r_j .
~~~

The lower bound applies to the mean conditional entropy and makes no pointwise claim for an individual total.

## Why the logarithmic loss still permits an exact test

Write $a_j=b_{2^j}$. The total ambiguity at the chosen pair satisfies

~~~math
           a_j-a_{j+1}
             \le\frac{T_j}{2n}
             \le 2(a_{j+1}-a_{j+2}).                                \tag{4}
~~~

For the left inequality use $T_j=2h_n(1)-S_{2n}$ and $h_n(1)\ge S_n$ by the native minimum at $n$. For the right inequality use the same unit at all three lengths. Concavity gives

~~~math
          S_{4n}\le h_{4n}(1)
                  \le 3S_{2n}-2h_n(1)=2S_{2n}-T_j .
~~~

There is no need to lift the longer words at the original prime. If growth holds then the $a_j$ are bounded below, so (4) proves convergence even for $\sum T_j/S_{2n}$.

In the other direction put $w_j=1+\ln(1/a_j)$. The sequence is eventually nondecreasing, tends to infinity in the failure case and has increments at most $\ln 2$ since $S_{2n}\ge S_n$. For all sufficiently large $j$, (1) and (4) imply

~~~math
       \frac{r_j}{S_{2n}}
          \ge\frac{a_j/a_{j+1}-1}{1+2\ln m}
          \ge\frac{w_{j+1}-w_j}{w_{j+1}}
          \ge\frac12\ln\frac{w_{j+1}}{w_j}.                          \tag{5}
~~~

The last step uses $w_{j+1}\le2w_j$ and the logarithm bound at one. Summation proves divergence with the claimed lower bound. For any of the nonnegative sequences, monotone convergence as $z\uparrow1$ gives the Abel assertion. Quantitatively, taking $z=\exp(-1/J)$ retains at least $1/\mathrm e$ of the partial sum through $J$.

## A finite counting formulation of the remaining upper bound

Let $c(a)$ and $e(b)$ count representations by the actual left and right words, with their own powers of $x$. For the low digits use

~~~math
            D(z,v)=\sum_{a:\,[a]_m=v} c(a)e(z-a),
~~~

where only represented left sums enter. Then the summand in condition 2 is exactly

~~~math
          \frac1{2^{2n}S_{2n}}
              \sum_{a,b}c(a)e(b)
                \ln\frac{D(a+b,[a]_m)}{c(a)e(b)} .                   \tag{6}
~~~

Zero products are omitted. No enumeration of arbitrary hints is needed here. The remaining task is to bound the sum of (6) over the dyadic widths. For example
$R_j/S_{2n}=O(1/(j(\ln j)^{1+\epsilon}))$ for a fixed $\epsilon>0$ would suffice. Formula (5) rules out any such estimate if growth fails. The finite residue bound alone gives no summable upper estimate.

## A sufficient bound on the unrevealed entropy per position

There is also a test without the entropy denominator in (6). If growth fails, then

~~~math
       \boxed{\displaystyle
            \limsup_{j\to\infty}
              \frac{j^4}{(\ln j)^2}\frac{r_j}{2^{j+1}}
                       \ \ge\ \frac{27}{4(\ln2)^2}.}        \tag{7}
~~~

In particular an upper bound strictly below this number for $R_j$ in place of $r_j$ suffices for uniform growth. This includes $R_j=O(2^j/j^4)$.

Indeed the [lower estimate (7) for the minimizing entropy](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives

~~~math
             a_j\ge\left(\frac9{4(\ln2)^3}-o(1)\right)
                           \frac{(\ln j)^3}{j^3}.
~~~

Consequently $\ln m\le(3/2+o(1))\ln j$. If a fixed $C$ strictly below the right side of (7) bounds the normalized expression eventually, the sharpened comparison with $g=(3/2)\ln2$ and (4) give

~~~math
               a_j-a_{j+1}
                   \le \left(\frac{3C}{2g}+o(1)\right)
                                        \frac{(\ln j)^3}{j^4}.
~~~

Sum from $j$ to infinity using $a_j\to0$. The leading constant in the resulting upper bound for $a_j$ is $C/(2g)$ by integral comparison, strictly too small. This proves (7).
