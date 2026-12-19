# The exact divisors of one binary set at every large bit length

For one prime and one multiplier we classify the entire list of strides passing an expansion test. One additional collision test on a much shorter word makes the classification exact at each sufficiently large bit length. One prime realizes all the lists at that bit length. This also removes the exceptional lengths from the [Abel and Tauberian results](the-first-missing-strides-from-one-exponential-average.md#the-bound-and-the-converse).

## The finite counts

Use an odd prime $2^{n-1}<p<2^n$, a residue $y$ of order at least $n$ and

~~~math
        A_v=\left\{\sum_{i=0}^{v-1}b_i y^i:b_i\in\{0,1\}\right\},
      \qquad A=A_n,\qquad |A|^{68}\le 2^n .
~~~

Put $D=\lfloor\sqrt n/(\ln n)^6\rfloor$. Require one additional strict inequality,

~~~math
 \boxed{\displaystyle
       \left|\sum_{i=0}^{D+1}2^i\cdot A_{D+1}\right|
                         < 2^{(D+1)(D+2)}.}                         \tag{1}
~~~

The dot denotes scalar multiplication and the sum is a sumset. Equivalently, the rectangular array of independent bits on the weights $2^i y^j$ has a collision. Its number of bits is $o(n)$.

Call $1\le q\le n$ successful when some $x$ satisfies

~~~math
             x^q=y,\qquad |A+xA|^q\le2^{\lfloor\sqrt n\rfloor}|A|^q .
                                                                    \tag{2}
~~~

Use the same $A$ for all $q$. Include $q=1$ to distinguish a list with no successes from the divisors of one. For each nonempty list let $L$ be its lcm. Define $K_n$ to be the largest such $L$ at bit length $n$, with value zero if every list is empty. Write $`\mathcal D(M)=\{q\ge1:q\mid M\}`$.

## Exact classification

**Theorem.** At every sufficiently large $n$ the following statements hold.

1. For each input with a nonempty list the successes are exactly $\mathcal D(L)$. One residue $z$ with $z^L=y$ works simultaneously, using $x=z^{L/q}$ in (2) for every positive divisor $q$.
2. The collection of nonempty lists, over all permitted inputs at this one bit length, is exactly
   $`\{\mathcal D(M):1\le M\le K_n\}`$. In particular, if a stride occurs anywhere then every smaller positive stride occurs somewhere at the **same prime**, as proved [below](#a-single-prime-realizes-all-the-lists).
3. Put $u=(\ln2)/68$ and let $H_D$ be the least positive log Mahler measure among units of degree at most $D$. There is an absolute constant $C$ such that

~~~math
   \left\lfloor\frac{u-CD\ln(2n)/n}{H_D}\right\rfloor
          \le K_n<\frac{u}{H_D}.                                     \tag{3}
~~~

The interval in (3) contains at most two integers for large $n$, since $H_D\gg(\ln n)^{-3}$. In particular $K_n\ll(\ln n/\ln\ln n)^3$. The extra test (1) retains the positive-gap problem exactly. If the infimum of the log measures is zero then $K_n\to\infty$ through **all** bit lengths. If it is positive then $K_n$ is eventually constant, equal to the number of positive integers $j$ with $j\inf_D H_D<u$.

For nonnegative summable weights $w_q$ on strides $q\ge2$ and $K_n\ge1$, the exact maximum success weight is therefore

~~~math
             \max_{1\le M\le K_n}\ \sum_{\substack{q\mid M\\q\ge2}}w_q.
                                                                    \tag{4}
~~~

In particular no search over the field remains in this optimization once $K_n$ is known. Bounding $K_n$ uniformly is open.

## How the short test controls the lift

The array condition (1) is equivalent to the existence of a nonzero polynomial $G$ of degree at most $D$ with integer coefficients of magnitude less than $2^{D+2}$ and $G(y)=0$. Indeed collect the bits in each column as one nonnegative integer, and subtract two arrays. Conversely use the positive and negative parts of each coefficient.

For every permitted input the [all-prime binary bound](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) give $S=\ln|A|\gg n/(\ln n)^3$. Also $H_D\gg(\ln\ln n/\ln n)^3$.

Suppose at least one stride succeeds. As in the [common lift argument](the-first-missing-strides-from-one-exponential-average.md#bounding-the-lcm-for-the-actual-binary-sets), there is a nontorsion unit $\beta$ reducing to $y$, of degree $d=O(\sqrt n)$ and log measure $H(\beta)<u$. The field $E=\mathbb Q(\beta)$ contains a unit $\gamma$ with $\gamma^L=\beta$. In fact all the $`q`$th roots furnished there lie in $E$, and the lcm follows by Bézout.

We have $G(\beta)=0$. Otherwise its nonzero integral norm is divisible by $p$, while

~~~math
   \ln|N_{E/\mathbb Q}G(\beta)|
          \le d\ln((D+1)2^{D+2})+D H(\beta)=o(n).
~~~

This proves $d\le D$. Since $\gamma$ generates $E$,

~~~math
                 L H_D\le L H(\gamma)=H(\beta)\lt u .                   \tag{5}
~~~

In particular $L\ll(\ln n/\ln\ln n)^3$.

The reduction at $\beta$ extends to all integers of $E$ with values in the same prime field. Indeed the discriminant of the power basis is at most $d^d\exp(2dH(\beta))$ in absolute value by Hadamard on the Vandermonde matrix. Its logarithm is $o(n)$, so the index of the power order in the integers is prime to $p$ by the discriminant identity. Inverting this index suffices for the extension. Put $z=\bar\gamma$.

## Every divisor succeeds

We use the following estimate also in the construction below. For any nontorsion unit $\beta$ of degree $d\le D$ and $H(\beta)<u$ reducing to $y$, and any unit $b\in\mathbb Q(\beta)$ with $b^q=\beta$, $q\ge1$,

~~~math
          n H(\beta)\le\ln |A|\le\ln|A+\bar b A|
                      \le nH(\beta)+C D\ln(2n).                      \tag{6}
~~~

The lower bound uses the [binary volume estimate](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). A nonzero binary difference has log absolute norm at most $d\ln n+nH(\beta)<\ln p$, so reduction preserves the count. This norm estimate for powers differing by less than $n$ also gives the required order. The upper bound follows by covering the embedding box in the field with boxes of side $1/3$. At embedding $\sigma$ each mixed value has modulus at most $3n\max(1,|\sigma\beta|)^n$ and two distinct integral values differ by at least one in some embedding by the norm. Choose $C$ large enough for (6).

For every $q\mid L$, use $b=\gamma^{L/q}$. We have $q C D\ln(2n)=o(\sqrt n)$ uniformly by (5). Thus all positive divisors are within the range and pass (2), proving the first assertion.

## No skipped indices at the same bit length

Let $M$ be a positive integer satisfying

~~~math
                        M H_D+C D\ln(2n)/n\le u .                    \tag{7}
~~~

Choose a unit $\delta$ attaining $H_D$ of least possible degree among the minimizers. It exists for large $D$ by finiteness of integral coefficient lists in bounded degree and bounded measure. Every positive power generates the same field. Otherwise the relative norm to that power's field has smaller degree and no larger log measure. It is nontorsion since a power of the norm equals a positive power of $\delta$.

Take $\beta=\delta^M$, so $H(\beta)=M H_D$. Choose a prime of exactly $n$ bits admitting a degree-one reduction of $\delta$ by the [uniform prime ideal estimate](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#a-uniform-construction-in-the-other-direction) from [Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=2). Its hypotheses follow from $H_D<u$ and $D\ln n=o(n)$. Reduce $\beta$ to $y$. The minimal polynomial of $\beta$ gives (1), since all its coefficients have magnitude at most $2^D e^{H(\beta)}<2^{D+2}$. By (6) and (7) the count and order conditions hold. Taking $b=\delta$ in (6) proves success at $M$ since $M\ll(\ln n/\ln\ln n)^3$. Thus its list has lcm $L$ divisible by $M$.

To prove there are no extra successes, let $\beta'$ be the common lift obtained from this input in the first part. The minimal polynomial of $\beta$ vanishes at $\beta'$ by the norm argument for (1). Hence the two lifts are conjugate. In particular

~~~math
                     L H_D\le H(\beta')=M H_D ,
~~~

so $L=M$. This proves the lower bound of (3). The upper bound follows from (5), also when $K_n=0$. Finally if $1\le M<K_n$, then $M H_D<u-H_D$ by (3), and $C D\ln(2n)/n=o(H_D)$. Thus every such $M$ satisfies (7), while $K_n$ itself occurs by definition whenever it is positive. This proves the classification and (4).

If $h=\inf_j H_j>0$, every fixed $M$ with $Mh<u$ eventually satisfies (7), while (5) excludes $Mh\ge u$ at all sufficiently large bit lengths. This gives the stated stabilization, including integral $u/h$. If $h=0$, every fixed $M$ eventually satisfies (7). The equivalence with uniform exponential growth also follows directly from the [all-prime bound](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the construction at $M=1$, which has $\ln|A|/n\le H_D+o(1)$.

## A single prime realizes all the lists

Fix **any** prime $p$ at this bit length and let $K_{n,p}$ be the corresponding maximum, again zero if no stride ever succeeds. If $K_{n,p}>0$ then one can choose $z\in\mathbb F_p^\times$ such that, for every $1\le M<K_{n,p}$, the input $y=z^M$ has exactly the success list $\mathcal D(M)$. The witnessing root at $q\mid M$ can be taken to be $z^{M/q}$. At $M=K_{n,p}$ we allow the maximizing input itself. In particular choosing any prime attaining $K_n>0$ realizes **all** the nonempty lists at that prime, with at most one list requiring a separate input outside this power sequence.

To prove it let $H_{D,p}$ be the least positive log measure of a unit of degree at most $D$ whose field has a degree-one prime over $p$. This class is nonempty by the extension of reduction proved above. In (5) the unit $\gamma$ generates $E$, so $K_{n,p} H_{D,p}<u$. Take a least-degree minimizer $\delta$ for $H_{D,p}$. It again retains degree under every power since restriction of a degree-one prime to a subfield still has degree one. Fix this reduction once and take $z=\bar\delta$.

For $M<K_{n,p}$ we have $M H_{D,p}<u-H_{D,p}$ and $C D\ln(2n)/n=o(H_{D,p})$, uniformly since $H_{D,p}\ge H_D$. Thus the entire proof starting at (7) applies at the given prime, using $H_{D,p}$ in place of $H_D$. In excluding extra successes the new lift again extends to the integers of its field, so the lower bound $L H_{D,p}$ is valid. This proves the claim.

## One Abel value at every length

For $K_n\ge2$ set $R=\ln K_n$, $z=2^{-1/R}$ and define the finite quantity

~~~math
       a_n=1-(1-z)\max_{p,y}\sum_{\substack{q\ge2\\ q\ {\rm successful}}}
                                                       z^{q-2}.
~~~

If uniform growth fails, then along **all** large $n$,

~~~math
                 \boxed{\displaystyle (\ln R)a_n\longrightarrow\ln2.} \tag{8}
~~~

Every minimizing input for the failure mass has, for each fixed $0\le a<b$, exactly

~~~math
       \left(F(b)-F(a)+o(1)\right)\frac{R}{\ln R},
           \qquad F(t)=\sum_{1\le j\lt t}(t/j-1),
~~~

failures in $(aR,bR]$ among the strides above one.

Indeed $R\to\infty$. The [Abel bound and Tauberian converse](the-first-missing-strides-from-one-exponential-average.md#the-bound-and-the-converse) at $c=1/\ln 2$ give the lower bound and the assertion about intervals once equality holds in the limit. For the other direction choose the largest $Y$ with $\psi(Y)\le R$, where $\psi(Y)=\ln\mathop{\rm lcm}(1,\ldots,Y)$. By the prime number theorem $Y\sim R$. This lcm is at most $K_n$, so **all** its divisors occur together by the classification. The [multiple count and prime-power estimate](the-first-missing-strides-from-one-exponential-average.md#matching-the-two-degree-cutoffs) give the matching upper bound.

In particular a strict improvement by any fixed positive amount over $\ln2$ in (8), even along an arbitrary infinite subsequence of bit lengths with $K_n\ge2$, suffices for a positive gap. There is also an exact alternative that uses no limit of averages. It suffices to exclude one fixed stride at infinitely many bit lengths under (1)–(2). This final exclusion remains open.
