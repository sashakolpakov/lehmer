# The zeros of a generating function of collision counts

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and let $x$ have multiplicative order at least $n$ modulo $p$. Write $F=[0,n)\cap\mathbb Z$. Given $A\subseteq F$, let $C_A$ be the probability that two independent uniform subsets of $A$ give the same sum of powers of $x$ modulo $p$. In particular $C_\varnothing=1$. For a positive integer $q$ put

~~~math
       a=-\frac1n\ln C_F,\qquad
       Z_q(w)=\sum_{A\subseteq F} C_A^q(w-1)^{|A|}.
~~~

The coefficients in powers of $w-1$ sum the probabilities of simultaneous coincidences on a common set of positions. The coefficients in powers of $w$ are also nonnegative. This second positivity allows us to locate the zeros using one real value of the polynomial.

## The limiting circle and one sector test

Let $q\to\infty$, allowing the prime and multiplier to vary.

* If $qa\to c\in[0,\infty)$, the zeros, counted with multiplicities and with mass $1/n$ each, converge weakly to uniform probability on $|w|=e^c$.
* If $qa\to\infty$, every fixed disk contains $o(n)$ zeros.

In particular fix **any** $1<R_1<R_2$ and an arc $J$ of the unit circle of normalized length $\sigma>0$. Count zeros satisfying

~~~math
       R_1<|w|\lt R_2,\qquad w/|w|\in J .
~~~

Write $N_q(J)$ for the count. Uniform exponential growth means a positive absolute lower bound on the log number of distinct ordinary subset sums divided by $n$ at all sufficiently large eligible inputs. Then

~~~math
      \boxed{\displaystyle
      \limsup_{q\to\infty}\ \sup_{p,x}\frac{N_q(J)}n
       =\begin{cases}
          0 & \text{under uniform exponential growth},
          \\ \sigma & \text{if uniform exponential growth fails}.
        \end{cases}}                                                   \tag{1}
~~~

For instance, a bound of $n/5$ throughout $3/2<|w|<5/2$ in the open first quadrant for all sufficiently large $q$ and $p$ would suffice for uniform growth. We do not prove such a saving.

## Two positive expansions

Take $q$ independent uniform frequencies $u_j$ modulo $p$. Put

~~~math
        X_i=\prod_{j=1}^q\cos^2(\pi u_jx^i/p).
~~~

Fourier inversion of an ordinary binary coincidence gives $\mathbb E\prod_{i\in A}X_i=C_A^q$. Hence

~~~math
             Z_q(w)=\mathbb E\prod_{i\in F}(1-X_i+wX_i).             \tag{2}
~~~

The coefficients are probabilities, with sum one and top coefficient $e^{-nqa}$. We will also use the bound

~~~math
            0\le -\ln Z_q(0)\le -\ln(1-p^{-m})
                           +2n(\ln2)2^{m-q},\qquad m=\lceil q/2\rceil. \tag{3}
~~~

Condition on at least one of the first $m$ frequencies being nonzero. The first such frequency is uniform on the nonzero residues and is independent of the final $q-m$ frequencies. For a fixed site let $Y$ be its squared cosine from this nonzero frequency and $D$ the product from the last $q-m$ frequencies. Then $X_i\le YD$ and

~~~math
     -\ln(1-X_i)\le D(-\ln(1-Y)).
~~~

This follows by convexity on $0\le D\le1$. Here $\mathbb E D=2^{m-q}$, while the mean of $-\ln(1-Y)$ equals $2\ln2-2\ln p/(p-1)$ by the product of $|1-e^{2\pi i j/p}|$ for $1\le j<p$. Jensen on the conditional product in (2) proves (3). In particular the constant term is strictly positive even at a finite prime.

For real $w\ge1$ we claim, uniformly as $q\to\infty$,

~~~math
           \frac1n\ln Z_q(w)=(\ln w-qa)_++o(1)                       \tag{4}
~~~

on each fixed compact interval. The lower bound follows from $Z_q(1)=1$ and the top coefficient. For the upper bound give the sites of $A$ independent fair signs. Let $P$ be the probability over a single random subset of positions that the signed sum on its intersection with $A$ vanishes. Averaging $P$ over the signs gives $C_A$, since each digit then has the law of the difference of two independent fair bits. By Jensen, $C_A^q\le\mathbb E_{\rm signs}P^q$. Thus

~~~math
       Z_q(w)\le \mathbb E\sum_{k=0}^n N_k\left(\frac{w-1}{2}\right)^k,
~~~

where $N_k$ counts signed words with $k$ nonzero positions that vanish on all $q$ independent random subsets. The [full mask transition (1)](the-full-mask-transition-at-the-original-width.md#a-finite-statement-using-one-count-of-equalities) proves (4) pointwise for $w>1$. At $1$ it is exact. Monotonicity and a finite grid in $\ln w$ give uniformity on compact intervals.

## Jensen and the angular moments

Suppose $qa$ stays bounded. Set $R=e^{qa}$ and form the monic polynomial $P(z)=Z_q(Rz)$. Write

~~~math
      M=\ln P(1),\qquad S=-\ln P(0).
~~~

Both are nonnegative and $o(n)$ by (3) and (4). Write the roots as $r_j e^{i\theta_j}$. The mean of $u(t)=\ln|P(e^{it})|$ is $\sum_j\ln^+r_j$ by Jensen. Since $u\le M$ and $\sum_j\ln r_j=-S$,

~~~math
      \sum_j|\ln r_j|\le2M+S,\qquad
      \int_0^{2\pi}|u(t)|\frac{dt}{2\pi}\le2M.                       \tag{5}
~~~

For any integer $l\ge1$ the Fourier coefficient of each log factor gives

~~~math
    -2l\int_0^{2\pi}e^{ilt}u(t)\frac{dt}{2\pi}
          =\sum_j e^{il\theta_j}e^{-l|\ln r_j|}.
~~~

Indeed expand $\ln|1-be^{it}|$ for $b<1$ and take the integrable limit for $b=1$. The magnitude of the unweighted angular sum is therefore at most $l(6M+S)$. After division by $n$ all nonconstant angular moments tend to zero. Trigonometric approximation gives angular equidistribution, and (5) puts all but $o(n)$ roots in every fixed annulus about the unit circle. Rescaling proves the first assertion.

If $qa\to\infty$, apply Jensen directly to $Z_q$ on a circle of radius $R>1$. For $0<r<R$ the number of zeros in $|w|\le r$ times $\ln(R/r)$ is at most $\ln Z_q(R)-\ln Z_q(0)=o(n)$ by (3) and (4).

For (1), these two cases give the upper bound $\sigma$ by passing to subsequences. Under uniform growth the [collision comparison (2)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) bounds $a$ below, also for bounded primes since $C_F<1$. If growth fails, take a sequence with $a\to0$ by Cauchy–Schwarz. Fix any $c$ strictly between $\ln R_1$ and $\ln R_2$ and take $q$ nearest to $c/a$. The limiting circle is strictly inside the annulus, proving the matching lower bound.

## A sharp bound at one subset size

The same real estimate gives a coefficient bound. Suppose $q\to\infty$, $qa\to c\in(0,\infty)$ and $k/n\to\alpha\in(0,1)$. Write $h(v)=-v\ln v-(1-v)\ln(1-v)$ and $\alpha_0=1-e^{-c}$. Then

~~~math
   \boxed{\displaystyle
     \frac1n\ln\sum_{|A|=k}C_A^q
        \le
        \begin{cases}
          -\alpha\ln(e^c-1) & \alpha\le\alpha_0,
          \\ h(\alpha)-c & \alpha\ge\alpha_0
        \end{cases}
        +o(1).}                                                       \tag{6}
~~~

Above and at $\alpha_0$ there is equality up to $o(1)$ on every such sequence. Indeed $n\to\infty$ since $a\to0$. Bound the coefficient by $Z_q(w)/(w-1)^k$ and use (4) at $w=e^c$ below the threshold and $w=1/(1-\alpha)$ above it. Conversely $C_A\ge C_F$ by (2) with one frequency, so Stirling gives the lower bound $h(\alpha)-c+o(1)$.

If uniform growth fails, the first branch is sharp too. Here are details ensuring the shorter intervals have the required collision rates. Use the [long prime reductions](../2026-12-20/an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment) of nontorsion algebraic units $\beta$ with log Mahler measure $H\to0$. For fixed $\beta$ write $b_m$ for the negative log binary collision probability on its first $m$ powers. The sequence is subadditive by requiring separate coincidence on consecutive blocks. Thus $b_m/m\to\gamma$. We have $\gamma\le H$ by the log support bound $mH+d\ln(6m)$ at degree $d$ used in the linked reduction. Also $\gamma>0$ since at some conjugate a fixed power of $\beta$ has modulus at least two. On this stride the last differing term dominates, so the collision probability is exactly two to the negative number of selected sites. Adding the remaining sites cannot increase the collision probability.

Choose the primes in that reduction sufficiently far out at each unit that all binary equalities lift and $b_m/m=(1+o(1))\gamma$ simultaneously for $\sqrt n\le m\le n$. Take $q$ nearest to $c/\gamma$. Then $qa\to c$. For $\alpha<\alpha_0$ put $\mu=\alpha/\alpha_0$ and $m=\lfloor\mu n\rfloor$. Restrict the sum in (6) to the first $m$ positions. Each term is at least $e^{-qb_m}$. The resulting lower exponent is

~~~math
        \mu h(\alpha/\mu)-\mu c+o(1)
             =-\alpha\ln(e^c-1)+o(1).
~~~

In particular at $c=\ln2$ every proportional size below half the positions can simultaneously attain exponent zero on the same sequence. A fixed negative upper bound for just one of these sizes as $qa\to\ln2$ would imply uniform growth.
