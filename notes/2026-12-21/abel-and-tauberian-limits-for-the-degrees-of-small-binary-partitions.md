# Abel and Tauberian limits for the degrees of small binary partitions

Uniform exponential growth asks for a constant $c>0$ such that the first $n$ powers of every multiplier of order at least $n$ have at least $e^{cn}$ distinct subset sums at every sufficiently large $n$-bit prime. We use the [first test in (7)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks). Fix a sufficiently large absolute integer $A$. For each integer $D\ge2$ set

```math
               v=v_D=D^{A\lceil\sqrt D\rceil},\qquad m=v^2 .
```

Fix $\rho=(\ln2)/b$ with $b$ a sufficiently large positive integer. At an $m$-bit prime $p$ consider the multipliers $y$ of order at least $m$. Map each binary word of length $v$ to the sum of its bits times the powers $1,y,\ldots,y^{v-1}$ in the prime cycle. Write $B$ for the number of distinct sums and $L$ for the rational span of the differences between words giving the same sum. The test is

```math
                  \boxed{\displaystyle
             B^b\le 2^v,\qquad \dim L=v-D.}                           \tag{1}
```

Let $`q_D`$ be the fraction of the $m$-bit primes with at least one passing multiplier. Set $`c_D=\mathbf 1_{\{q_D>0\}}`$, and $`c_1=q_1=0`$. All coefficients are finite calculations in prime cycles.

**Theorem.** For these parameters the following statements hold.

For every sufficiently large $D$, if $`c_D=1`$ then $`c_{nD}=1`$ for **every** positive integer $n$.

There is a number $\delta\in[0,1/2]$ such that

```math
 \begin{aligned}
   \lim_{s\downarrow1}\frac{\sum_D c_D D^{-s}}{\zeta(s)}
    &=\lim_{X\to\infty}\frac1{\ln X}\sum_{D\le X}\frac{c_D}D
    \\ &=\lim_{r\uparrow1}
      \frac{\sum_D c_D r^D/D}{\ln(1/(1-r))}
      =\delta .
 \end{aligned} \tag{2}
```

If $\delta=0$, then $`c_D=q_D=0`$ eventually. If $\delta>0$, there are $C,\epsilon>0$ such that for every sufficiently large integer $X$ and every integer $C\ln\ln\ln X\le T\le X$,

```math
          \boxed{\displaystyle
               \frac1T\sum_{X\lt D\le X+T}q_D\ge\epsilon.}              \tag{3}
```

The constants in (3) may depend on the threshold. In particular the ordinary Abel means $`(1-r)\sum_D q_D r^D`$ tend to zero in the first case and have strictly positive lower limit in the second.

Consequently **uniform exponential growth is equivalent to a zero limit in (2) for one sufficiently large fixed $b$**. It also suffices to find one such $b$ and intervals with $X\to\infty$, $T\le X$, $T/\ln\ln\ln X\to\infty$, along which the average in (3) tends to zero. The average uses the actual fraction of primes at each degree. Failure would force positive mass in every such interval.

For a separate ordinary generating function, $`\sum_{j\ge2} c_{j!} z^j`$ is a polynomial when $\delta=0$ and differs from $1/(1-z)$ by a polynomial otherwise. This follows directly from propagation to multiples. In particular rationality of that series alone cannot decide the question.

## Propagation with the same threshold

Write $H(\alpha)=\ln M(\alpha)$ for log Mahler measure, and $`S_k(\alpha)`$ for the log number of distinct binary sums of the first $k$ powers. For all sufficiently large $D$, the [rank and count test (7)–(8)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks) gives the equivalence

```math
 \begin{aligned}
      c_D=1\quad\Longleftrightarrow\quad&
      \text{there is a nontorsion algebraic unit }\alpha
                            \text{ of degree }D
       \\ &\text{with }H(\alpha)\le\rho,\quad S_{v_D}(\alpha)\le\rho v_D .
 \end{aligned}                                                       \tag{4}
```

In the reverse direction the test there states a sufficient condition $H\le\rho/2$ to guarantee the count. With the count given directly, the same proof uses only $H\le\rho$. Indeed this still permits the [uniform supply of large-order reductions](one-short-word-for-every-simultaneous-list-of-slow-prime-strides.md#large-order-reductions), the norm estimate and the [rational rank theorem (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank). The inequality on $H$ is strict since $M(\alpha)$ is an algebraic unit, by taking the product of expanding conjugates up to sign, and its $`b`$th power cannot equal two. The degree is even by reciprocity at small measure.

We recall a relative norm argument. Let $K=\mathbb Q(\alpha)$, and let $\beta^n=\alpha$ have relative degree $e=[K(\beta):K]\le n$. Put $`\gamma=N_{K(\beta)/K}(\beta)`$, so $\gamma^n=\alpha^e$. If $`e<n`$ choose integers $i,j$ with $ie+jn=g=\gcd(e,n)$. The unit $w=\gamma^i\alpha^j$ belongs to $K$ and $w^n=\alpha^g$. It is nontorsion, and

```math
                 H(w)\le \frac{g}{n} H(\alpha)
                              \le \tfrac12 H(\alpha).                \tag{5}
```

Indeed summing the positive log moduli over embeddings of $K$ counts $H(w)$ with multiplicity $[K:\mathbb Q(w)]$. In particular if $\lambda$ minimizes positive log measure among units of $K$, then $\lambda$ has full radical degree over $\mathbb Q(\lambda)$ at every $n$. Such a minimum exists by finiteness in bounded degree and bounded measure. Also $d=\deg\lambda$ divides $D$. Every $`k`$th root of $\lambda$ has degree $kd$ and log measure $H(\lambda)$, since all $k$ roots above each conjugate occur.

Now take $D$ in (4) with witness $\alpha$, and any $n\ge1$. If $`e<n`$, take $\lambda$ as above, so $H(\lambda)\le\rho/2$ by (5). Its radical of degree $nD$ satisfies the sufficient small-measure condition of the rank and count test at $nD$.

If $e=n$, then $\deg\beta=nD$ and $H(\beta)=H(\alpha)$. Put $`V=v_{nD}`$. The integer $V$ is divisible by $`n v_D`$. Since $1,\beta,\ldots,\beta^{n-1}$ are a basis over $K$, the readings on the $n$ residue classes are independent. By splitting a long word at $\alpha$ into successive blocks of length $`v_D`$,

```math
      S_V(\beta)= n S_{V/n}(\alpha)
                   \le \frac{V}{v_D} S_{v_D}(\alpha)\le\rho V .
```

Thus (4) applies at $nD$ even if the original count had no slack. This proves propagation. All length thresholds here are uniform in $n$.

## The three limits

Discard a fixed initial interval of degrees so that the remaining set $\mathcal A$ with $`c_D=1`$ is closed under multiples. This changes none of the limits. For $s>1$ put probability $k^{-s}/\zeta(s)$ on each positive integer $k$. Under this law the prime valuations are independent with $`\Pr(v_\ell(k)\ge j)=\ell^{-sj}`$, by the Euler product. For a finite subset $F\subset\mathcal A$ the probability of the union of multiples of $F$ increases as $s$ decreases to one. This follows by coupling the finitely many valuations using independent uniform variables. By inclusion-exclusion its limit is

```math
       \delta_F=
          \sum_{\emptyset\ne I\subseteq F}
              \frac{(-1)^{|I|+1}}{\mathop{\mathrm{lcm}}\{d:d\in I\}} .
```

At each $s$ the probability of $\mathcal A$ is the supremum of these probabilities over $F$, by closure under multiples. Taking the two suprema in either order gives the first limit in (2) with $`\delta=\sup_F\delta_F`$. Thus $\delta\le1/2$ by evenness, and $\delta\ge1/D$ for every $D\in\mathcal A$.

For the Tauberian step use $t>0$ and the finite measures on $[0,1]$

```math
          \mu_t=t\sum_{D\ge1} c_D D^{-1-t}\,\delta_{D^{-t}},
```

where the subscript on a point mass denotes its location. For each integer $k\ge0$ its $`k`$th moment tends to $\delta/(k+1)$ as $t\downarrow0$, by the first limit and $u\zeta(1+u)\to1$. Polynomial approximation and bounded mass give weak convergence to $\delta$ times Lebesgue measure. Integrate $`x^{-1}\mathbf 1_{[e^{-1},1]}(x)`$, extended by zero at zero. Its only discontinuity has zero limiting mass. At $t=1/\ln X$ the integral is the middle expression in (2), and its limit is $\delta$.

Finally put $X=1/(1-r)$. Replacing $`\mathbf 1_{\{D\le X\}}`$ in the harmonic sum by $r^D$ changes it by $O(1)$. Indeed $1-r^D\le D/X$ up to $X$ and the remaining geometric tail divided by $X$ is bounded. This proves (2).

The same $\delta$ is both the lower natural density and the lower ordinary Abel mean of the indicators,

```math
    \liminf_{X\to\infty}\frac1X\sum_{D\le X}c_D
       =\liminf_{r\uparrow1}(1-r)\sum_D c_D r^D=\delta .
```

Indeed the finite unions of multiples above are periodic and give lower bounds $`\delta_F`$ in both expressions. If the first lower limit exceeded $\delta$, partial summation against $1/D$ would contradict the middle limit of (2). If the second exceeded $\delta$, integrate $`\sum_D c_D t^D`$ against $dt/t$ up to $r$. The eventual lower bound $(\delta+\epsilon)/(1-t)$ for the series would contradict the last limit of (2).

## A positive fraction of primes on short intervals of degrees

Suppose $\delta>0$. Fix a witness from (4) and take $\lambda$ of minimum positive log measure in its field as above. Write $d=\deg\lambda$. We have $`H(\lambda)<\rho`$. For every $n$, an $`n`$th root $\beta$ of $\lambda$ has degree $D=dn$, log measure $H(\lambda)$ and minimal polynomial $`P_\lambda(X^n)`$. For all sufficiently large $n$ it satisfies the count in (4) since

```math
         S_{v_D}(\beta)\le v_D H(\lambda)+D\ln(8 v_D).
```

At a positive fraction $\kappa$ of primes of **every** sufficiently large bit length, $\lambda$ admits a reduction of order greater than $\sqrt p$ by the [fixed-unit prime estimate](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). We use this for bit length $`m=v_D^2`$. For a prime with $\gcd(n,p-1)=1$, the reduction has a unique $`n`$th root of the same order in the prime field. This root reduces $`P_\lambda(X^n)`$ to zero. The norm and rank estimates in (4) apply at each such prime.

Each prime divisor $\ell$ of $n$ excludes at most a fraction $`C_0/\ell`$ of primes by the condition $p\equiv1\bmod\ell$. Indeed the [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) at $2^m$ bounds their number by $2^{m+1}/((\ell-1)\ln(2^m/\ell))$, and $\ell\le n\le D$, so the prime number theorem in the dyadic interval gives an absolute $`C_0`$. We conclude

```math
         q_{dn}\ge\kappa-C_0\sum_{\ell\mid n,\ \ell\ \mathrm{prime}}
                                               \frac1\ell .          \tag{6}
```

It remains to control the average on an interval whose location is arbitrary. Fix an integer $`B_0`$ so large that $`\sum_{k>B_0}k^{-2}\le\kappa/(8C_0)`$. Set $`M=B_0!`$. Among the integers $n$ with $`X<dn\le X+T`$, take just $n\equiv1\bmod M$. Their number is $N=T/(dM)+O(1)$. No prime $`\ell\le B_0`$ divides any of them. Every other prime divides at most $N/\ell+1$ of them by coprimality with $M$. Hence with $P$ the product of these $N$ integers,

```math
    \sum_n\ \sum_{\ell\mid n,\ \ell\ \mathrm{prime}}\frac1\ell
       \le \frac{\kappa N}{8C_0}
              +\sum_{\ell\mid P,\ \ell\ \mathrm{prime}}\frac1\ell .  \tag{7}
```

Here the outer sum on the left is restricted to the indicated progression and interval. The last sum is $O(1+\ln\ln(3+\ln P))$. To check this, put $Y=\max(3,\ln P)$. The primes larger than $Y$ cost at most $(\ln P)/(Y\ln Y)$. The rest cost at most

```math
         e\sum_{\ell\ \mathrm{prime}}\ell^{-1-1/\ln Y}
          \le e\ln\zeta(1+1/\ln Y)\le e\ln(1+\ln Y).
```

Since $\ln P\le N\ln(2X)$, this gives an error in (7) of size

```math
                       O(1+\ln\ln(3+N)+\ln\ln\ln X).
```

Indeed $\ln(3+\ln P)\le \ln(3+N)+\ln\ln(2X)$ for large $X$. When $T\ge C\ln\ln\ln X$ with sufficiently large $C$ in terms of $`d,M,\kappa,C_0`$, the error is at most $`\kappa N/(4C_0)`$ for all sufficiently large $X$. Summing (6) now gives at least $\kappa N/2$ over the chosen progression alone. All other terms are nonnegative. This proves (3), for example with $\epsilon=\kappa/(4dM)$.

Taking $T=X=\lfloor1/(1-r)\rfloor$ in (3) gives the asserted positive lower limit for the ordinary Abel means, since $r^{2X}$ stays bounded below. In the other case $\mathcal A$ is empty, so the means tend to zero. The equivalence with uniform growth follows from the [one-rank criterion](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks). The open step is to prove vanishing for one fixed threshold. The existence of a limit in (2) gives no such vanishing by itself.
