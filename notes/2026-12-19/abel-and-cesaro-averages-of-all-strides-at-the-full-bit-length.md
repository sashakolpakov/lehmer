# Abel and Cesàro averages of all strides at the full bit length

We average the actual log losses in translated intersections on one binary set. The averages use **all integers** as strides. The multiplier, the set and its length stay fixed throughout each average. We prove the same upper and lower limits for exponential weights and for a sharp cutoff on a broad range of moving scales.

For example, let $N$ bound the prime's bit length. At least a fraction $\ln2-o(1)$ of the strides through $(\ln\ln N)^2$ incur the loss below. The same lower bound holds for an exponential distribution of this scale. The required positive fraction on a **fixed** scale is still open.

## The finite counts

Fix a sufficiently small absolute $\eta>0$. At a prime $p$ of bit length $n=\lceil\log_2 p\rceil\le N$ take $y$ of order at least $n$ and put

~~~math
 \begin{aligned}
   B&=\left\{\sum_{i=0}^{n-1}b_i y^i:b_i\in\{0,1\}\right\},
   & S&=\ln|B|,\qquad \eta/3\le S/n\le\eta,
   \\ Q&=2S-\ln|B+y^n\cdot B|,
   & U_k&=\max_{x^k=y,\ z\in\mathbb F_p}|B\cap(z+x\cdot B)| .
 \end{aligned}
~~~

Use $U_k=1$ when no root exists. The dot means scalar multiplication. For $k\ge2$ set

~~~math
           \Delta_k=\frac{S-\ln U_k+Q}{\ln p},\qquad
           v_k=\min(\eta/8,1/k),\qquad
           b_k=(1-\Delta_k/v_k)_+ .                                   \tag{1}
~~~

The subscript $+$ denotes the positive part. We say the stride incurs the prescribed loss if $\Delta_k\ge v_k$. We will prove the same results using either $b_k$ or the indicator $`\mathbf 1_{\{\Delta_k<v_k\}}`$. For $X\ge2$ write

~~~math
 \begin{aligned}
  C_N(X)&=\sup_{p,y}\frac1{\lfloor X\rfloor-1}
                                  \sum_{2\le k\le X} b_k,
  \\ A_N(X)&=\sup_{p,y}(1-e^{-1/X})
                                  \sum_{k\ge2} b_k e^{-(k-2)/X}.
 \end{aligned}                                                        \tag{2}
~~~

Take empty suprema to be zero. The infinite sum has only finitely many nonzero terms for both choices. The proof bounds every contributing $k$ by the divisor constraint below. Alternatively $Q>0$ by the height theorem, so $k\ge(\ln p)/Q$ cannot contribute.

**Theorem 1.** For either choice of coefficients, uniformly as $N\to\infty$,

~~~math
 \boxed{\displaystyle
    \max\{C_N((\ln\ln N)^2),A_N((\ln\ln N)^2)\}\le1-\ln2+o(1).}       \tag{3}
~~~

For scale $(\ln\ln N)^u$ with fixed $u>1$, the bound is $\mathcal D(u)+o(1)$, where $\mathcal D$ is the Dickman function defined below. It tends to zero as $u\to\infty$. These conclusions also hold without the lower restriction on $S/n$ if $v_k$ in (1) is replaced by $\min(S/(2\ln p),1/k)$.

In particular there is an absolute $c>0$ such that, for any fixed $\epsilon>0$ and all sufficiently large $n$, at **every** prime of bit length $n$ and every $y$ of order at least $n$,

~~~math
 \boxed{\begin{gathered}
   S-\ln U_k+Q<\min\{S/2,(\ln p)/k\}
     \quad\text{on a fraction at least }1-\ln2+\epsilon
   \\ \text{of the integers }2\le k\le(\ln\ln n)^2
                       \quad\Longrightarrow\quad |B|\ge e^{cn}.
 \end{gathered}}
~~~

Take $N=n$ and use the alternative threshold. This implication has no preliminary rate hypothesis. One may also [choose weights on a shorter list](the-best-weights-on-a-finite-list-of-strides.md).

### What the two limits measure

Write $H_N$ for the least log Mahler measure of a nontorsion unit of degree at most $N$, put $h=\inf H_N$ and use

~~~math
                     R_N=1+\max(0,\ln(\eta/H_N)).
~~~

We use $N\ge2$. Let $X_N\to\infty$ satisfy

~~~math
                 \frac{\ln X_{\lfloor\sqrt N\rfloor}}{\ln X_N}\to1 .
                                                                         \tag{4}
~~~

**Theorem 2.** Each of $A_N(X_N)$ and $C_N(X_N)$ has the **same limsup and the same liminf** as

~~~math
                \boxed{\displaystyle
                      \mathcal D\left(\frac{\ln X_N}{\ln R_N}\right).} \tag{5}
~~~

Use $\mathcal D(\infty)=0$ when $R_N=1$. In fact we give upper and lower bounds for each individual $N$ with $R_N$ and $R_{\lfloor\sqrt N\rfloor}$ respectively. The two latter quantities need not be asymptotic.

For example, if $X_N=(\ln\ln N)^u$ with $u>0$, let $\chi_+,\chi_-$ be the upper and lower limits of $\ln R_N/\ln\ln\ln N$. They are in $[0,1]$ by the [degree estimate](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). The common upper limit in Theorem 2 is $\mathcal D(u/\chi_+)$ and the lower one is $\mathcal D(u/\chi_-)$. An upper bound strictly below $\mathcal D(u)$ at even one such $u>1$ would imply $\chi_+<1$, a quantitative improvement on the degree estimate. The uniform gap requires control also when $R_N$ grows more slowly than every positive power of $\ln\ln N$.

## The restriction on all the exceptional strides

The [height bound (3)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#a-consequence-for-all-strides-on-the-same-word) gives an integer $L$ with

~~~math
                    LH_N<\eta,\qquad
                    b_k>0\ \Longrightarrow\ k\mid L.                  \tag{6}
~~~

Indeed in its proof the common root has degree at most $n$. In the first branch of that bound $\ln U_k\le S/2$ for small enough $\eta$, so $\Delta_k\ge S/(2\ln p)>\eta/8$. In the second branch $CE\le1$ gives $\Delta_k\ge1/k$. This proves (6) for both choices, including the stated alternative threshold without a lower rate restriction.

In particular $\ln L\le R_N$. A stride dividing $L$ has every prime factor at most $R_N$, with a possible exception of probability $o(1)$ when $R_N\to\infty$. In detail, the number of primes above $R_N$ dividing $L$ is at most $R_N/\ln R_N$. With either weight in (2), the probability of divisibility by a given $q\ge2$ is at most $2/q$ for $X\ge2$. For the exponential law, put $z=e^{-1/X}$ and use $(1-z)z^{q-2}/(1-z^q)\le 1/(qz)$. The union bound gives $O(1/\ln R_N)$. When $R_N$ stays bounded the total weight of all divisors is $O(1/X)$ with a constant depending on the bound.

## A uniform construction in the other direction

Put $D=\lfloor\sqrt N\rfloor$. Along any sequence with $R_D\to\infty$ choose

~~~math
         Y=\lfloor c R_D\rfloor,\qquad
         L=\mathop{\rm lcm}(1,\ldots,Y).
~~~

The elementary estimate $\ln L\ll Y$ follows by summing the prime powers, as recalled below. For sufficiently small fixed $c$, $\ln L\le R_D/2$, so $L H_D<\eta/4$ eventually. Also $L\ll_\eta (\ln N)^3$ by the degree bound.

Choose a least-degree nontorsion unit $\delta$ with $L H(\delta)<\eta/4$, where $H$ denotes log measure. Its degree $d$ is at most $D$. All powers retain degree by the [norm argument](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#filling-the-fixed-interval-at-every-stride-below-the-cutoff). Put

~~~math
          r=\left\lceil\frac{\eta}{2L H(\delta)}\right\rceil,\qquad
          \gamma=\delta^r,\quad \beta=\gamma^L,\qquad
          \theta=H(\beta)\in[\eta/2,3\eta/4).
~~~

There is a prime $p$ of **exactly $N$ bits** admitting reduction of $\delta$ to a scalar, uniformly for these choices. Use the [prime ideal estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment), from [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) for the identity extension. The proof of the estimate needs $H(\delta)<0.4$ and $d\ln N=o(N)$, which hold here. More explicitly, writing $\Delta$ for the absolute field discriminant, $\ln(\Delta d^d)$ is $O(d\ln(2d))$. The theorem gives a relative error $o(1)$ at both endpoints of the dyad. Even with the possible exceptional zero, the dyadic main term is at least $2^{N-o(N)}$ by the estimate there. The $O(d2^{N/2})$ higher-degree prime ideals cannot exhaust it.

Let $y$ be the reduction of $\beta$. It has order at least $N$, and all binary equalities through length $2N$ are preserved. A nonzero difference in that range has absolute norm at most $(2N)^d e^{2N\theta}<p$ for small fixed $\eta$. For $k\mid L$ use $x_k$ the reduction of $\gamma^{L/k}$. For this **same** input we have

~~~math
    N\theta\le S\le N\theta+O(d\ln(2N)),\qquad
    Q,\ S-\ln U_k\ll d\ln(2N)\quad(k\mid L,\ k\ge2).                  \tag{7}
~~~

The lower support bound at both widths is the [ordinary binary estimate](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) applied before reduction. For the upper bounds, in each embedding $\sigma$ divide the native readings of $B-x_k\cdot B$ by $\max(1,|\sigma\beta|)^N$. Their absolute values are at most $2N$, since $|\sigma(\gamma^{L/k})|=|\sigma\beta|^{1/k}$. Distinct readings differ in some scaled coordinate by at least $\exp(-N\theta/d)$ by the nonzero integral norm. Packing disjoint balls of half this radius in the maximum norm on the real and complex coordinates, of total real dimension $d$, gives the upper count $\exp(N\theta+O(d\ln(2N)))$. It also bounds $B$. Average the $|B|^2$ pairs over the occurring differences to bound $U_k$ from below. The width-$`2N`$ lower bound gives the estimate on $Q$.

In particular $S/N$ is in the specified interval and $\Delta_k/v_k=o(1)$ uniformly for **every divisor** of $L$ above one, since $L\ll_\eta(\ln N)^3$. A stride all of whose prime factors are at most $Y$ divides $L$ unless it contains some prime power $q^j>Y$ with $j\ge2$ and $q\le Y$. The least such power per prime contributes probability at most twice its reciprocal. For $q\le\sqrt Y$ the sum is $O(1/\sqrt Y)$ by counting at most $\sqrt Y$ terms. For larger $q$ use $\sum_{j>\sqrt Y}2/j^2$. Thus the total exceptional weight tends to zero under both laws.

## The two averages of divisors

For $u>0$ use the integral form of the Dickman function

~~~math
       \mathcal D(u)=
          \sum_{j\ge0}\frac{(-1)^j}{j!}
            \int_{\substack{t_i\ge1/u\\ \sum t_i\le1}}
                     \prod_{i=1}^j\frac{dt_i}{t_i}.                   \tag{8}
~~~

The empty term is one, and only finitely many terms contribute at each finite $u$. In particular $\mathcal D(u)=1$ through one, and $\mathcal D(u)=1-\ln u$ on $[1,2]$. The integrals give continuity. Extend by $\mathcal D(0)=1$.

Here are details of the counting limit used with (8). Write $\Lambda(q^a)=\ln q$ for prime $q$ and positive $a$, and zero at other positive integers. Then $\sum_{l\le t}\Lambda(l)\ll t$, since each power in $(m,2m]$ contributes its prime's log to $\ln\binom{2m}m\le2m\ln2$, by the factorial valuation formula, and we can sum over dyadic intervals. This gives the lcm bound used above. Expanding $\ln(\lfloor t\rfloor!)$ and removing the floors therefore gives

~~~math
              \sum_{l\le t}\Lambda(l)/l=\ln t+O(1),\qquad
              \sum_{q\le t,\ q\ \rm prime}(\ln q)/q=\ln t+O(1),
~~~

since the terms with exponent at least two have bounded sum. Partial summation gives $\sum_{X^a<q\le X^b}1/q\to\ln(b/a)$ over primes for $0<a<b$.

Take $X\to\infty$, a prime factor cutoff $Y\ge1$ and $\ln X/\ln Y\to u\in(0,\infty)$. In the uniform count through $X$ apply inclusion-exclusion to the primes above $Y$. A product of $j$ distinct such primes can contribute only if its value is at most $X$, so $j$ is bounded in this limit. Put $t_i=\ln q_i/\ln X$. The reciprocal product weights converge to the integral weights in (8) by the preceding interval estimate, first on rectangles and then across the boundaries of measure zero. Repeated primes have vanishing weight since $\sum_{q>Y}1/q^2=o(1)$. Replacing the number of multiples divided by $\lfloor X\rfloor$ by the reciprocal product gives a vanishing total error. Indeed for products through $X^{1-\epsilon}$ the relative error is $O(X^{-\epsilon})$, while the remaining strip $1-\epsilon<\sum t_i\le1$ has arbitrarily small limiting weight as $\epsilon\downarrow0$. This proves that the probability of no prime factor above $Y$ tends to $\mathcal D(u)$. In particular this function is nonincreasing.

If the ratio tends to zero the limit is one. If it tends to infinity the limit is zero. For the latter, the expected log of the part supported at primes through $Y$ is bounded by $\sum_{q\le Y}(\ln q)/(q-1)\le\ln Y+O(1)$ over primes. Apart from a vanishing proportion below $\sqrt X$, success requires that log to be at least $(\ln X)/2$. This also gives $\mathcal D(u)\le2/u$, proving continuity at infinity.

The same limits hold for the exponential law in (2). For each fixed $t>0$ the count through $tX$ divided by $X$ tends to $t\mathcal D(u)$, with $Y$ unchanged. Partial summation against $\exp(-k/X)$ gives the result by dominated convergence, since the rescaled cumulative counts are bounded by $t$. Removing the integer one and shifting the exponential weights changes the limit by zero.

### Squeezing the two averages

For either average $M_N(X)$ in (2) the preceding arguments give, as $N,X\to\infty$,

~~~math
     \mathcal D\left(\frac{\ln X}{\ln R_{\lfloor\sqrt N\rfloor}}\right)-o(1)
              \ \le\ M_N(X)\ \le
     \ \mathcal D\left(\frac{\ln X}{\ln R_N}\right)+o(1).                \tag{9}
~~~

Indeed for the upper bound use (6) and the primes above $R_N$. For the lower bound use (7), since $\ln Y\sim\ln R_D$ when $R_D\to\infty$. If $R_D$ stays bounded the lower bound is automatic. Passing to subsequences with convergent log ratios in $[0,\infty]$ suffices for these error terms.

Now let $X=X_N$ satisfy (4). The two outer sequences in (9) have the same upper and lower limits. Replacing $\ln X_N$ in the left term by $\ln X_{\lfloor\sqrt N\rfloor}$ makes an $o(1)$ change by continuity including at infinity. The indices $\lfloor\sqrt N\rfloor$ visit every positive integer. This proves Theorem 2. Since $H_N\gg(\ln\ln(5N)/\ln(2N))^3$, we have $R_N\le 3\ln\ln N+O(1)$ for large $N$. The upper estimate alone gives Theorem 1, including (3).

## What remains at a fixed argument

There is an exact formula before passing to any moving scale. For either law in (2) write $w_X(k)$ for its probability weights. Then

~~~math
       \lim_{N\to\infty} M_N(X)
          =\sup_{\substack{L\ge1\ {\rm integer}
                              \\ L=1\ {\rm or}\ Lh<\eta}}
                        \sum_{\substack{k\mid L\\k\ge2}}w_X(k).       \tag{10}
~~~

The upper bound follows from (6). For fixed $L$ with $Lh<\eta$ choose a least-degree $\delta$ with $LH(\delta)<\eta$ and use the same ceiling in the construction. Now $\theta\in[\eta/2,\eta)$, with a strict upper margin depending on the choice. Equation (7) works at arbitrarily large bit lengths and on every divisor at once. The option $L=1$ contributes zero.

For the Abel average this yields

~~~math
       \lim_{X\to\infty}\lim_{N\to\infty}A_N(X)
              =\mathbf 1_{\{h=0\}},\qquad
       \lim_{N\to\infty}\lim_{X\to\infty}A_N(X)=0 .
~~~

If $h=0$, the first inner limit is one at **every** fixed $X$, since $L$ can be divisible by any finite initial segment. If $h>0$, the possible $L$ are bounded, so even one fixed Abel average has a strict saving in (10).

In particular a bound below one by a positive constant for the supremum at a single fixed Abel argument would give [uniform exponential binary growth](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). The bounds at moving arguments do not give this. They quantify how the two averages can lose uniformity as the prime cutoff increases.
