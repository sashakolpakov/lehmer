# Concentration of the length and degree in the binary derivative test

We study the actual finite weights of the [derivative ratio at one](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one). A failure of the linear mean bound would force concentration throughout long intervals of derivative orders. Along infinitely many such intervals we can also exclude **all** small-degree factors, even when record log measures decrease arbitrarily slowly.

## The finite experiment

For integers $D\ge2$ let $h_D$ be the smallest positive log Mahler measure of an algebraic unit of degree at most $D$, and $h=\inf_D h_D$. For a sufficiently large integer $k$ choose a triple $(n,p,x)$ with

~~~math
       k\le n\le N_k=k\lceil\log_2 k\rceil^3,\qquad
       2^{n-1}\lt p<2^n,\qquad \mathop{\rm ord}_p(x)\ge n .
~~~

Here $p$ is prime. Write $\pi_n$ for the number of primes in the bit interval. Take $D'$ to be the difference of two independent uniform binary words of length $n$, indexed from zero and also read as a coefficient polynomial. Put

~~~math
 \begin{aligned}
       K&=\mathbb E[D'D'^{\mathsf T}\mathbf1_{D'(x)=0\bmod p}],
        \qquad L=2^{\lfloor47n/200\rfloor},\qquad e=e_{n-1},
     \\ z&=1-e^{\mathsf T}(I+LK)^{-1}e,\qquad
       \text{weight of the triple}=\binom nk z^n/\pi_n .
 \end{aligned}
~~~

Normalize by the sum of all weights. The experiment uses only the prime cycles. To study its outcome, take the factor $P$ from the [exceptional pair estimate (5)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-bound-outside-an-exponentially-small-exceptional-set) whenever available. Write $d=\deg P$, $H_P=\ln M(P)$ and $\lambda$ for the log least coefficient norm of a real monic multiple of $P$ of degree $n-1$.

## A restriction on failure of the linear bound

**Theorem.** Suppose $h=0$. There are infinitely many integers $j$ such that, putting

~~~math
 \begin{aligned}
    D&=2^j,\qquad H=h_D,\qquad \epsilon=\frac{\ln j}j,
        \qquad \eta=\frac1{j(\ln j)^2},
      \\ D j^2(\ln j)^3&\le k\le D j^4 ,
 \end{aligned}                                                       \tag{1}
~~~

the following holds for **every** integer $k$ in that interval. Outside probability at most $\exp(-c k\eta)$ the factor exists and

~~~math
 \boxed{\begin{aligned}
       (1-e^{-2H})\frac nk&=1+O(\sqrt\epsilon),
       \\ H_P,\ \lambda,\ -\tfrac12\ln z
                       &=H(1+O(\epsilon)),
       \\ \frac D2\lt d&\le(2+o(1))\frac{k}{\ln j},
       \\ \sum_{P(\alpha)=0} e^{-2(n-1)|\ln|\alpha||}
                       &\ll k\epsilon .
 \end{aligned}}                                                       \tag{2}
~~~

The first line holds for the mean as well. In particular one may ask that a fixed positive proportion of the mass lie below $Ck$ for some fixed $C$, at just one order in every sufficiently late interval (1). That assertion would prove a positive gap. Conversely if $h>0$ the [mean bound](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one) implies such a proportion at all large orders.

At the bottom of the intervals (1), the relevant degrees are all greater than $k/(\ln k)^{2+o(1)}$. The last line of (2) also bounds the number of unit-circle roots by $O(k\epsilon)$.

A more frequent conclusion omits just the lower degree bound. For every fixed $0<\sigma<1$, still assuming $h=0$, outside $O_\sigma(J^\sigma\ln^2(2J))$ indices $j\le J$, the remaining conclusions hold throughout (1) with $\epsilon=j^{-\sigma}$, upper degree bound $(2/\sigma+o(1))k/\ln j$ and exceptional probability at most $\exp(-c k\epsilon)$.

## Selecting the degree intervals

For $j\ge2$ set $\Delta_j=\ln(h_{2^{j-1}}/h_{2^j})\ge0$, and $w_j=\lceil10\log_2 j\rceil$. The [degree bound](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed) implies

~~~math
       \sum_{2\le i\le J}\Delta_i\le 3\ln J+O(1).
~~~

The series diverges under our hypothesis. We claim there are infinitely many $j$ such that

~~~math
           \Delta_j\ge\eta,\qquad
           \sum_{i=j+1}^{j+w_j}\Delta_i\le100\epsilon .                 \tag{3}
~~~

Indeed call an index qualifying if its drop is at least its own $\eta$. There are infinitely many since the thresholds are summable. If (3) failed eventually, start at any sufficiently late qualifying $j$. Jump to the last qualifying index $j'$ in the next $w_j$ positions. This exists and

~~~math
       \sum_{j\lt i\le j'}\Delta_i\ge 99\ln j/j ,
~~~

since the omitted terms have sum at most $w_j\eta=o(\epsilon)$. But $\ln(j'/j)\le w_j/j\le16\ln j/j$. Iterating the jumps would therefore give partial sums at least $6\ln J-O(1)$ along the visited indices $J$, a contradiction.

For the more frequent conclusion, sum the forward window in (3) over $j\le J$. Each drop is used $O(\ln(2J))$ times so the sum is $O(\ln^2(2J))$. Markov's inequality gives the asserted exceptional count for $\epsilon=j^{-\sigma}$.

In either case $N_k<2^{j+w_j}$ eventually. Thus for $D\le l\le N_k$ we have

~~~math
                  He^{-100\epsilon}\le h_l\le H .                    \tag{4}
~~~

When the first part of (3) also holds, $h_{D/2}\ge He^\eta$.

## A lower estimate at a moving unit

Write $b_n=\sum_{p,x}z^n/\pi_n$ and $t=e^{-2H}$. Put $n_0=\lfloor k/(1-t)\rfloor$. The degree bound gives $n_0\le N_k$ eventually, and $\ln n_0\asymp j$. We prove

~~~math
       b_{n_0}\ge t^{n_0}\exp(-O(D\ln n_0))
                     =t^{n_0}\exp(-o(k\eta)).                         \tag{5}
~~~

The point is uniformity while both the unit and the width change. Take $n=n_0$, fix a unit $\beta$ attaining $h_D$, and put

~~~math
                         m=\lceil100 D\ln n/H\rceil .
~~~

Here $m\ln m=o(n)$ since $n\asymp k/H$ and $D j^2/k\to0$.

### Capturing the correct log measure

Use all nonzero ternary polynomials of degree below $m$ vanishing at $\beta$, and let $A$ be their monic gcd. The [embedding estimate](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question) gives binary log support at most $mH+D\ln(6m)\le1.02mH$, so this list is nonempty. Dividing out initial powers of the variable preserves vanishing. Thus $A$ is integral with unit ends. The partitions of binary words at length $m$ agree exactly at $\beta$ and in the quotient by $A$.

By the [Gaussian bound for this gcd](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#the-common-divisor-of-all-binary-differences), now at finite length,

~~~math
                   \Phi_{\pi^2}(\ln M(A))\le1.02H .
~~~

Indeed the collision probability is at least the reciprocal of the support size. Since $\Phi_{\pi^2}(u)\sim u$ at zero and $H\to0$, we have $\ln M(A)<1.2H$. The minimal polynomial of $\beta$ already contributes $H$. Another nontorsion factor, even a repeat, contributes at least $h_m\ge H e^{-100\epsilon}$ by (4). Consequently $\ln M(A)=H$.

### Controlling the late Gram increment

We claim that the log least norm $\lambda_{A,n}$ of a monic real multiple of $A$ of degree $n-1$ satisfies

~~~math
                      \lambda_{A,n}\le H+O(mH/n).                     \tag{6}
~~~

The possible extra cyclotomic factors of $A$ are allowed to have multiplicities. Apply the [minimizing span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) to the integer relation lattice in $\mathbb Z[T]/(A)$, with threshold $u=\ln\sqrt2$. At width $m$ the minimum of $u$ times codimension plus log covolume is $O(mH)$ by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). This also bounds the minimum at shorter widths by monotonicity. The relation kernel is saturated and $T$ is invertible, so the argument applies directly without an index loss. More explicitly, the chosen minimizing spans embed under both paddings and their codimensions are nonincreasing between $m/2$ and $m$, since the dimensions grow by at least one. The codimensions are $O(mH)=o(m)$. At two successive equal codimensions the earlier minimizing lattice consists of all fitting shifts and integer combinations of one primitive polynomial $G$ of degree $O(mH)$ divisible by $A$. Its first $\gg m$ shifts have log volume $O(mH)$.

Apply the [Gram increment bound for every factor (1)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) with multiple $G$, factor $A$, initial block of $\lfloor m/4\rfloor$ shifts and final index $n-\deg A$. The initial log volume is still $O(mH)$, since every successive orthogonal length of shifts of an integer polynomial is at least one. This gives (6).

### Using the ordinary collision matrix

Let $x$ be any reduction of $\beta$ at an $n$-bit prime. In the [variational formula (3)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-rational-finite-experiment) take a maximizer $v$ normalized to

~~~math
                   \|v\|^2+L v^{\mathsf T}K v=1,\qquad v_{n-1}^2=1-z .
~~~

For every ternary relation from our list and every fitting shift, the pairing with $v$ has magnitude at most $e^{-c n}$. Indeed require its block in the difference word, and separate returns at $\beta$ on the prefix and suffix. This implies a return modulo $p$. The event has probability at least $4^{-m}e^{-nH}(6n)^{-2D}=e^{-o(n)}$, and the unspecified parts have conditional mean zero. Now use the exponential size of $L$.

In each window of $2m$ sites the fitting shifts of these relations span all fitting multiples of $A$ over the reals. To see this divide the list by $A$ and choose a quotient of largest degree $l$. If $l>0$, reduce modulo that quotient. The others generate every residue since their common gcd with it is one. Represent residues using multipliers of degree below $l$, then subtract the lifted representation to leave a multiple of the chosen quotient. All products before restoring $A$ have degree at most $2m-1-\deg A$ since $l\le m-1-\deg A$. The constant case is immediate.

An independent spanning selection of the shifted ternary vectors in this window has least nonzero singular value at least $(2m)^{-2m}$, by a nonzero integer minor and the bound $2m$ on each singular value. Each shift of $A$ in the window has norm at most $2^m e^H$. Thus every fitting shift of $A$ in the full word pairs to within $e^{-c' n}$ with $v$, using $m\ln m=o(n)$.

The global matrix of shifts of $A$ has least singular value at least $n^{-\deg A}$. Indeed multiplication by each linear factor $T-\alpha$ has inverse on its image of norm at most $n$ in these lengths. Recover coefficients from the top if $|\alpha|\le1$, from the bottom otherwise, using the triangular recurrence with weights of magnitude at most one. This bounds the inverse norm by the sum of at most $n$ shifts. Since $m\ln n=o(n)$, the projection of $v$ onto all these multiples has norm $O(e^{-c'' n})$. The squared length of the projection of $e$ onto their span is $e^{-2\lambda_{A,n}}$. Therefore

~~~math
                      z\ge e^{-2\lambda_{A,n}}-O(e^{-c'' n}).
~~~

Finally, the [uniform prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) gives at least $\pi_n\exp(-O(D\ln n))$ eligible reductions, counted with multiplicity across the primes. It applies since $D\ln n=o(n)$, and uses [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) in the root field, allowing an exceptional real zero. Equations (6) and $mH=O(D\ln n)$ give (5).

## Comparing the weights

For $u>0$ put

~~~math
       Z(u)=\sum_{n\ge k}\binom nk e^{-2nu}
                      =\frac{e^{-2ku}}{(1-e^{-2u})^{k+1}} .
~~~

The $n_0$ term at $H$ is a mode, since consecutive term ratios are $t(n+1)/(n+1-k)$. Its fraction of $Z(H)$ is at least $e^{-O(\ln n_0)}$, for example by Markov's inequality at twice the mean and maximality of this term. Indeed under the normalized comparison law at $u$, $n-k$ is a sum of $k+1$ independent geometric variables of probabilities $(1-e^{-2u})e^{-2u l}$ for $l\ge0$. Thus (5) gives a lower bound for the total finite weight of

~~~math
                          Z(H)e^{-o(k\eta)}.                           \tag{7}
~~~

For each $n$ discard the exceptional pairs of the [matrix estimate (4)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-bound-outside-an-exponentially-small-exceptional-set), and pairs with $z\le1/n$. Their total contribution to $b_n$ is $O(e^{-c_0n})$ by the prime number theorem and $2^n n^{-n}$ for the small values. Summing with the binomial coefficients costs at most $O(Z(c_0/2))$, exponentially negligible relative to (7).

On the remaining pairs (5) of that estimate and the projection argument with the exact norm $e^\lambda$ give

~~~math
         u_z=-\tfrac12\ln z\ \ge\ \lambda-e^{-c_1 n},\qquad
               \lambda\ge\max(H_P,d\ln2/(2(n-1))) .                   \tag{8}
~~~

The log error is uniform since $z>1/n$. All these $P$ have bounded measure. Thus at each prime the number at degree $d$, including root choices, is at most $\exp(Cd/\ln(2d))$ by the [bounded measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md).

Take $u$ between $H/2$ and $2H$. The sum of $z^n$ at one prime over any of these pairs with $u_z\ge u$ is at most

~~~math
                       \exp(-2nu+O(nH/j)).                            \tag{9}
~~~

Indeed for $d\le C' nH$, the count summed over the degrees is $\exp(O(nH/j))$ since $\ln(nH)\asymp j$ by the degree bound. For larger degrees the summand including the count is at most $2^{-d/2}$ by (8), and $C'$ can be chosen large enough.

By (4) and (8) we may apply (9) at $H(1-101\epsilon)$ for all remaining pairs. Also the part with $u_z>H(1+\epsilon)$ is bounded using (9) at this larger threshold. Since $1/j=o(\epsilon)$, its total contribution over all lengths is at most $Z(H(1+\epsilon/2))$. Now

~~~math
            -\frac{d}{du}\ln Z(u)=\frac{2(k+e^{-2u})}{1-e^{-2u}}
                                           \asymp k/H
                 \qquad(H/2\le u\le2H).
~~~

Together with (7) this proves the second line of (2) outside probability $e^{-c k\epsilon}$.

For the lengths use the upper comparison at $u=H(1-102\epsilon)$, absorbing the count error into the exponent. Its normalizer is at most $Z(H)e^{Ck\epsilon}$. The geometric sum description gives

~~~math
     \Pr_u\left(\left|(1-e^{-2u})n/k-1\right|>v+1/k\right)
                               \le 2 e^{-c k v^2}\qquad(0\lt v<1).
~~~

Indeed a geometric variable multiplied by its success probability has a tail at most $e^{-y}$ at $y\ge0$. Its centered moment generating function is therefore at most $\exp(C s^2)$ for $|s|\le1/2$ by expansion, uniformly in the parameter. Apply the exponential bound to the sum. Taking $v$ a sufficiently large constant times $\sqrt\epsilon$ absorbs the normalizer cost, and changing $u$ to $H$ in the scaling gives only $O(\epsilon)$ relative change. This proves the first line of (2). The finite cutoff bounds the normalized length by $O(j^3)$, so the conclusions pass to its mean.

In the selected intervals (3), if $d\le D/2$ then $u_z\ge H(1+\eta/2)$ by (8). There are at most $e^{O(D)}$ such possibilities per prime, and $D=o(k\eta)$. Thus this portion costs at most $e^{O(D)}Z(H(1+\eta/2))$, giving the lower degree assertion by (7). This step uses the finer denominator error in (5).

## The upper degree and the roots near the circle

Use the [angular doubling inequality (1)](../2026-12-18/which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#doubling-the-window) with width $n-1$. It gives

~~~math
       \sum_{P(\alpha)=0} e^{-2(n-1)|\ln|\alpha||}
              \le4(n-1)(\lambda-H_P)\ll k\epsilon .
~~~

Here $\ln(1+y)\ge y/2$ on $[0,1]$ and we used the first two lines of (2). On the other hand, since the sum of absolute log moduli is $2H_P$, Jensen bounds the left side below by

~~~math
            d\exp(-4(n-1)H_P/d)=d\exp(-(2+o(1))k/d).
~~~

For every fixed $\delta>0$, taking $d\ge(2+\delta)k/\ln(1/\epsilon)$ would make this larger than any constant multiple of $k\epsilon$ eventually. This proves the two stated upper bounds on $d$ and finishes the proof.

In particular the linear bound cannot fail solely through a small tail of extremely large lengths. It would fail even after discarding every factor below the lower degree threshold in (2) on the selected intervals. The uniform upper bound on a positive quantile of the length is still open.
