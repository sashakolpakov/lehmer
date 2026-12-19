# A sharp bound from one coefficient of the match series

The [Tauberian converse](a-tauberian-converse-at-one-abel-parameter.md) has a consequence for a single coefficient. We can fix the length before seeing the prime. A near minimum at this length forces the profile at every multiple of the length, with a bound on the **sum** of absolute errors.

## A finite question

Use the [integer subset counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) at an odd prime $p$ of bit length $n$ with $y$ of order at least $n$. Define

~~~math
 \begin{aligned}
     D &= 1-\frac{L(1)}{L(0)},&
     p b &= \frac{\sum_a L(a)}{L(0)},
     \\ J(k)&=\frac{\sum_a N_k(a)L(a)}{4^k L(0)},&
     Q_k &= J(k)+1000\,kD^2 .
 \end{aligned}
~~~

Consider only multipliers satisfying

~~~math
                           pb\le n^{\lceil\log_2 n\rceil}.           \tag{1}
~~~

The following inequality, with all denominators clearable, would suffice for uniform exponential growth of ordinary subset sums. For arbitrarily large integers $k$, at every sufficiently large prime depending on $k$, prove

~~~math
                       \boxed{Q_k\ge1.}                              \tag{2}
~~~

The constant $1000$ puts all potentially relevant lengths inside the range of the positive remainder in the Tauberian bound. We do not optimize it.

## The bound and its conditional sharpness

Put $G(v)=2\Phi(-\sqrt v)$ for the standard normal distribution function $\Phi$. Define

~~~math
    a=\frac{4000}{\pi},\qquad
    v_* e^{v_*}=\frac{1}{2\pi a^2},\quad v_*>0,\qquad
    q_*=G(v_*)+a v_* .
~~~

These constants are independent of $p,y,k$. The function $f(v)=G(v)+av$ on $[0,\infty)$ is strictly convex and has its unique minimum $`q_*<1`$ at $`v_*`$, since $G'(v)=-e^{-v/2}/\sqrt{2\pi v}$ and $G(0)=1$.

**Theorem.** There is an absolute $\eta>0$ such that at every prime under (1), as $k\to\infty$,

~~~math
                          Q_k\ge q_*-O(k^{-\eta}).                   \tag{3}
~~~

If uniform exponential growth fails, then at **every sufficiently large** $k$ there are arbitrarily large primes with eligible multipliers satisfying (1) and

~~~math
                          Q_k=q_*+O(k^{-\eta}).                      \tag{4}
~~~

Consequently even a fixed positive improvement over $`q_*`$ for arbitrarily large $k$ and all sufficiently large primes would suffice. Uniform growth itself bounds $D$ away from zero by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin), and then $Q_k$ grows at least linearly. Thus the threshold (2) is equivalent to the growth problem. We have proved (3), leaving (2) open.

## A quantitative inverse statement

Let $h=\pi D^2/4$. Suppose $`Q_k\le q_*+\rho`$ with $0\le\rho=o(1)$ and (1) holds. Then, after decreasing $\eta$ if necessary,

~~~math
 \boxed{\begin{aligned}
       |kh-v_*|&\ll\sqrt{\rho+k^{-\eta}},
       \\ \frac1k\sum_{j\ge1}
                  \left|J(j)-b-G\left(\frac{jv_*}{k}\right)\right|
                                &\ll\sqrt{\rho+k^{-\eta}} .
 \end{aligned}}                                                       \tag{5}
~~~

There is also an algebraic restriction. For the lift obtained in the [Tauberian proof](a-tauberian-converse-at-one-abel-parameter.md#obtaining-the-lift-without-profile-assumptions), sample two independent expanding conjugates, assigning probability proportional to log modulus. The probability that their angular distance is at most $h$ is $O(\rho+k^{-\eta})$.

### Proof of the lower bound and stability

We can restrict to $Q_k<1$. Then $kh<1/a=\pi/4000$ and $D\to0$. By the Tauberian proof there is a lift of log measure $H$ with $h/H=1+O(H^{1/8})$. Thus $v=kH\le10^{-3}$ for all sufficiently large $k$. The [positive remainder (8)](a-tauberian-converse-at-one-abel-parameter.md#the-short-lengths-dominate-possible-cancellation) and the [additive profile error](the-exact-match-profile-through-logarithmically-many-decay-times.md#two-gaussian-replacements) give

~~~math
       J(k)\ge G(v)+10^{-6}v^{-3/2} V_k-O(H^\eta),\qquad
       V_k=\|I-A^k(A^*)^k\|_{\rm HS}^2,
~~~

where $A$ is the contraction of the lift. The inequality remains valid for $v\to0$. Since $G$ is Lipschitz in $\sqrt v$ and $v\le10^{-3}$, replacing $G(v)$ by $G(kh)$ costs $O(H^{1/8})$. Taking $\eta\le1/8$ and using $H\ll1/k$ gives

~~~math
                 Q_k\ge f(kh)+10^{-6}v^{-3/2}V_k-O(k^{-\eta}).      \tag{6}
~~~

This proves (3). The estimates are uniform since every sequence with $Q_k<1$ and $k\to\infty$ satisfies the lifting hypotheses with absolute constants.

Under the additional upper bound, $G''$ has a positive lower bound on $(0,1/a]$, so (6) gives the first estimate in (5). In particular $`v\to v_*>0`$. By [comparison (4)](a-tauberian-converse-at-one-abel-parameter.md#one-nonnegative-quantity-controls-every-length),

~~~math
              W=V_{\lfloor1/H\rfloor}\ll V_k\ll \rho+k^{-\eta}.
~~~

The [angular comparison (11)](a-tauberian-converse-at-one-abel-parameter.md#a-power-error-and-the-angular-interpretation) proves the claim on conjugates. By (7) and (10) of the same note, with their power errors,

~~~math
               h\sum_{j\ge1}|J(j)-b-G(jh)|\ll \rho+k^{-\eta}.
~~~

Since $`kh\to v_*`$ we can replace the prefactor by $1/k$ at bounded cost. Replacing $h$ inside $G$ by $`v_*/k`$ costs $`O(|kh-v_*|+1/k)`$ after normalization. Indeed subtract the two sums using monotonicity and $\sum_{j\ge1}G(jt)=1/t+O(1)$ by integral comparison. This proves (5).

### Why the upper bound would be attained under failure

Take $K$ to be the nearest integer to $`k/v_*`$. Use the [whole series construction](the-entire-match-series-in-one-prime-field.md#a-finite-test-for-the-infinite-sum) with parameter $K$. Its lift has $H=1/K+O(K^{-2})$. At arbitrarily large admitting primes the construction gives

~~~math
         \sum_{j\ge1}|J(j)-b-G(j/K)|\ll1,\qquad pb\le(\ln p)^{C_K},
~~~

using the [comparison of binomial and normal tails](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail). With $K$ fixed take $n$ large enough to ensure (1), $b\le1/k$ and the norm and return cost hypotheses of the exact profile. Hence $`kh=v_*+O(k^{-1/8})`$. By monotonicity of $J$, averaging on the preceding and following $\lfloor\sqrt k\rfloor$ indices gives $J(k)=G(k/K)+O(k^{-1/2})$. Here the derivative is bounded on a fixed neighborhood of $`v_*>0`$. This proves (4).
