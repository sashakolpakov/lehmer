# Abel cancellation for the two signs of a multiplier

Two measurements on ordinary binary words give Abel integrals whose difference tends to zero. After one explicit nonlinear correction this difference extends holomorphically past zero. Without the correction, the first-order term measures a **second moment**. Boundedness of that term would give uniform exponential growth.

## Two profiles from finite counts

Fix $w=1000$. Choose either of the following functions of a positive integer $q$ and keep the choice throughout.

~~~math
 \begin{array}{c|c}
       B(q)&\rho\\ \hline
       q^r\quad(r\ge2\text{ a fixed integer})&1-1/r
       \\ 2^q&1
 \end{array}
~~~

At $u\ge0$ put $y=e^u$, $k=\lfloor y\rfloor+2$, $n=k^8$, $m=k^7$. Use every $n$-bit prime $p$ and every multiplier $x$ of order at least $n$ modulo $p$. For the same bits in both coordinates form

~~~math
 \begin{aligned}
     A_j(x)&=\left\{\sum_{i\lt j} b_i x^i\right\},
     \\ J_j(x)&=\left\{\left(\sum_{i\lt j}b_i x^i,\sum_{i\lt j}b_i(-x)^i\right)\right\},
            \qquad b_i\in\{0,1\},\quad 0\le i\lt j .
 \end{aligned}
~~~

In fact only ordinary counts are needed, since adding and subtracting separates the even and odd positions and gives

~~~math
              |J_j(x)|=|A_{\lceil j/2\rceil}(x^2)|
                               |A_{\lfloor j/2\rfloor}(x^2)|.        \tag{1}
~~~

Let $q$ be the last injective length up to $k$, so $`|A_q(x)|=2^q`$. Keep only inputs with $`B=B(q)<y`$. Write

~~~math
    a=\frac{m}{\ln|A_m(x)|},\qquad
    l=\min\{1\le j\le m: |J_j(x)|\ge 2^B |A_j(x)|\},
                   \qquad L=\frac{l}{\ln2}.
~~~

Use infinity for an empty minimum. The two log profiles are

~~~math
 \begin{aligned}
     G_B(u)&=\ln\max\left\{1,\ \max_{p,x}
                        \frac a w\left(1-\frac{B}{y}\right)\right\},
     \\ G_L(u)&=\ln\max\left\{1,\ \max_{p,x}
                         \frac a w\frac{y}{y+L}\right\}.
 \end{aligned}                                                       \tag{2}
~~~

Omit an empty inner list. The second penalty will have a simple effect on the times at which the profiles cross a given level.

For $\Re s>0$ put

~~~math
       F_i(s)=s\int_0^\infty e^{-su}G_i(u)\,du\quad(i=B,L),
       \qquad M(s)=s\int_0^\infty e^{-su}G_B(u)^2\,du.
~~~

**Theorem.** The function

~~~math
       D(s)=F_L(s)-w^{-s}\int_0^\infty
                             e^{-su}\big(1-e^{-sG_B(u)}\big)\,du    \tag{3}
~~~

extends holomorphically to $\Re s>-\rho$ with $D(0)=0$. In particular the choice $B(q)=2^q$ gives the half-plane $\Re s>-1$. For real $\sigma\downarrow0$,

~~~math
 \boxed{\displaystyle
       \frac{F_B(\sigma)-F_L(\sigma)}{\sigma}
         =\frac12 M(\sigma)+(\ln w)F_B(\sigma)
                    -D'(0)+O\big(\sigma\ln^3(2/\sigma)\big).}        \tag{4}
~~~

The difference before division is always $O(\sigma\ln^2(2/\sigma))$. The following statements are equivalent.

1. There is an absolute $c>0$ such that $`|A_N(x)|\ge e^{cN}`$ at every sufficiently large $N$-bit prime and every multiplier of order at least $N$.
2. The quotient in (4) is bounded above on some sequence $\sigma\downarrow0$.
3. The following finite integrals are bounded above by one fixed constant for arbitrarily large positive integers $j$.

~~~math
             \int_0^{3j\ln j} e^{-u/j}
                               \big(G_B(u)-G_L(u)\big)\,du           \tag{5}
~~~

If growth fails, the quotient tends to $+\infty$. Thus (3) gives cancellation even in the possible divergent case. The open step is to bound (5) without subtracting a moment.

## How long it takes to gain the second reading

We first work in characteristic zero. For a nontorsion algebraic unit $\alpha$ of degree $d$ write $H=\ln M(\alpha)$ for its log Mahler measure. Define $`A_j,J_j`$ by the same formulas, and use

~~~math
          S_j=\ln|A_j(\alpha)|,\quad
          h=\lim_{j\to\infty} S_j/j,\quad a=1/h .
~~~

Take $q$ to be the degree of the first nonzero signed relation with coefficients in $`\{-1,0,1\}`$, or infinity if none exists. It is the last injective length when finite. The [rate estimates and degree bound](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) give

~~~math
       0\le S_j-jh\ll d\ln(2j),\qquad
       h=H\ \ (H\le1/50),\qquad
       h\ge(\ln2)/150\ \ (H>1/50).
~~~

Only $a>w$ can exceed the floor in (2). Then $`H=h<1/w`$, $q$ is finite, $d\le q$ and $a\ll(\ln(2q))^3$. Use the same $B$ as before and define $l,L$ as above with no cutoff on $j$.

We can restrict both characteristic-zero profiles to the units with $a>w$ and minimal polynomial **not even**. Indeed if $-\alpha$ is conjugate to $\alpha$, every agreement at $\alpha$ holds also at $-\alpha$ and hence $l=\infty$. In that case $\alpha^2$ has degree $d/2$ and the same log measure, by pairing opposite conjugates. Its first collision degree is $q/2$, since a relation at $\alpha$ splits into even and odd parts that vanish separately and a relation at $\alpha^2$ can be doubled in degree by substitution. Thus squaring improves the first trial. Repeating this step terminates by degree decrease.

For the remaining units $\alpha^2$ has degree $d$ and log measure $`2H<1/50`$. Indeed a degree drop would make $-\alpha$ conjugate to $\alpha$. By (1) and the rate estimates at both units,

~~~math
             \ln\frac{|J_j(\alpha)|}{|A_j(\alpha)|}
                         =jH+O(d\ln(2j)).                            \tag{6}
~~~

Consequently $l$ is finite and

~~~math
   \epsilon_\alpha=\ln\frac{L}{a B},\qquad
                |\epsilon_\alpha|\ll
                     \frac{(1+\ln B)^2}{B^\rho}.                    \tag{7}
~~~

To see this for large $q$, first test $j=\lceil2a B\ln2\rceil$. Since $a\ll(\ln(2q))^3$, the error in (6) is $O(q\ln(2B))=o(B)$ there. Thus $l\le j$. Also $l\ge B$ since $`|J_l|\le2^l`$. Use (6) at $l$ and $l-1$ to get $lH=B\ln2+O(q\ln(2B))$. No monotonicity of the ratio is needed. This proves (7) for both choices of $B$. Bounded $q$ leaves only finitely many units since each is a root of a signed polynomial of bounded degree. In particular $`\epsilon_\alpha`$ is uniformly bounded.

## Transfer of the entire profiles

Denote by $`g_B,g_L`$ the profiles (2) taken over all the remaining units with their characteristic-zero data, **without** the cutoff $`B<y`$. We have, uniformly on $u\ge0$,

~~~math
    0\le g_i(u),G_i(u)\ll \ln(2+u),\qquad
                    G_i(u)-g_i(u)=O(e^{-5u})\quad(i=B,L).          \tag{8}
~~~

Indeed for $`g_B`$ an active trial has $`B<y`$. For $`g_L`$ it needs $y>w L/a$, which implies $B\ll y$ by (7), and $`B<y`$ for large $q$ since $w>2$ and $`\epsilon_\alpha\to0`$. Thus for large $u$ we can impose the cutoff $`B<y`$ also for $`g_L`$. Active trials on compact intervals come from finitely many units. The degree bound on $a$ proves the stated growth for $`g_i`$.

Every retained finite input has $`q<k`$. By the [exact short-collision lift and prime realization](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#short-collisions-lift-exactly) for large $k$ it comes from a nontorsion unit of degree $d\le q$, log measure at most $\frac12\ln k$ and the same binary partition through width $m$. Conversely every unit with $`q<k`$ occurs there. The reading at the negative multiplier also lifts, since each signed difference at $-x$ is a signed difference at $x$ after reversing the signs on odd positions. Thus both partitions, including their joint refinement, agree at every width through $m$. For a non-even polynomial with $a>w$ and $`B<y`$, (7) gives $`l\ll a B\ll k(\ln k)^3<m`$. For an even polynomial no gain occurs. Candidates with $1/h\le w$ cannot exceed the floor at the finite width since $`S_m/m\ge h`$.

Finally for $a=1/h>w$ the replacement of $a$ by $`m/S_m`$ changes its logarithm by $O(a d\ln(2m)/m)=O(k^{-5})$. Taking maxima preserves this error. Even polynomials can be included in the comparison for the first profile by the preceding squaring argument. This proves (8), enlarging constants on the bounded initial interval. All profiles in (8) are measurable, with the finite lists constant in their input data between changes of $k$ and crossings of the cutoff $`B<y`$.

## Inverse times with an exponentially integrable discrepancy

Put $`T=\sup_\alpha\ln(a/w)`$ over the remaining units, with zero for an empty set. Allow $T=\infty$. Both $`g_i`$ increase to $T$ and are strictly increasing once positive, since any positive value comes from a strictly increasing trial. For $`0<t<T`$ let $`u_i(t)`$ be the first $u\ge0$ with $`g_i(u)\ge t`$. At a trial with $a>w e^t$ put $v=w e^t/a$. The two inverse times for that trial, before restricting to $u\ge0$, are

~~~math
  b_\alpha(t)=\ln B-\ln(1-v),\qquad
  \ln L+\ln v-\ln(1-v)
            =t+\ln w+b_\alpha(t)+\epsilon_\alpha .                  \tag{9}
~~~

Thus, using minima over these trials, put

~~~math
 b(t)=\min b_\alpha(t),\quad
 z(t)=\min(b_\alpha(t)+\epsilon_\alpha),\qquad
 u_B(t)=b(t),\quad u_L(t)=\max(0,t+\ln w+z(t)).
~~~

Each minimum is attained since its terms are at least $\ln B-O(1)$, so only finitely many trials are needed on a compact subinterval of $[0,T)$. Times are well defined also when a trial's limiting level is attained by a different one. The former trial is then omitted, since its own inverse time would be infinite.

We claim that with $`\delta(t)=u_L(t)-b(t)-t-\ln w`$,

~~~math
       \boxed{\displaystyle
           \int_0^T e^{\lambda b(t)}|\delta(t)|\,dt<\infty
                         \qquad(0\le\lambda<\rho).}                   \tag{10}
~~~

First $`|z-b|\ll1`$ by (7) and $`t=g_B(b(t))\ll\ln(2+b(t))`$ by (8). The clipping at zero is therefore confined to bounded $b,t$ and changes the integral by a finite amount. For the remaining difference $z-b$, a minimizer at $b$ bounds it from above by its $`\epsilon_\alpha`$, and a minimizer at $z$ bounds it from below by its $`\epsilon_\alpha`$. We can bound the integral of the absolute errors for each of these two choices separately.

Let $u$ stand for the selected minimum $b$ or $z$. Along a minimizing branch,

~~~math
         u=\ln B-\ln(1-v)+O(1),\qquad
         \frac{du}{dt}=\frac{v}{1-v}.
~~~

On a compact subinterval the two minima are continuous and piecewise smooth. Two distinct branches for the same minimum can meet at most once unless identical, by exponentiating their negatives to obtain affine functions of $e^t$. Identical branches have the same $a$ and the same derivative. Any tie choice gives the bounds below on the smooth pieces. Both minima strictly increase, so the images of the pieces have disjoint interiors.

It suffices to treat $u\ge1$ since $u=b+O(1)$. By (7) the integrand for this choice is bounded by

~~~math
              C(1+u)^2 e^{-(\rho-\lambda)u}(1-v)^{-\rho}.
~~~

Where $v\le1/2$ this is integrable in $t$, since the length of the $t$ range with $u\le U$ is $O(\ln(2+U))$. Where $v>1/2$ use $`dt=(1-v)\,du/v`$. The remaining power $(1-v)^{1-\rho}$ is bounded even for $\rho=1$. Summing over the disjoint images proves (10).

## Holomorphic cancellation and the surviving moment

For the moment use $`g_i`$ instead of $`G_i`$. In the half-plane $\Re s>0$, integration over levels gives

~~~math
 \begin{aligned}
     s\int_0^\infty e^{-su}g_L(u)\,du
               &=\int_0^T e^{-s u_L(t)}\,dt,
     \\ w^{-s}\int_0^\infty e^{-su}\big(1-e^{-s g_B(u)}\big)\,du
               &=\int_0^T e^{-s(b(t)+t+\ln w)}\,dt.
 \end{aligned}
~~~

Indeed in the second integral write $`1-e^{-s g_B(u)}=\int_0^{g_B(u)} s e^{-st}\,dt`$ and interchange the integrals. Absolute convergence follows from (8). The difference on the right is the integral of a difference of two exponentials. On compact subsets of $\Re s>-\rho$, its integrand is bounded by $`C|\delta(t)|e^{\lambda b(t)}`$ for some $`\lambda<\rho`$. Use the mean-value integral between the real arguments, the boundedness of $\delta$ and $t\ll\ln(2+b)$. Thus the difference extends holomorphically by (10) and vanishes at zero.

Changing back to the finite profiles in (3) contributes functions holomorphic on $\Re s>-5$ and vanishing at zero. For the nonlinear term this follows by bounding $`|e^{-sG_B}-e^{-s g_B}|`$ on compact $s$ sets by $`C|s| e^{-5u}(2+u)^C`$ using (8). This proves the continuation of (3).

For real $\sigma\downarrow0$, expanding the integral in (3) through the quadratic term gives

~~~math
       F_L(\sigma)=D(\sigma)+w^{-\sigma}
           \left(F_B(\sigma)-\frac{\sigma}{2}M(\sigma)
                              +O\big(\sigma^2\ln^3(2/\sigma)\big)\right).
~~~

The cubic remainder uses (8) and the bound $`\sigma\int_0^\infty e^{-\sigma u}\ln^j(2+u)\,du=O_j(\ln^j(2/\sigma))`$ for $j=1,2,3$, by substituting $\sigma u$. This proves (4), including its unconditional size bound.

By the [uniform growth criterion](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error), growth holds exactly when the log measures of nontorsion units have a positive infimum. Under growth, $`g_B`$ is bounded, so (8) and (4) bound the quotient. Under failure there are units with arbitrarily small positive $H$, and hence finite $q$ and arbitrarily large $a$. Repeated squaring at even minimal polynomials preserves $H$ until one reaches a non-even polynomial. Thus $T=\infty$ and $`g_B(u)\to\infty`$, which by (8) also gives $`F_B(\sigma)\to\infty`$. Jensen gives $`M(\sigma)\ge F_B(\sigma)^2`$. Formula (4) now forces divergence of the quotient to $+\infty$.

At $\sigma=1/j$, dropping the tail beyond $3j\ln j$ from the quotient costs $O(j^{-2}\ln(2j))$ by (8) and the exponential density after that point. This proves the equivalence with (5). Although the two finite profiles need only ordinary subset counts, the continuation of their corrected difference leaves the second moment in (4) uncontrolled.
