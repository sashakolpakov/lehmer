# Counting narrow bands of exponential sums on several intervals

## From a Laplace estimate to actual frequencies

Take an odd prime $p$, a nonzero multiplier $x\bmod p$, an even width $n$ and $k$ independent uniform draws $D$ from the first $n$ positions, with replacement. Write $H_y(D)$ for the collision entropy in bits of the sum of the indicated powers of $y$ with independent fair bits given the list. Put

~~~math
       q=k/n,\quad z_0=q\ln2,\quad
       \Delta=\tfrac12-\frac{\mathbb E[H_{x^2}(D)-H_x(D)]}{k},
                       \qquad E=k\Delta .
~~~

Assume $k$ sufficiently large and $\Delta$ sufficiently small. These are absolute cutoffs. The [repeat and imbalance estimates](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#repeated-positions-and-the-half-bit-bound) give $q\ll\Delta$ and $\Delta\gg k^{-1/2}$.

For an interval $I$ of integer positions, define

~~~math
     e_i(u)=\exp(2\pi\mathrm i u x^i/p),\qquad
     T_I(u)=\sum_{i\in I} e_i(u),\qquad T=T_{[0,n)} .
~~~

Let $u$ be uniform modulo $p$. For any fixed $0<\alpha<\beta<1$,

~~~math
 \boxed{\displaystyle
      -\log_2\Pr\{\alpha n\le |T(u)|\le\beta n\}
                   =\frac{\alpha k}2+O(E).}                          \tag{1}
~~~

The same answer holds for $\Re T(u)$ and for the upper tail with no restriction at $\beta$. This applies once $\Delta$ is sufficiently small in terms of $\beta-\alpha$. The exponent is linear in the lower endpoint. A test using only two fixed bands, with no entropy parameters to calculate, is given below.

Take $r\ge1$ disjoint intervals $I_j$ in a common interval of length $2n$. Prescribe real targets $0\le A_j\le |I_j|$ and put $A=\sum_j A_j$. For an integer $L\ge1$ put

~~~math
      D_L(u)=\max_{1\le h\le L}
                       \sum_{j=1}^r |T_{I_j}(hu)-A_j| .
~~~

There is an absolute $C$ such that with $R=C r\Delta n\ln(2+L)$,

~~~math
 \boxed{\displaystyle
        -\log_2\Pr\{D_L(u)\le R\}
             =\frac{kA}{2n}+O(r E\ln(2+L)).}                         \tag{2}
~~~

When $r\Delta\ln(2+L)\to0$ the total allowed error is $o(n)$ and the error in the exponent is $o(k)$. This permits $L=\lfloor\exp(1/\sqrt\Delta)\rfloor$ for fixed $r$. The count requires the requested readings at every indicated multiple of the same frequency.

## Two inputs to the count

Write

~~~math
       S_J(u)=\frac12\sum_{i\in J}(1-\Re e_i(u)),\qquad
       F_b(J)=-\log_2\mathbb E e^{-bS_J(u)} .
~~~

Use the [estimate for selected sites](intervals-and-selected-powers-at-the-half-bit-bound.md#the-two-slopes) and the [bound at all larger parameters](all-integer-alphabets-from-the-half-bit-deficit.md#the-laplace-transform-at-every-higher-precision). For any set $J$ in an interval of length $2n$ the first bound below holds. For a union of at most $r$ intervals there, subadditivity also gives the second,

~~~math
 \begin{aligned}
          F_{z_0}(J)&\ge q|J|/2-O(E),
          \\ F_b(J)&\le q|J|/2+O(r E\ln(2+b/z_0))\qquad (b\ge z_0).
 \end{aligned}                                                       \tag{3}
~~~

We also use phase shifts. For nonnegative $a_s$ and any characters $\chi_s$ of the prime cycle,

~~~math
   \mathbb E\exp\left(\sum_s a_s\Re(e^{\mathrm i\phi_s}\chi_s(u))\right)
       \le\mathbb E\exp\left(\sum_s a_s\Re\chi_s(u)\right).           \tag{4}
~~~

Expand the exponential after writing each real part as half the sum of a character and its conjugate with opposite phases. Only products giving the trivial character survive averaging. The triangle inequality removes the phases.

## Selecting the frequencies

Let $U_j$ be the initial segment of $I_j$ of length $\lfloor A_j\rfloor$ and $V_j=I_j\setminus U_j$. Write $U=\bigcup U_j$, $V=\bigcup V_j$. Use the law $Q$ proportional to $\exp(-b S_U(u))$ where $b=2L^2 z_0$. We prove

~~~math
                      \mathbb E_Q D_L\ll r\Delta n\ln(2+L).           \tag{5}
~~~

We can assume $L<p$. In fact $k-O(E)\le F_{z_0}([0,2n))\le\log_2 p$ by (3) and the zero frequency. Hence $L\ge p$ implies $\Delta\ln(2+L)\gg\sqrt k$, when (2) and (5) hold trivially.

### The initial segments

By concavity in the parameter and (3),

~~~math
        \mathbb E_Q S_U\le
         (\ln2)\frac{F_b(U)-F_{z_0}(U)}{b-z_0}
              \ll r\Delta n\ln(2+L)/L^2 .                            \tag{6}
~~~

For signs $`\epsilon_j\in\{-1,1\}`$ let $Y=\sum_j\epsilon_j\Im T_{U_j}$. By (4) we may rotate each complex coefficient to the positive real axis. For $t>0$ the increase in its magnitude over $b/2$ gives

~~~math
       \mathbb E_Q e^{tY}
       \le\exp\left(|U|\left(\sqrt{(b/2)^2+t^2}-b/2\right)\right)
       \le e^{|U|t^2/b}.
~~~

Summing over all signs and optimizing $t$ gives $\mathbb E_Q\sum_j|\Im T_{U_j}|\ll\sqrt{r n/b}$. For $|v|=1$ and positive integer $h$,

~~~math
      |v^h-1-\mathrm i h\Im v|\le h^2(1-\Re v).
~~~

Indeed $|v^h-1-h(v-1)|\le\binom h2|v-1|^2$ by the geometric sum. Thus the mean of the maximum over $1\le h\le L$ of $\sum_j\left|T_{U_j}(hu)-|U_j|\right|$ is at most

~~~math
       O\left(L\sqrt{r n/b}\right)+2 L^2\mathbb E_Q S_U
               \ll r\Delta n\ln(2+L),
~~~

since $\Delta\gg k^{-1/2}$.

### The remaining segments

Fix $1\le h\le L$ and any complex $\omega_j$ of modulus one. By (4),

~~~math
 \begin{aligned}
  \mathbb E_Q \exp\left(\frac{z_0}2
                       \sum_j\Re(\omega_j T_{V_j}(hu))\right)
    &\le 2^{q|V|/2+F_b(U)}
            \mathbb E \exp(-b S_U(u)-z_0 S_V(hu))
    \\ &\le 2^{q|V|/2+F_b(U)-F_{z_0}(U\cup V)}
     \le 2^{O(r E\ln(2+L))}.
 \end{aligned} \tag{7}
~~~

For the second inequality use $S_U(hu)\le h^2 S_U(u)$ and the permutation $u\mapsto hu$. The maximum over fourth roots of unity of $\Re(\omega v)$ is at least $|v|/\sqrt2$. Sum (7) over the $L4^r$ choices and apply Jensen's inequality,

~~~math
    \mathbb E_Q \max_{1\le h\le L}\sum_j|T_{V_j}(hu)|
       \ll \frac{r E\ln(2+L)+r+\ln L}{z_0}
       \ll r\Delta n\ln(2+L).
~~~

Adding the bound on the initial segments and the rounding error at most $r$ proves (5).

## Returning to uniform frequencies

Choose $C$ in (2) large enough that $Q(D_L\le R)\ge1/2$ by (5). The density of $Q$ relative to uniform is at most $2^{F_b(U)}$, so

~~~math
             \Pr\{D_L\le R\}\ge 2^{-1-F_b(U)} .
~~~

In the other direction, $D_L\le R$ implies $\sum_j\Re T_{I_j}(u)\ge A-R$. Apply Markov's inequality to the exponential at $z_0/2$ and use (3) on $U\cup V$,

~~~math
             \Pr\{D_L\le R\}\le 2^{-q(A-R)/2+O(E)} .
~~~

This proves (2).

For (1) take $r=L=1$ with target $\alpha n+R$. The entire disk lies inside both stated bands for $2R\le(\beta-\alpha)n$, giving the lower bound for the counts. For the upper bound for the modulus take a mesh of $O(k)$ equally spaced directions. One of the projections must be at least $\alpha n-O(n/k^2)$, and (4) allows the same exponential estimate in each direction. The loss $O(\log k)$ in the exponent is absorbed by $E\gg\sqrt k$. This proves (1), including its upper tail version. The proof gives the same exponent when all $L$ multiples must be in the band, with error $O(E\ln(2+L))$ provided $2R\le(\beta-\alpha)n$.

## A test using two fixed bands

Take an $n$-bit prime and a multiplier of order greater than $p^{1/3}$. For the same sum $T$ at uniform $u$, write

~~~math
       P=\Pr\{1/4\le |T(u)|/n\le1/3\},\qquad
       Q_2=\Pr\{1/2\le |T(u)|/n\le2/3\}.
~~~

The following statement is equivalent to uniform exponential growth of ordinary binary sums at all sufficiently large primes for every multiplier of order at least the bit length.

**Two-band inequality.** There exist constants $c,\eta>0$ such that at all sufficiently large even $n$ and all inputs above,

~~~math
                P\ge 2^{-cn}\quad\Longrightarrow\quad
                         Q_2\le P^{2+\eta}.                          \tag{8}
~~~

To prove sufficiency suppose uniform growth fails. By the [attainment of the half-bit bound](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#attaining-the-boundary-under-failure), at every sufficiently large $k$ there is an input with $k\le n\le k^2$ and $\Delta=o(1)$. Thus $k/n\to0$. By (1) on these same inputs,

~~~math
               -\log_2 P=k/8+o(k),\qquad
               -\log_2 Q_2=k/4+o(k).
~~~

This violates (8) for every $c,\eta>0$. It would already suffice to prove (8) on the widths $k\le n\le k^2$ for any unbounded sequence of $k$.

Conversely, under uniform growth the largest number $m$ of sites among the first $n$ with distinct binary sums is at least $\delta n$ for some fixed $\delta>0$, by the [shattering consequence](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#what-a-pair-of-bits-would-have-to-do). We include the exponential tail argument. Translate a maximizing set by all shifts from $1-n$ through $n-1$ and intersect with the original interval. Each site is covered $m$ times, and each translated set still has distinct binary sums. On each such set $J$ and for $0<t\le1/2$, use $e^{t v}\le e^{t^2}(1+t v)$ for $|v|\le1$ to get

~~~math
        \mathbb E\exp(t\Re(\omega T_J(u)))\le e^{t^2 |J|}
                              \qquad (|\omega|=1).
~~~

Indeed in the product of the linear factors only the constant term survives integration, since a nonempty signed relation would equate two binary sums. By convexity over translates,

~~~math
        \mathbb E\exp\left(\frac{tm}{2n-1}\Re(\omega T(u))\right)
                    \le e^{t^2m}.
~~~

For $|T|\ge n/4$ one of four projections is at least $n/8$. With $t=1/32$, Markov's inequality gives $P\le4e^{-m/1024}$. Choosing $c$ sufficiently small makes the premise of (8) impossible. The proposed gain in (8) is open.

## Addition within a single band

There is a second test involving only the set

~~~math
       \mathcal A=\{u:n/4\le |T(u)|\le n/3\},\qquad
       P=|\mathcal A|/p .
~~~

Suppose $\Delta$ is sufficiently small and let $L\ge2$ satisfy $\Delta\ln(2+L)\le c_0$ for a sufficiently small absolute $c_0>0$. There exists $B\subseteq\mathcal A$ with

~~~math
  \boxed{\begin{aligned}
      |B|&\ge 2^{-O(E\ln(2+L))}|\mathcal A|,
      \\ \left|\left\{\sum_{\nu=1}^L x^{j_\nu} b_\nu:
           0\le j_\nu\le s,\ b_\nu\in B\cup(-B)\cup\{0\}\right\}\right|
            &\le 2^{qs/2+O(E\ln(2+L))}|B|
                                       \qquad (0\le s\le n/4).
  \end{aligned}}                                                     \tag{9}
~~~

Moreover $hu\in\mathcal A$ for all $u\in B$ and $1\le h\le L$. The same set works for all integer $s$ in the stated range. In particular the cost of allowing all the shifts up to $s=\lfloor\Delta n\rfloor$ is absorbed into the error, even though $\Delta n\gg k$.

For the proof take $r=1$, $I_1=[0,n)$ and $A_1=n/4+R$ in (2), increasing $C$ if necessary. The initial segment $U$ then has length $m=\lfloor n/4+R\rfloor$. Take $B$ to consist of the frequencies satisfying both

~~~math
         D_L(u)\le R,\qquad S_U(u)\le C'\Delta n\ln(2+L)/L^2.
~~~

By (5), (6) and Markov each failure costs at most $1/4$ under $Q$ for sufficiently large absolute constants. We have $2R\le n/12$ by the choice of $c_0$, so all required multiples belong to $\mathcal A$. By (3),

~~~math
            |B|\ge p2^{-qm/2-O(E\ln(2+L))}.
~~~

Together with (1) this gives the first bound in (9). For $J=[0,m-s)$ and a sum $v$ as in (9), the triangle inequality for the square root of $S_J$ and containment of $j_\nu+J$ in $U$ give

~~~math
            S_J(v)\le L^2\max_{u\in B}S_U(u)
                         \le C'\Delta n\ln(2+L).
~~~

Testing at $z_0$ and using (3) bounds the number of such $v$ by $p2^{-q(m-s)/2+O(E\ln(2+L))}$. This proves (9).

For the ordinary additive energy, write

~~~math
       \mathcal E(\mathcal A)=
           \#\{(a,b,c,d)\in\mathcal A^4:a+b=c+d\bmod p\}.
~~~

Taking $L=2$, $s=0$ and using Cauchy–Schwarz gives

~~~math
       \boxed{\displaystyle
        |\mathcal A|^3\ge\mathcal E(\mathcal A)
            \ge |B|^4/|B+B|\ge 2^{-O(E)}|\mathcal A|^3.}              \tag{10}
~~~

In particular a sufficient condition for uniform growth is the following **one-band inequality**. With the same prime and order hypotheses as in (8), prove for some $c,\eta>0$ at all sufficiently large even widths that

~~~math
         P\ge 2^{-cn}\quad\Longrightarrow\quad
                    \mathcal E(\mathcal A)\le P^\eta|\mathcal A|^3 .
~~~

Indeed on the inputs forced by failure we have $-\log_2 P\sim k/8=o(n)$ and $E=o(k)$, contradicting this by (10). Under uniform growth the premise is again impossible for small enough $c$. The open step is to obtain this power saving or to exclude the simultaneous small sumsets in (9). A loss bounded by a constant factor in the energy would still be compatible with (10).
