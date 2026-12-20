# The pressure of primitive returns during a delay

A delay in the [normalized binary collision count](the-first-return-of-the-normalized-binary-collision-count.md#the-finite-question) forces two exponential rates close together. One is measured at the full length $n$. The other is the first-return rate obtained by repeating pieces of length at most $n$. Summing over the pieces removes a logarithmic loss in the length of the delay.

## A finite pressure test

Use an $n$-bit prime and a multiplier $x$ of order at least $n$. Let $C_j$ be the probability that two independent uniform binary words on the first $j$ powers have the same sum. Put

~~~math
 C_0=1,\qquad s=-\frac{\ln C_n}{n},\qquad
 R=e^s,\qquad q=R/2,\qquad b=\left\lfloor\frac{\ln2}{s}\right\rfloor .
~~~

We work with $b\ge2$, so $1\lt R\lt2$. Read the differences of the words in order of increasing exponent. A **primitive return** is a nonempty word of differences summing to zero with no proper nonempty prefix summing to zero. Write $f_j$ for its probability at length $j$. The numbers through length $n$ are computed from the original counts by splitting at the first zero prefix,

~~~math
                 f_j=C_j-\sum_{a=1}^{j-1} f_a C_{j-a}.
~~~

Use a variable $z$ marking degree, one less than length. Define

~~~math
       A(z)=\sum_{l\ge1}4f_{l+1}z^l,\qquad
       D(z)=\frac{A(z)}{1+A(z)},\qquad
       D_{\lt n}(z)=\sum_{1\le l\lt n} [z^l]D(z)\,z^l .
~~~

The last polynomial only uses the given $n$ counts. Its coefficients are nonnegative by the factorization below. Define $t_n$ by

~~~math
                           D_{\lt n}(e^{t_n})=1 .
~~~

There is a unique positive solution. Equivalently $e^{t_n}$ is the convergence radius of the positive series $D_{<n}/(1-D_{<n})$ of arbitrary concatenations of the allowed pieces.

Take any injective prefix $i$, so $C_i=2^{-i}$. Put

~~~math
                 c_R=\frac{4-2R}{4-R}.
~~~

Suppose that for some integer $i\lt M\le n$ there is no return to the level of this prefix,

~~~math
                   R^j C_j\lt q^i\qquad(i\lt j\le M).
~~~

Then, provided the argument of the logarithm is positive,

~~~math
    \boxed{\displaystyle
         M(t_n-s)\le-\ln\left(c_R-\frac4R(M-i)q^i\right).}            \tag{1}
~~~

Thus for $s\to0$ and $M q^i\to0$, a delay through $M$ gives $M(t_n-s)\le\ln(3/2)+o(1)$. This statement is at a single input.

For a uniform test use the [prescribed prefix](the-first-return-of-the-normalized-binary-collision-count.md#the-finite-question). It is one less than the first length $l$ at which the powers have two equal sums with digits in $[0,2^{l+1}]$. For uniform exponential growth of ordinary subset sums it suffices that for some $c>0$, some integer $b_0\ge2$ and an unbounded set of bit lengths, all eligible inputs with $b\ge b_0$ at those lengths satisfy

~~~math
         \boxed{\displaystyle
         t_n-s\ge \frac{c\sqrt{s}}{i}\exp\left(-\frac{\pi^2}{8s}\right).} \tag{2}
~~~

Another sufficient test, using only algebraic numbers, is

~~~math
                D_{\lt n}\left(R\left(1+\frac1{i4^b}\right)\right)\le1.   \tag{3}
~~~

Conversely positive growth bounds $b$ by the [shattering argument](the-first-return-of-the-normalized-binary-collision-count.md#why-the-two-tests-suffice), making these uniform assertions true for a sufficiently large $b_0$. Neither uniform inequality is proved here.

## Two decompositions of the return words

The first, at zero prefixes, gives

~~~math
          R^j C_j=\sum_{a=1}^j R^a f_a \,R^{j-a} C_{j-a}.
~~~

Consequently $\sum_{a=1}^n R^a f_a\ge1$. Otherwise induction starting at $C_0=1$ would give $R^j C_j\lt1$ at every positive $j\le n$, contrary to $R^n C_n=1$. Since $f_1=1/2$, it follows that $A_{<n}(R)\ge 4(1-q)/R$, where the subscript denotes the same truncation as for $D$.

The second decomposition is the [visible splice identity (5)](../2026-12-09/the-first-return-rate-at-the-original-reciprocal-unit.md#detecting-every-splice-on-the-actual-returning-word). For a primitive return of degree $l\ge1$ and differences $w_a$ one cuts at every internal index $j$ with

~~~math
               w_j=0,\qquad x^{-j}\sum_{a\lt j}w_a x^a\in\{-1,1\}.
~~~

The sign of the partial sum determines the unique nonzero digit to complete the left piece, and the opposite digit starts the right piece. Both pieces are primitive returns. The test at every other index is preserved on its side of the split. Conversely join pieces by choosing their relative signs to cancel the two endpoint digits at the common site. This gives exactly the indicated cut. The two endpoint weights $1/4$ are replaced by one weight $1/2$ and half the sign pairs are allowed, giving a factor of four in the probability. Thus $[z^l]D$ is four times the probability of a primitive return of length $l+1$ having no such cut, and

~~~math
                    A=D+D^2+D^3+\cdots .
~~~

This proof works for an odd prime or a nonzero algebraic source. At $z=1$ the primitive probabilities sum to at most one since they are disjoint first-return times. Hence $A(1)\le2$ and $D(1)\le2/3$.

At $R$, if $D_{<n}(R)\lt1$, summing the powers of the truncated polynomial bounds $A_{<n}(R)$ from above by $D_{<n}(R)/(1-D_{<n}(R))$. Thus in all cases

~~~math
                 D_{\lt n}(R)\ge c_R .
~~~

This proves existence and uniqueness of $t_n$. On the other hand, injectivity excludes primitive returns of lengths $2$ through $i$. Under the delay hypothesis,

~~~math
      D_{\lt M}(R)\le A_{\lt M}(R)
                \le\frac4R\sum_{i\lt j\le M} R^j C_j
                \le\frac4R(M-i)q^i .
~~~

If $t_n>s$, all remaining degrees acquire a factor of at least $\exp(M(t_n-s))$ on passing from $R$ to $e^{t_n}$. Since the total there is one, this proves (1). The case $t_n\le s$ is automatic.

## A longer interval without a return

Fix a nontorsion algebraic unit $\beta$ of degree $d$ and sufficiently small positive $H=\ln M(\beta)$. In this section use the powers of $\beta$ itself, and let $K_j=-\ln C_j$. Define

~~~math
 \begin{aligned}
   a&=\pi^2/8,\qquad L=\ln(1/H),\qquad
   \epsilon=H-\Phi_{\pi^2}(H)\asymp\sqrt H\, e^{-a/H},

   \\ G&=d+\sum_\alpha\ln\left(1+\min\left(e^{a/H},
                            \frac1{d\,|\ln|\alpha||}\right)\right).
 \end{aligned}
~~~

Here $\alpha$ runs through the conjugates with the reciprocal interpreted as infinity on the circle. The estimate on $\epsilon$ follows from the [truncation integral (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). If $k$ is the number of neutral conjugates then $G\gg dL+k/H$ since $\sum_\alpha|\ln|\alpha||=2H$.

Use also the angular quantity $\mathcal A=1+E_P(\lceil d H^{-9}\rceil)/d$ of the [angular energy estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md). Here $E_P(w)$ is the log volume of the first $w$ coefficient shifts of the minimal polynomial minus $wH$. Put

~~~math
                     G_*=G+\frac{d L^{3/2}}{\sqrt{H\mathcal A}} .
~~~

We claim that for an absolute $c_0>0$, all $\sigma\le H+\epsilon$ and

~~~math
                         M=\lfloor c_0 G_*/\epsilon\rfloor ,
~~~

one has

~~~math
         \boxed{\displaystyle
          K_j-j\sigma > d(\ln 2-\sigma)
                       \qquad(d\lt j\le M).}                          \tag{4}
~~~

The term $G$ alone already suffices for the uniform tests. To prove (4) take $\sigma=H+\epsilon$. The difference of its two sides decreases with $\sigma$ since $j>d$, so this proves the claim for every smaller $\sigma$ as well.

For $d\lt j\le d/\sqrt H$ use the [two-block calculation (4)](the-first-return-of-the-normalized-binary-collision-count.md#the-whole-interval-after-the-injective-prefix). It gives $K_j-K_d\ge\ln(4/3)\min(j-d,d)$, which exceeds $(j-d)\sigma$. Write $N_0=\lfloor d e^{a/H}\rfloor$. For the remaining widths use Haar probability on the power-basis torus, put $\theta_i(y)$ equal to the centered turn of $y$ on $\beta^i$, and write

~~~math
              Z_j=\int\exp\left(-\pi^2\sum_{i=0}^{j-1}
                                     \theta_i(y)^2\right)dy .
~~~

The binary collision Fourier factors give $C_j\le Z_j$. The [successive Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives for $0\le m\le j$,

~~~math
      K_j-j\sigma\ge -\ln Z_m-m\Phi_{\pi^2}(H)-2\epsilon j+
          \sum_{h=m+1}^j\left(\Phi_{\pi^2}(r_h)-\Phi_{\pi^2}(H)\right),  \tag{5}
~~~

where the successive log volume increments satisfy $r_h\ge H$, with infinity for $h\le d$. For $m=0$ the sum is $\gg dL$ once $j\ge d/\sqrt H$ and $\gg G$ once $j\ge N_0$. Indeed the [reflected root estimate (7)](the-first-block-and-an-abel-test-for-the-excess-of-unused-marks.md#the-additional-cost-of-roots-close-to-the-circle) gives at $h>d$ a contribution at least an absolute positive constant times

~~~math
              h^{-1}\#\{\alpha: |\ln|\alpha||\le 1/(16h)\}.
~~~

Here $\Phi_{\pi^2}(r)-\Phi_{\pi^2}(H)\gg\min(1,r-H)$ for small $H$. At least half the roots contribute up to $d/\sqrt H$. Up to $N_0$ the harmonic sum for each root gives its term of $G$ with an absolute additive loss, absorbed by the first $d$ terms or by the $dL$ bound. Since $\epsilon N_0\ll d\sqrt H$, this proves (4) through $N_0$.

To obtain the additional term of $`G_*`$, we may assume $dL^{3/2}/\sqrt{H\mathcal A}>G$. Choose

~~~math
                     m=\left\lfloor\frac{dL}{H\sqrt{\mathcal A}}\right\rfloor .
~~~

Then $d\lt m\le N_0$ for small $H$. The inequality

~~~math
          e^{-\pi^2 u^2}\le 1-\tfrac14\sin^2(\pi u)
                         \qquad(|u|\le 1/2)
~~~

follows from $1-e^{-x}\ge x/(1+x)$ and $\sin^2(\pi u)\le\pi^2 u^2$. The right side is the average of a binary collision factor when the site is included independently with probability $1/4$. Thus $Z_m$ is at most the mean collision probability on the resulting random mask. In the [masked estimate (2a)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#consequences-for-ordinary-binary-sums) the parameter $\max(1,(m/d)\sqrt{H\mathcal A}/L)$ is comparable to $H^{-1/2}$. On every mask of size $w$ the collision probability is bounded by the maximum atom, at most $\exp(-c w\sqrt{HL})$ for an absolute $c>0$. Averaging over the binomial size gives

~~~math
       -\ln Z_m-m\Phi_{\pi^2}(H)\gg
                 m\sqrt{HL}\asymp\frac{dL^{3/2}}{\sqrt{H\mathcal A}} .
~~~

In (5) retain this bound and drop the nonnegative sum. Taking the better of this and the $m=0$ estimate shows $`K_j-j\sigma\ge c_1 G_*-2\epsilon j`$ for all $j\ge N_0$. Choosing $c_0$ sufficiently small proves (4), since $`G_*/d\to\infty`$.

## The native pressure gap

Let $\gamma=\lim_j K_j/j$ and $t=\liminf_j(-\ln f_j)/j$ on the algebraic source, with $-\ln0=+\infty$. Supermultiplicativity of $C_j$ gives the first limit. We have $H-\epsilon\le\gamma\le H$ by the Gaussian estimate and the embedding bound on the support size. In particular a nontrivial primitive return exists. Then

~~~math
      \boxed{\displaystyle
              0\le t-\gamma\ll
              \frac{\sqrt H}{G_*}\exp\left(-\frac{\pi^2}{8H}\right).}  \tag{6}
~~~

The lower bound follows from $f_j\le C_j$. If $t>\gamma$, set $R=e^\gamma$. The renewal identity at $R$ gives $\sum_{j\ge1} f_j R^j=1$. Indeed the first-return series converges beyond $R$ and a value below one would extend the return series beyond its radius by summing the geometric series at a slightly larger real argument. A value above one would contradict convergence of the return series below $R$. Thus $D(R)=c_R$. The splice identity also gives $D(e^t)\le1$ by increasing limits from inside the radius of $A$. These are the [critical mass identities](../2026-12-09/the-first-return-rate-at-the-original-reciprocal-unit.md#detecting-every-splice-on-the-actual-returning-word).

Use (4) with $\sigma=\gamma$ and repeat the proof of (1) with $D$ in place of $D_{<n}$. We have $M q^d=o(1)$, where $q=R/2$. Indeed $`G_*\ll d/H`$ by definition and $\mathcal A\ge1$, while the [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) implies $\ln d\gg H^{-1/3}L$. Hence $\ln M=O(\ln d+1/H)=o(d)$. It follows that

~~~math
                       M(t-\gamma)\le\ln(3/2)+o(1),
~~~

proving (6). In particular for Salem units the upper bound is $O(H^{3/2}e^{-\pi^2/(8H)}/d)$. The estimate allows $t=\gamma$.

## Returning to the finite test

Suppose uniform exponential growth fails. Use the [slow choice of reductions](an-exponentially-small-excess-at-one-prescribed-size.md#choosing-the-reductions-slowly-enough) on a sequence of units with $H\to0$, taking $n$ sufficiently large for each member before passing to the next one. At every sufficiently large bit length this gives an eligible input preserving all binary equalities through length $n$. The [prescribed-prefix argument](the-first-return-of-the-normalized-binary-collision-count.md#why-the-two-tests-suffice) gives $i=d$. We can also ensure $n>M$ and

~~~math
                   H-\epsilon\le s\le H+\epsilon
~~~

by the Gaussian lower bound on $K_n/n$ and the support upper bound. Thus $b\to\infty$. Use (4) with $\sigma=s$, then (1), obtaining

~~~math
            t_n-s\ll\frac{\epsilon}{G_*}
              \ll\frac{\sqrt s}{i\ln(1/s)}
                          \exp\left(-\frac{\pi^2}{8s}\right).           \tag{7}
~~~

Indeed $1/s=1/H+o(1)$ and again $M q^d=o(1)$. This rules out (2) along these inputs. It also rules out (3), since (3) requires $t_n-s\ge\ln(1+1/(i4^b))$ and $\ln(4^b)\le2(\ln2)^2/s$ with $2(\ln2)^2\lt\pi^2/8$.

The outstanding direction is to force enough early mass, or a large enough gap in the finite primitive pressure. A large total tilted mass through $n$ alone does not locate that mass before the delay.
