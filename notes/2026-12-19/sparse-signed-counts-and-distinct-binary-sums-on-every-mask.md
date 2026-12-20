# Sparse signed counts and distinct binary sums on every mask

Inside **each** prescribed set of positions at **every** eligible prime we find a subset on which all binary sums are distinct. The proof transfers a bound for signed words with small weights through a lattice of approximate constraints.

## Statements in the prime cycle

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$ of order $r\ge n$ and $I\subseteq[0,n)\cap\mathbb Z$ of cardinality $m\ge1$. A set $J$ of indices is called dissociated here if its $2^{|J|}$ binary sums of powers of $x$ are distinct. Put

~~~math
 b(I)=\max\{|J|: J\subseteq I,\ J\text{ dissociated}\},
 \qquad
 Z_I(z)=\sum_{\substack{v\in\{0,\pm1\}^I\\ \sum_{i\in I}v_i x^i=0}}
                                         z^{|\mathop{\mathrm{supp}}v|}.
~~~

Let $\gamma$ be the smaller of $1/100$ and the least log Mahler measure of a nontorsion algebraic unit of degree at most $n/20$ whose minimal polynomial vanishes at $x$ modulo $p$. The least of an empty class is infinite. It is enough to consider a bounded measure at bounded degree, so the minimum when needed exists by the elementary symmetric function bounds.

**Theorem.** With absolute positive constants, uniformly for $0<\lambda\le1$,

~~~math
 \boxed{\displaystyle
 \ln Z_I(\lambda\gamma/2)\le
     C m\left(\gamma e^{-c/\lambda^3}
                    +(\lambda\gamma)^2\right).}                      \tag{1}
~~~

Consequently, for all sufficiently large $n$,

~~~math
 \boxed{\displaystyle
       b(I)\gg m\gamma
           \gg m\max\left\{\frac{\ln p}r,
                    \left(\frac{\ln\ln n}{\ln n}\right)^3\right\}.}    \tag{2}
~~~

In particular the log binary support on $I$ is at least $b(I)\ln2$. The dissociation bound recovers [the earlier result on arbitrary masks](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md). The dependence on $\gamma$ also follows from the [rank and order cutoff](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) by translating a dissociated set. We use (1) to control the number of **all** signed returns on a random mask below.

For the second inequality of (2) use [the degree estimate of Louboutin recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) as in the [bound preceding (3)](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md). For any candidate unit $\beta$ of degree $d$, the nonzero norm of $\beta^r-1$ is divisible by $p$, since the reduction sends $\beta$ to $x$. Its absolute value is at most $2^d M(\beta)^r$. Here $d\le n/20$ and $\ln p>(n-1)\ln2$, so the log measure is $\gg (\ln p)/r$. This also holds up to an absolute factor for the cap $1/100$ since $r\ge n$.

## Transferring the signed series

Suppose first that some nonempty set of sites has log binary support per site at most $(\ln2)/68$. Use [the common lift from one sparse count](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection). There is a nontorsion algebraic unit $\beta$ reducing to $x$ of degree at most $n/20$, with $H=\ln M(\beta)<\tfrac12\ln(49/48)$, and a threshold $s\ge9$ as follows.

Let $\Lambda$ be the integer relation lattice on $I$ in the prime field, and let $L$ be a greatest-rank minimizer of

~~~math
                  (m-\mathop{\mathrm{rank}} L)s+\ln\det L
                      \qquad(L\subseteq\Lambda)
~~~

using covolume in the span. Every element of $L$ vanishes at $\beta$. Indeed padding by zeros puts $L$ in the minimizer on the whole interval by nesting, and the minimal polynomial of $\beta$ divides the rows there. Let $\Pi$ project orthogonally off the real span of $L$ and put $\Gamma=\Pi\Lambda$. This is a lattice since the span is rational. Every sublattice of $e^{-s}\Gamma$ has covolume at least one, by lifting a basis and adjoining it to $L$ in the minimization.

Write $Z_I^\beta$ for the same series with equality at $\beta$. For $0<q\le1/4$ put $z=q/(2(1-q))$. We claim

~~~math
          0\le\ln Z_I(z)-\ln Z_I^\beta(z)
               \le -2m\ln(1-q^{\,e^{2s}/(32\pi\mathrm e)}).          \tag{3}
~~~

The exponent here exceeds three even at $s=9$. The first inequality uses reduction. For the second take independent digits $\xi_i$ with probability $1-q$ of zero and $q/2$ of either sign. Put $C=\Pr(\xi\in\Lambda)$ and $C_\beta=\Pr(\sum\xi_i\beta^i=0)$, which are the two series multiplied by $(1-q)^m$.

Let $p_y=\Pr(\xi\in\Lambda,\ \Pi\xi=y)$ for $y\in\Gamma$. All words in this event have one common value at $\beta$, since their differences belong to the real span of $L$. Every atom of the reading at $\beta$ is at most the zero atom $C_\beta$, by Fourier inversion with nonnegative factors $1-q+q\cos\theta$. On the other hand the [conditional exponential moment estimate](the-projection-bound-for-conditional-intersections.md#a-lattice-of-approximate-constraints), valid for arbitrary steps, gives

~~~math
             p_y\le C\exp\big(-v\|y\|^2/8\big),
                    \qquad v=\ln(1/q).
~~~

Take the geometric mean of these bounds and sum. This yields

~~~math
               \frac C{C_\beta}
                 \le\left(\sum_{y\in\Gamma}
                               e^{-v\|y\|^2/16}\right)^2.
~~~

Apply the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-s}\Gamma$ at squared width $8e^{-2s}/v$. This proves (3). Using both bounds on $p_y$ makes the error decay with the activity even at a fixed threshold.

## Arbitrary gaps between the selected positions

For a character of $\mathbb Z[\beta]$ let $\theta_i$ be its phase at $\beta^i$ and put $F_J(t)=\int\exp(t\sum_{i\in J}\cos\theta_i)$ for Haar probability. For $0\le t\le H$,

~~~math
        \ln Z_I^\beta(t/2)\le \ln F_I(t)
                     \le m\mathcal P(t),\qquad
        \mathcal P(t)=\lim_{w\to\infty}w^{-1}\ln F_{[0,w)}(t).
~~~

The first comparison follows by multiplying $1+t\cos y\le e^{t\cos y}$. For the second, insert the sites from right to left. The log increment is the integral from zero to $t$ of the mean cosine at the new site. By [monotonicity in the other couplings](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), filling in the entire interval to its right can only increase that mean. The increments for consecutive sites increase to $\mathcal P(t)$ by translation invariance and averaging.

Apply [the inverse cube pressure bound (1)](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) with multiplicity one, using $t=\lambda\gamma\le H$. We obtain

~~~math
      \mathcal P(t)
          \ll H e^{-c(H/t)^3}+t^2
          \ll\gamma e^{-c'/\lambda^3}+t^2.
~~~

For the last step use $H/t\ge1/\lambda$ and boundedness of $y\exp(-c y^3/2)$ on the positive axis. Use $q=t/(1+t)$ in (3) to get (1).

In this case of a common lift, one can even replace $(\lambda\gamma)^2$ in (1) by $\lambda^3\gamma^2$. Here are details for the gaps between sites. For $0<t\le H/8$ put $u=2t$ and $`D_0(u)=\int_0^{2\pi}e^{u\cos y}\,dy/(2\pi)`$. Fourier coefficient comparison as in [the one-site normalization](all-orders-decay-of-the-sparse-return-pressure.md#removing-the-diagonal-for-signed-returns) gives $Z_I^\beta(t/2)\le F_I(u)/D_0(u)^m$. Indeed the first Fourier coefficient of the exponential is at least $u/2$, while $D_0(u)\le2$. As above,

~~~math
 \frac1m\ln Z_I^\beta(t/2)
      \le\mathcal P(u)-\ln D_0(u)
      \ll (u^2/H+u^2)\mathcal P'_+(u)
      \ll H e^{-c(H/t)^3}+t^3/H .
~~~

The middle inequality follows by expanding the last normalized increment on a consecutive interval. The first harmonic uses the [endpoint estimate (8)](all-orders-decay-of-the-sparse-return-pressure.md#feedback-from-the-derivative-of-the-pressure) and higher harmonics have total coefficient $O(u^2)$ with cosine means at most the right derivative. Then use $`\mathcal P'_+(u)\le\mathcal P(2u)/u`$. For $H/8<t\le H$ use the trivial bound $t$ on the left. Since $t^3/H\le\lambda^3\gamma^2$ and the error from (3) is $O(mt^3)$, this proves the stronger assertion.

## When all masks already have large support

It remains to treat the case in which every nonempty $J$ has log support larger than $|J|(\ln2)/68$. Then $b(J)\ge c_0|J|$ for an absolute $c_0>0$. Indeed the [binary Sauer inequality](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) bounds the size of the support by $\sum_{k\le b(J)}\binom{|J|}k$. The same proof by taking the first representative of each sum works on any list.

Repeatedly removing a largest dissociated set from the remaining positions partitions $I$ into sets $J_l$, $l\ge0$, with $|J_l|\le m(1-c_0)^l$. At a uniform frequency write $X_l$ for the sum of cosines on $J_l$. For every real $u$,

~~~math
              \mathbb E e^{u X_l}\le e^{|J_l|u^2}.
~~~

For $|u|\le1$ bound each factor by $1+u\cos\theta+u^2$ and use dissociation to kill the nonconstant terms on expansion. For $|u|\ge1$ use the pointwise bound. By Hölder with reciprocal exponents proportional to $\sqrt{|J_l|}$,

~~~math
       \ln Z_I(t/2)\le \ln\mathbb E e^{t\sum_l X_l}
         \le t^2\left(\sum_l\sqrt{|J_l|}\right)^2\ll mt^2
                     \qquad (0\le t\le1).
~~~

This completes (1) in the other case.

## The size of a typical fiber and of the largest one

For each fixed $\epsilon>0$ there is a constant $c_\epsilon>0$ such that the following holds. Choose a uniform $k$-subset $J$ of $I$ for any integer $1\le k\le c_\epsilon m\gamma$. With probability at least $1-e^{-\epsilon k/2}$, simultaneously

~~~math
  \begin{aligned}
    \#\{\text{signed returns on }J\}&\le e^{\epsilon k},
    \\ \max_a\#\{\text{binary words on }J\text{ reading }a\}
                         &\le e^{\epsilon k},
    \\ \#\{\text{binary readings on }J\}&\ge e^{(\ln2-\epsilon)k}.
  \end{aligned}                                                       \tag{4}
~~~

Indeed the probability of containing any specified support of size $l$ is at most $(k/m)^l$. Thus the expected number of signed returns including the zero word is at most $Z_I(k/m)$. Apply (1) with $\lambda=2k/(m\gamma)$ to get $\ln Z_I(k/m)\le\epsilon k/2$ by taking $c_\epsilon$ small enough. Markov's inequality gives the first line. Subtract one fixed word from each word in its fiber to inject that fiber into the signed returns. This gives the second and third lines.

Take $\epsilon<\ln2-H_2(1/3)$ where $H_2(v)=-v\ln v-(1-v)\ln(1-v)$. The last line and the binary Sauer bound imply $b(J)>k/3$, since $\sum_{l\le k/3}\binom kl\le e^{kH_2(1/3)}$ by the binomial theorem. Use $k=\lfloor c_\epsilon m\gamma\rfloor$ when $c_\epsilon m\gamma\ge2$, and $b(I)\ge1$ otherwise. This proves (2). The same random choice works for any predetermined family of fewer than $e^{\epsilon k/2}$ eligible multipliers with a common lower bound on $\gamma$, by the union bound.

A fixed positive proportion in place of the factor $\gamma$ in (2) would give uniform exponential growth by taking the entire interval. That step remains open.

## A smaller loss on random masks

The quantitative gain of (1) over the [earlier bound from dissociation](../../research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md) occurs at small activity. For an absolute $c_1>0$, if

~~~math
                  1\le k\le c_1 m\gamma/\ln^{1/3}(\mathrm e/\gamma),
~~~

a uniform $k$-subset $J$ of $I$ satisfies

~~~math
 \boxed{\displaystyle
       \ln\mathbb E Z_J(1)\le \ln Z_I(k/m)\ll
        \begin{cases}
           k^3/(m^2\gamma) &\text{if some mask has log support per site}
                             \le(\ln2)/68,
           \\ k^2/m &\text{always}.
        \end{cases}}                                                  \tag{5}
~~~

Indeed for $\lambda=2k/(m\gamma)$ this cutoff ensures $e^{-c/\lambda^3}\le\gamma\lambda^3$ by decreasing $c_1$ if necessary. Use the strengthened estimate after (3) in the first case. The earlier random selection bound with dissociated fraction $\delta_x$ gave a log estimate of order $k^2/(m\delta_x)$.

In particular in the first case the probability that **any** two distinct binary words on $J$ have equal sums is at most $\exp(C k^3/(m^2\gamma))-1$, since a collision contributes a nonzero return. Along any sequence of eligible inputs in that case with $m\to\infty$ and $m\gamma^2/\ln(\mathrm e/\gamma)\to\infty$, this tends to zero for $k=o((m^2\gamma)^{1/3})$. The cutoff holds automatically in this range under the displayed growth hypothesis. The whole interval satisfies that growth hypothesis by (2) and its proof. This extends the [one-reading random mask estimate at selected minima](all-orders-decay-of-the-sparse-return-pressure.md#a-random-mask-with-no-collision) to all inputs with a low-count mask, using the local lower scale $\gamma$.
