# Consecutive shifts from an angular cluster of contracting roots

The [covering test for a returning list](the-sum-of-a-returning-list-and-a-set-of-positions.md#the-minimum-over-all-sets-of-shifts) uses an arbitrary set of positions. We give a condition under which **consecutive positions suffice after a fixed power**. It allows an unbounded number of contracting roots and only requires a positive fraction of their log mass in one short arc.

For dispersed mass we prove a different restriction. An integer resultant bounds how much of the projection column can lie on the multiples of one integer. This rules out large periods even for a column with many very small entries.

## The statement for returning lists

Call a nontorsion algebraic unit $\beta$ primitive here if the quotient of any two distinct conjugates has infinite order. Write $d$ for its degree and $H$ for its log Mahler measure. At its contracting conjugates $z$ put

~~~math
       z=e^{-h_z+2\pi\mathrm i t_z},\qquad
              \mu=\sum_{|z|<1}\frac{h_z}{H}\delta_{t_z}.
~~~

This is a probability measure on $\mathbb R/\mathbb Z$ by the unit condition.

Take a sequence of primitive units with $H\to0$. For each take a root $x$ of the minimal polynomial modulo a prime $p$ and a width $m$ with

~~~math
      M=mH\to\infty,\qquad d\ln(3m)=o(M),\qquad (M-\ln p)_+=o(M).
~~~

Use the uniform law on pairs of ordered lists $L,R$ of $j$ positions each in $[0,m)$, with repetitions, conditioned on equal sums of powers of $x$ modulo $p$. Write $I(L)$ for the set of positions occurring on the left and $\Psi_j(B)=m^{-1}\mathbb E|I(L)+B|$, adding modulo $m$. Let $j,b$ be positive integers satisfying

~~~math
                 2j/M\to\theta\in(0,1),\qquad bj/m\to a\in(0,\infty).
~~~

**Theorem.** Suppose for fixed $c,C>0$ each $\mu$ gives mass at least $c$ to some arc of radius $CH$. There is a bounded positive integer $s$, possibly varying with the input, such that

~~~math
 \boxed{\displaystyle
      \Psi_j\big(\{0,s,2s,\ldots,(b-1)s\}\big)
                   \longrightarrow \theta(1-e^{-a/\theta}).}          \tag{1}
~~~

The step bound depends only on $c,C$. The right side is the limiting minimum over all $b$-element sets. If the measures converge weakly and their limit has no nonidentity rational rotational symmetry, we may take $s=1$.

Moreover, on a subsequence there is a **fixed** positive integer $u$ such that the consecutive choice works for the units $\beta^u$. For this assertion apply the width and length assumptions afresh with $H$ replaced by $uH$ and with any eligible reductions of the powered units. Those units have the same degree and are still primitive.

In particular a uniform positive lower bound in the [sparse covering test (8)](the-sum-of-a-returning-list-and-a-set-of-positions.md#testing-only-a-sparse-set-of-lengths) for the single choice $B=[0,b)$ would exclude all such sequences. The remaining primitive case would have

~~~math
             \sup_{t\in\mathbb R/\mathbb Z}\mu([t-CH,t+CH])\to0
                       \qquad\text{for every fixed }C>0 .              \tag{2}
~~~

## Using every short stride

Use the random localized set $A$ from the [proof of the covering theorem](the-sum-of-a-returning-list-and-a-set-of-positions.md#from-conditional-entropy-to-the-size-of-the-sumset). For an integer $k$ let

~~~math
       D(k)=m^{-1}\mathbb E|A\mathbin{\triangle}(A+k)|
~~~

with ordinary integer shifts. This is even, subadditive and at most two. By equations (5)–(6) of that proof, to obtain (1) it suffices to show $D(k)=o(1)$ uniformly over $k\in B$. Indeed the same discrepancies on the cycle can only be smaller, so the proportion of $Y-B$ lying in $A$ differs from $\mathbf1_A(Y)$ by $o(1)$ in mean at a uniform $Y$.

For every positive integer $r$ with $rH\le1$ let $S_r$ consist of the contracting conjugates $z^r$ of $\beta^r$. Put $g_r=rH$ and $a_r=1-e^{-2g_r}$. On the Hardy space of the disk let $\Pi_r$ project onto the span of the evaluation kernels at $S_r$. Write $b_{r,l}$ for the Taylor coefficients of $\Pi_r1$. The [projection identity](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#a-prediction-from-the-previous-digits-of-a-return) gives

~~~math
    \Pi_r1=1-e^{-g_r}B_r,\qquad
    B_r(w)=\prod_{z}\frac{|z^r|}{z^r}\frac{z^r-w}{1-\overline{z^r}w},
    \qquad b_{r,0}=\sum_{l\ge0}|b_{r,l}|^2=a_r,\qquad |b_{r,l}|\le a_r,
~~~

where the product runs over contracting conjugates. We have

~~~math
          \sup_{rH\le1}\frac1{g_r}
                     \sum_{l\ge1}|b_{r,l}|^2 D(rl)=o(1).              \tag{3}
~~~

Indeed the [lower bound on the localized exponential moment](the-sum-of-a-returning-list-and-a-set-of-positions.md#finding-shifts-before-seeing-either-list) gives, with probability tending to one at each fixed $\lambda>1$,

~~~math
     \ln\mathbb E_\xi\exp\left(-\lambda H
            \sum_{i\in A}(1-\Re e^{2\pi\mathrm i \xi x^i/p})\right)
                   \ge -H|A|-o(M)
~~~

for uniform $\xi$, holding $A$ fixed inside the expectation. Compare with the [missing translate bound (5)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#an-explicit-cost-for-missing-translates) simultaneously for all these strides. All preserve degree by primitivity. Taking expectation over $A$ and then sending $\lambda$ to infinity proves (3), since the normalized sum is bounded by $2a_r/g_r\le4$ even on discarded sets.

Write $`\widehat\mu(r)=\int e^{-2\pi\mathrm i rt}\,d\mu(t)`$. Differentiation at zero gives

~~~math
       b_{r,1}=2e^{-2g_r}\sum_z \sinh(rh_z)e^{-2\pi\mathrm i r t_z},
                \qquad b_{r,1}/a_r=\widehat\mu(r)+O(g_r).            \tag{4}
~~~

Here $rh_z\le g_r$, so the error is uniform. Also, on the boundary the squared modulus of $\Pi_r1$ is $2\Re(\Pi_r1)-a_r$. Its first Fourier coefficient gives $b_{r,1}=\sum_{l\ge0}b_{r,l+1}\overline{b_{r,l}}$. Using $D(r)\le D(rl)+D(r(l+1))$, the triangle inequality and Cauchy–Schwarz give

~~~math
    |b_{r,1}|\sqrt{D(r)}
         \le 2\sqrt{a_r}\left(\sum_{l\ge0}|b_{r,l}|^2D(rl)\right)^{1/2}
         =o(a_r).
~~~

In particular for each fixed $\eta>0$, uniformly when $|\widehat\mu(r)|\ge\eta$ and $rH$ is sufficiently small in terms of $\eta$, we have $D(r)=o(1)$.

## A positive density of shifts and a bounded step

Take $R=\lfloor c_1/H\rfloor$ with $c_1>0$ sufficiently small in terms of $c,C$. The Fejér kernel gives

~~~math
 \sum_{|r|\lt R}\left(1-\frac{|r|}{R}\right)|\widehat\mu(r)|^2
       =\iint\frac1R\left|\sum_{v=0}^{R-1}
                   e^{2\pi\mathrm i v(t-t')}\right|^2d\mu(t)d\mu(t')
       \gg c^2 R.
~~~

Indeed on the given arc the difference has magnitude at most $2CH$ modulo one. Take $c_1$ small enough that each exponential on that pair of arcs has real part at least $1/2$. Since $|\widehat\mu|\le1$, there are $\gg_c R$ positive indices below $R$ with $|\widehat\mu(r)|\ge\eta$ for some $\eta\gg c$. Take $c_1$ also small enough for (4). This gives a deterministic set $E\subseteq[1,R]$ with $|E|\gg_c R$ and $\max_{r\in E}D(r)=o(1)$.

Let $w=\max E-\min E$, so $w\gg_c R$. Let $s$ be the gcd of $E-E$. Then $s\le w/(|E|-1)=O_c(1)$. In the subgroup generated by $E-E$ modulo $w$, use all differences as steps. Along any shortest path, the translates of $E$ modulo $w$ by the vertices of even index are pairwise disjoint. An intersection would shorten the path by using a single difference. Each translate has size $|E|-1$, so the diameter is at most $2w/(|E|-1)$.

It follows that for each fixed $K$, every multiple of $s$ in $[0,K/H]$ is a sum of $O_{c,C,K}(1)$ elements of $E-E$. Lift a shortest path to the integers and correct the result with copies of $\pm w\in E-E$. Since $D$ is subadditive, this proves

~~~math
               \sup_{0\le k\le K/H,\ s\mid k}D(k)=o(1).              \tag{5}
~~~

As $bH\to2a/\theta$, this proves (1).

## Obtaining consecutive positions

Suppose $\mu$ converges weakly to $`\mu_*`$, with no nonidentity rational rotational symmetry. The positive indices of nonzero Fourier coefficients of $`\mu_*`$ have gcd one. Otherwise rotation by the reciprocal of a common divisor preserves all coefficients, hence preserves the measure by trigonometric approximation. The same contradiction holds if there are no such indices. Choose finitely many of gcd one. By (3)–(4) their individual discrepancies tend to zero. Bézout's identity gives $D(1)=o(1)$, so (5) now covers all integers up to $K/H$ by correcting the residue with fewer than $s$ unit steps.

For the power assertion pass to a weak limit $`\mu_*`$ and a limiting center for the arcs. The limit has an atom of mass at least $c$ there, by considering each fixed closed neighborhood. Let $m_v$ be the largest atom of the image of $`\mu_*`$ under multiplication by a positive integer $v$ on the circle. Choose a fixed $u$ with $m_u>\tfrac12\sup_v m_v$. If the image under $u$ were invariant under rotation by $1/q$ for $q\ge2$, then $m_{qu}\ge q m_u$, a contradiction. Every nonidentity rational rotation generates such a rotation. The log mass measures for the powered units are exactly the corresponding images under $u$, and the arc radius is at most $C(uH)$. The preceding argument therefore applies.

Finally, given any $0<\tau<1$, take the smallest power of two $b\ge2/(\tau uH)$ for the powered units. Choose reducing primes of arbitrarily large bit length $m$ as in the [realization in the covering test](the-sum-of-a-returning-list-and-a-set-of-positions.md#testing-only-a-sparse-set-of-lengths), so that the prescribed cutoff there includes $b$. Take $j=\lceil m/b\rceil$. On a subsequence $2j/(muH)\to\theta\in[\tau/2,\tau]$ and $bj/m\to1$. The limit in (1) with $s=1$ is at most $\tau$. This proves the claim about the consecutive test and (2).

## An arithmetic restriction on the remaining shifts

The following bounds do not require the arc hypothesis. Use the Blaschke product $B_1$ above and write $P$ for the minimal polynomial. For $H$ sufficiently small put

~~~math
   B_1(w)=\sum_{l\ge0}c_l w^l,\qquad
   \pi(l)=|c_l|^2/a_1\quad(l\ge1),\qquad
   J=d\ln d-\ln|\mathop{\mathrm{disc}}P|+2d .
~~~

Here $\pi$ is a probability distribution since $c_0=e^{-H}$ and the boundary modulus is one. Hadamard on the Vandermonde matrix gives $J\ge d$ for small $H$. From the projection identity, $\pi(l)\le e^{2H}-1\le3H$ and $\sum_l\pi(l)D(l)=o(1)$ by (3).

**Proposition.** For any $q\ge2$ let $f_q=\sum_{q\nmid l}\pi(l)$. For every positive integer $K$ with $\sum_{l\ge K}\pi(l)\ge1/2$,

~~~math
      \boxed{\displaystyle
         f_q\ge\frac{q-1}{4q}\exp\left(-\frac{4(J+2qdH)}{(q-1)Ka_1}\right).}     \tag{6}
~~~

In particular with absolute constants $c_2,C_2>0$,

~~~math
      f_q\ge c_2\exp\left[-C_2\left(\frac{J}{q^2}
                                     +\frac{dH}{q}\right)\right].     \tag{7}
~~~

Indeed if $f_q<1/4$ take $K=\lceil q/(32H)\rceil$. The mass of positive multiples of $q$ below $K$ is at most $3H(K-1)/q\le3/32$, so the tail condition holds.

For example take any sets $E$ of positive lags of $\pi$-mass $1-o(1)$ on which $D$ tends uniformly to zero, as supplied by (3) and Markov's inequality. Then

~~~math
                     \gcd(E)=o(\sqrt J+dH).
~~~

In fact for each fixed $\delta>0$, simultaneously for every $q\ge\delta(\sqrt J+dH)$ there are $\gg_\delta 1/H$ members of $E$ outside the multiples of $q$, by (7) and the atom bound. The [degree bound on log measure](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) gives $\sqrt J=o(dH)$ since $J\le d\ln d+2d$. Thus the gcd is $o(dH)$. If the tail condition holds with $K\gg d/H$, (6) forces the stronger bound $\gcd(E)=o(J/d)$ on any subsequence with $\gcd(E)\ge2$. One may take $E\subseteq[1,w]$ whenever $d/H=o(w)$, since the [winding number identity](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#counting-the-fourier-modes) gives $\sum l\pi(l)\le d/a_1$.

### Summing the disk distance losses over rotations

For $|\zeta|=1$ set

~~~math
          L(\zeta)=-\sum_{z\in S_1}\ln|B_1(\zeta z)| .
~~~

These quantities are nonnegative and finite at all nonidentity roots of unity by primitivity. We show

~~~math
               \sum_{\zeta^q=1,\ \zeta\ne1} L(\zeta)
                                   \le J+2qdH .                        \tag{8}
~~~

Write $\alpha_i$ for all conjugates and $x_i$ for their images in the closed disk, replacing $\alpha_i$ by $1/\overline{\alpha_i}$ when $|\alpha_i|>1$. For each pair,

~~~math
    |\alpha_i-\zeta\alpha_j|
      \le \max(1,|\alpha_i|)\max(1,|\alpha_j|)
                                   |1-\zeta\overline{x_i} x_j|.
~~~

This follows by squaring, using $|1-\bar u v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)$ in the disk. **Retain the exact ratio** of left to right on the contracting pairs. The product of these ratios is precisely $e^{-L(\zeta)}$.

As in the [rotated self-resultant argument](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#the-arithmetic-inequalities), the product of $\alpha_i-\zeta\alpha_j$ over $i\ne j$ and all nonidentity $`q`$th roots is a nonzero rational algebraic integer, by Galois invariance. The product over $i=j$ has modulus $q^d$. Therefore

~~~math
  d\ln q+\sum_{\zeta^q=1,\ \zeta\ne1}L(\zeta)
       \le 2(q-1)dH+\sum_{\zeta^q=1,\ \zeta\ne1}
                             \sum_{i,j}\ln |1-\zeta\overline{x_i}x_j|.
~~~

Take $\sigma=e^{-1/(qd)}$. For $|y|\le1$ we have $|1-\sigma y|^2\ge\sigma|1-y|^2$. Replacing the arguments $y=\zeta\overline{x_i}x_j$ by $\sigma y$ thus costs at most $(q-1)d/(2q)$ in this upper bound. Expand the logarithms. Since the sum of $\zeta^n$ over the indicated roots is $q\mathbf1_{q\mid n}-1$, the resulting sum of logarithms is at most

~~~math
      \sum_{n\ge1}\frac{\sigma^n}{n}\left|\sum_i x_i^n\right|^2
                 =-\sum_{i,j}\ln|1-\sigma\overline{x_i}x_j| .
~~~

The diagonal terms contribute at most $d\ln(2qd)$. For $i\ne j$ use the same radial inequality and the disk comparison at $\zeta=1$ to bound their sum by

~~~math
          -\ln|\mathop{\mathrm{disc}}P|+2(d-1)H+(d-1)/(2q).
~~~

Subtraction of $d\ln q$ proves (8).

### Detecting the loss with the first projected coordinates

Let $`\mathcal K=\mathop{\mathrm{ran}}\Pi_1=H^2\ominus B_1H^2`$, using $H^2$ here for the Hardy space. Compress multiplication by $B_1(\zeta w)$ to $\mathcal K$ and call the contraction $U_\zeta$. Its adjoint has the evaluation kernels at $S_1$ as an eigenbasis, since multiplication followed by projection preserves the evaluations. These kernels are independent by polynomial interpolation. Consequently

~~~math
                         |\det U_\zeta|=e^{-L(\zeta)} .
~~~

Set $v_k=\Pi_1 w^k$ and $`T=\sum_{0\le k<K}v_kv_k^*`$. Then $0\le T\le I$ by compression of the coordinate projection. Since $B_1w^j$, $j\ge0$, form an orthonormal basis of $B_1H^2$,

~~~math
      t=\mathop{\mathrm{tr}}T=\sum_{k\lt K}\sum_{l>k}|c_l|^2
                  =\sum_l\min(l,K)|c_l|^2\ge Ka_1/2 .
~~~

Multiplication by any bounded analytic function preserves $B_1H^2$. Therefore

~~~math
       U_\zeta v_k
       =\Pi_1\big[(B_1(\zeta w)-B_1(w))w^k\big],
       \qquad
       \mathop{\mathrm{tr}}(T U_\zeta^*U_\zeta)
                    \le K\sum_l |c_l|^2 |1-\zeta^l|^2.
~~~

In an orthonormal eigenbasis of $`U_\zeta^*U_\zeta`$ its eigenvalues lie in $(0,1]$ for the nonidentity roots being used, while the diagonal entries of $T$ lie in $[0,1]$ and sum to $t$. Apply the arithmetic-geometric mean inequality with those entries as weights. The weighted sum of negative log eigenvalues is at most the unweighted sum $2L(\zeta)$, whence

~~~math
        \sum_l |c_l|^2 |1-\zeta^l|^2
               \ge \frac{t}{K}e^{-2L(\zeta)/t}
               \ge \frac{a_1}2 e^{-4L(\zeta)/(Ka_1)} .
~~~

Averaging over the $q-1$ nonidentity roots gives $2qa_1 f_q/(q-1)$ on the left. Jensen and (8) now give (6).

### Which rotations could still prevent consecutive shifts

Put

~~~math
     F(t)=\sum_{l\ge1}\pi(l)|1-e^{2\pi\mathrm i lt}|^2,\qquad
     d\sigma_A(t)=\frac1m\mathbb E\left|\sum_{k\in A}e^{2\pi\mathrm i kt}\right|^2dt .
~~~

Here $dt$ denotes probability measure on the circle. Parseval gives $`\int F\,d\sigma_A=\sum_l\pi(l)D(l)=o(1)`$. Hence essentially all the spectral mass of the sets lies on $`\{F\le\epsilon\}`$ for some $\epsilon\to0$ chosen sufficiently slowly. The pointwise estimate above and (8) imply, simultaneously for all $q\ge2$ and $0<\epsilon<1/2$,

~~~math
 \boxed{\displaystyle
    \#\{1\le v\lt q:F(v/q)\le\epsilon\}
      \le \frac{4(J+2qdH)}{Ka_1\ln(1/(2\epsilon))}.}                 \tag{9}
~~~

In particular if $K\gg d/H$ and $q\gg J/d$, at most $o(q)$ nonidentity rotations of denominator dividing $q$ can have $F\le\epsilon$ as $\epsilon\to0$. This condition does not require that an entire grid of rotations should have small discrepancy.

For comparison, if $`\inf_{\|t\|\ge\delta H}F(t)`$ is bounded below for every fixed $\delta>0$, then $D(k)=o(1)$ uniformly through $k\le C'/H$ for every fixed $C'$. Indeed $D(k)=\int |1-e^{2\pi\mathrm i kt}|^2d\sigma_A(t)$. Outside $`\|t\|<\delta H`$ the mass tends to zero, while inside the integrand is at most $(2\pi C'\delta)^2$. Send $\delta$ to zero. This suffices for (1) with $s=1$ also in the dispersed case. The bound (9) still allows exceptional rotations, so this last criterion remains open in general.
