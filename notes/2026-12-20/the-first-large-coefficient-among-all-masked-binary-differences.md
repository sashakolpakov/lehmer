# The first large coefficient among all masked binary differences

## A test with ordinary subsets

Let $p$ have $n$ bits and $x$ have order at least $n$ in the multiplicative group modulo the prime $p$. Use $w\le n$ positions. For **every** set $I\subseteq[0,w)$ and residue $y$ form the polynomial with nonnegative integer coefficients

~~~math
      D_I(y,z)=\sum_{\substack{A,B\subseteq I
                    \\ \sum_{i\in A}x^i-\sum_{i\in B}x^i=y}}
                                     z^{|A\triangle B|}.
~~~

The pairs are ordered. Write $\tau_w$ for the least $z\in[0,1]$ where some mask and some $y\ne0$ satisfy

~~~math
                           2D_I(y,z)\ge D_I(0,z).                     \tag{1}
~~~

This first value exists for $w\ge1$ by continuity and the singleton test at $z=1$. It is positive. Let $r_w$ be the largest number of positions with distinct binary sums and $s_w$ the log number of distinct binary sums on all $w$ sites divided by $w$.

**Theorem.** There are absolute constants $c,C>0$ such that at all inputs

~~~math
                    c\,r_w/w\le\tau_w\le C s_w.                       \tag{2}
~~~

At $w=n$ a uniform positive lower bound for $\tau_n$ is equivalent to uniform exponential binary growth. For any fixed $0<\delta<1$ the following sharper conclusions hold.

* At $w\to\infty$ with $w^2\le n$, if $\tau_w\to0$ there is a nontorsion algebraic unit reducing to the **same** $x$ of degree $d<w$ and log measure $H$ satisfying

~~~math
                        H\le(1+o(1))\tau_w .                          \tag{3}
~~~

  In particular $\tau_w\gg(\ln\ln w/\ln w)^3$ for these short prefixes without further assumptions.
* If uniform exponential growth fails, there are inputs with $s_n\to0$ on which

~~~math
 \boxed{\begin{aligned}
      \sup_{\substack{I\subseteq[0,n),\ y\ne0\\0\le z\le(1-\delta)s_n}}
                   \frac{D_I(y,z)}{D_I(0,z)} &\longrightarrow0,
      \\ \frac1n\sum_{i\lt n}
       \frac{D_{[0,n)}(x^i,(1+\delta)s_n)}
            {D_{[0,n)}(0,(1+\delta)s_n)} &\longrightarrow1 .
 \end{aligned}}                                                       \tag{4}
~~~

  Thus $\tau_n/s_n\to1$. The lower side allows arbitrary deletions even after the prime, multiplier and target have been chosen. The upper side holds even after arbitrary deletion of $o(n)$ sites, averaging over the retained powers.

The early estimate in (4) also holds with separate activities $0\le z_i\le(1-\delta)s_n$ at the different sites, weighting a pair by $\prod_{i\in A\triangle B} z_i$. No monotonicity of individual polynomial ratios in $z$ is assumed.

## Comparing all signed differences to one positive exponential

Dividing $D_I(y,z)$ by $2^{|I|}$ gives the sum over $`\{0,1,-1\}`$ words with weight $(z/2)$ per nonzero entry and reading $y$. With separate site weights the Fourier transform is

~~~math
                        \prod_{i\lt w}(1+z_i\cos\theta_{x^i}),
~~~

where $\theta_a=2\pi a t/p$ at frequency $t$, and $z_i=0$ off the mask. In particular all the ratios lie in $[0,1]$ and are cosine means under the normalized product density. All the integral arguments also hold for sums at an algebraic unit $\alpha$, with the character torus of $\mathbb Z[\alpha]$ and angles in radians. In that setting the target can be any nonzero element of this ring.

For $0<z<1$ put

~~~math
       q=\frac z{1+\sqrt{1-z^2}},\qquad
       a(z)=-2\ln(1-q)=z+O(z^2)\qquad(z\downarrow0).
~~~

The log of $1+z\cos\theta$ has nonconstant part

~~~math
                       2\sum_{l\ge1}\frac{(-1)^{l-1}q^l}{l}
                                                      \cos(l\theta)
~~~

by factoring as $|1+q e^{\mathrm i\theta}|^2/(1+q^2)$. Replace these coefficients at **every** site by $2q^l/l$, including all deleted sites. This can only increase each target cosine mean, even starting from separate weights at most $z$.

To prove it, let the smaller and larger lists of cosine couplings be $K_h$ and $J_h$, respectively, with $J_h\ge|K_h|$. Give two independent characters the larger and smaller densities, in that order. Represent the two reference Haar characters as $u-v,u+v$ for independent Haar $u,v$ before applying the densities. This is valid since doubling is onto. With angles understood at frequency $h$, the joint exponent is a sum of

~~~math
           (J_h+K_h)\cos u_h\cos v_h+
                            (J_h-K_h)\sin u_h\sin v_h .
~~~

The difference of target cosines is $2\sin u_y\sin v_y$. Expanding the exponentials gives a nonnegative sum of squares after integration. The summability of the coefficients allows passage from finite lists. This step is needed because the original logarithms have negative even harmonics.

Write $P_M(t)$ for the logarithm of the Haar integral of $\exp(t\sum_{i<M}\cos\theta_{x^i})$, replacing $x$ by $\alpha$ in the algebraic setting. The [longer interval estimate (2)](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#one-coefficient-from-a-longer-interval) now gives for every $v>0$,

~~~math
          \frac{D_I(y,z)}{D_I(0,z)}
                         \le\frac{P_{3w}(a(z)+v)}{2wv}.              \tag{5}
~~~

Indeed enlarge to $3w$ positions with the positive couplings. Each of the first $2w$ translates of the target has mean at least the original ratio by inclusion of its translated window. Insert weight $v$ on the $3w$ translates of the target and bound the derivative of the log integral at zero by the forward secant. Jensen bounds the new log integral by $P_{3w}(a(z)+v)$ since all nonzero multipliers preserve Haar averages. In the prime case omit constant harmonics divisible by $p$. In the algebraic case multiplication by any nonzero target on the ring is injective, so its dual is a surjective torus endomorphism. The original log integral is nonnegative by Jensen after omitting constants. This proves (5) including the case of different weights.

## The finite two-sided bound

By translating a set of $r_w$ positions with distinct binary sums, the [dissociated set estimate](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) gives $P_{3w}(t)\ll w^2t^2/r_w$ at every $t\ge0$. That proof uses only distinctness on the selected positions and applies with $w$ in place of $n$. Taking $v=a(z)$ for $0<z\le1/2$ in (5) gives the lower bound in (2).

For the opposite inequality use the full set of $w$ sites. Normalize the Fourier product by $(1+z)^w$, so it is the characteristic function of the difference of two independent binary words with independent digits of bias $\beta$ satisfying $2\beta(1-\beta)=z/(1+z)$. The return probability is at least $e^{-ws_w}$ by Cauchy–Schwarz on the possible readings of one word.

Let $\nu$ be the normalized product density on the characters. The negative log return is at least

~~~math
 \mathbb E_\nu\sum_{i\lt w}-\ln\frac{1+z\cos\theta_{x^i}}{1+z}
             \ge\frac z{1+z}\sum_{i\lt w}
              \left(1-\frac{D_{[0,w)}(x^i,z)}{D_{[0,w)}(0,z)}\right).
~~~

The first inequality drops the nonnegative relative entropy of $\nu$ to the uniform law. For $z=4s_w\le1$ the average deficit is at most $1/2$, proving (1) for some target. For $4s_w>1$ use $\tau_w\le1$. This proves (2) with $C=4$. The [shattering argument](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) supplies $r_n\gg n$ under uniform exponential growth. Thus (2) proves the asserted equivalence.

## A small first value on a short prefix

Suppose $w\to\infty$, $n\ge w^2$, and $\tau_w\to0$. Since $r_w=o(w)$ by (2), there is a binary collision. Trim the associated signed polynomial and take an irreducible factor vanishing at $x$. The [unit lifting argument](matching-a-random-binary-sum-to-its-translate-by-the-next-power.md#disjoint-masks) gives a nontorsion unit $\alpha$ of degree $d<w$ and log measure $H\le\ln(w+1)$. All equalities between signed readings on the first $w$ positions agree at $x$ and at $\alpha$, since a nonzero difference at $\alpha$ has log absolute norm at most $d\ln(2w)+wH<\ln p$ for large $w$. Thus any target attaining (1) determines one nonzero algebraic reading, with the entire numerator and denominator preserved.

We first check that $H\to0$. By the [binary atom bound (4)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) at the unit, $s_w\ge\Phi_{\pi^2/2}(H)$. If $H$ stayed bounded below on a subsequence, so would $s_w$, hence also $r_w/w$ by shattering. This contradicts (2).

By the [full limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), in the algebraic setting

~~~math
                        P_{3w}(H)=o(wH).
~~~

This holds even at a moving width by supermultiplicativity at each unit. If $\tau_w\le(1-\delta)H$, take $z=\tau_w$, $v=\delta H/2$ in (5). Then $a(z)+v\le H$ eventually. Since $P_{3w}$ is nondecreasing, the ratio in (1) would be $o(1)$. This proves (3) for arbitrary fixed $\delta$. The unconditional lower estimate follows from the [degree bound](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed), since any violating sequence would have $\tau_w\to0$.

## All masks at the original bit length

Use the input sequence in the [sharp transition (1)](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). On that sequence $s_n/H\to1$, $H\to0$, and $P_{3n}(H)=o(nH)$ at the prime itself. The same argument with $v=\delta H/2$ proves the first part of (4).

For the second part put $z=(1+\delta)s_n$ and $\lambda=z/(1+z)$. On the full word let

~~~math
     G(\lambda)=-\ln\mathbb E\prod_{i\lt n}
                         (1-\lambda(1-\cos\theta_{x^i})).
~~~

The corresponding normalized product law $\nu$ satisfies $G(\lambda)\le ns_n$ by the biased binary collision argument. Put $U=\sum_{i<n}(1-\cos\theta_{x^i})$. Then

~~~math
       G(\lambda)\ge\lambda\mathbb E_\nu U+
                           \mathcal D(\nu\Vert{\rm unif})
                     \ge (\lambda-H)\mathbb E_\nu U+nH-P_n(H).
~~~

For the last inequality compare $\nu$ by relative entropy with the probability proportional to $e^{-HU}$. By the same pressure estimate $P_n(H)=o(nH)$ and $\lambda-H\sim\delta H$. Hence $\mathbb E_\nu U=o(n)$, exactly the second assertion of (4).

For any $I$ with $|I|=n-o(n)$, use the masked product instead. The binary support on $I$ is contained in the full support, so the same upper estimate $ns_n$ holds. Write $U_I$ for the sum restricted to $I$. The log mean of $\exp(H\sum_{i\in I}\cos\theta_{x^i})$ is bounded by $P_n(H)$ by the nonnegative Fourier series, adding the other sites whose exponential factors have constant coefficients at least one. Thus

~~~math
                 (\lambda-H)\mathbb E_{\nu_I}U_I
                      \le ns_n-|I|H+P_n(H)=o(nH).
~~~

This proves the asserted robustness without a union bound.

## A single integer weight

It is equivalent to ask for **one** positive integer $k$ such that for every sufficiently large eligible input the integer pair counts

~~~math
        B_k(y)=\sum_{\substack{A,B\subseteq[0,n)
                    \\ \sum_{i\in A}x^i-\sum_{i\in B}x^i=y}}
                                    k^{n-|A\triangle B|}
~~~

satisfy $2\sum_{i<n} B_k(x^i)\le n B_k(0)$. Indeed $B_k(y)=k^n D_{[0,n)}(y,1/k)$. Under uniform growth use the first inequality of (2) and shattering to choose $1/k$ strictly below every late $\tau_n$. Conversely the biased collision bound in the proof of (2) then gives $s_n\ge1/(2(k+1))$. This version never needs to choose a mask or search a continuous interval.

All tests here concern actual subset pairs. None of the estimates establishes a fixed positive lower bound on the first value in (1).
