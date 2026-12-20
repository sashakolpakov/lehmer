# Counting and covering masks with small subset sums

At a fixed size well above the log growth scale, we obtain the sharp exponent for the number of masks with small ordinary support. The same answer holds with the negative log of the largest atom, which can be much smaller for an individual distribution. The proof records a short subset of each such mask. That subset determines a set containing the whole mask.

## A covering bound at every prime

Let $P$ be an odd prime, $n=\lceil\log_2 P\rceil$ and $x$ of multiplicative order at least $n$. Start inside any prescribed set $I$ of $m$ of the positions $0,\ldots,n-1$. Use independent binary digits with a common fixed bias $0<t<1$. Define

~~~math
  S_J=\sum_{i\in J}B_i x^i,\quad
  L(J)=-\ln\max_y\Pr(S_J=y),\quad
  Y(J)=\#\mathrm{supp}(S_J).
~~~

Choose $\sigma\to0$ positive and at most the [local cutoff](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle), the minimum of $1/100$ and the log measures of all nontorsion units of degree at most $n/20$ reducing to $x$. One may always take a sufficiently small absolute multiple of $(\ln\ln n/\ln n)^3$ for large $n$. Write $D=m\sigma$.

**Theorem.** For any $s>0$ and $0<\epsilon<1$, every $J\subseteq I$ with $L(J)\le sD$ has a subset $F\subseteq J$ determining a set $U(F)$ with

~~~math
  \boxed{\displaystyle
    J\subseteq U(F)\subseteq I,\qquad
    |F|\le\frac{sD}{t(1-t)\epsilon},\qquad
    |U(F)|\le\frac{s m}{1-\epsilon-o(1)}.}                            \tag{1}
~~~

The last bound is for positive denominator, and the error is uniform. In particular (1) holds whenever $\ln Y(J)\le sD$. The set $U(F)$ uses the input and $\epsilon$, with no need to know $s$ or the other members of $J$.

Here and below the only analytic input is that for uniform $\xi\in\mathbb F_P$, $c_i=\cos(2\pi\xi x^i/P)$ and every $V\subseteq I$,

~~~math
       \ln\mathbb E_\xi\exp\left(\sigma\sum_{i\in V}c_i\right)
                          \le o(1)\,\sigma |V| .                      \tag{2}
~~~

This is the [uniform critical estimate for arbitrary masks](the-collision-rate-on-a-random-set-of-powers.md#a-one-sided-theorem-at-every-prime). It holds also when $\sigma |V|$ stays small, by the same argument before taking spectral tails.

## Constructing the set

Write $a=t(1-t)$, $w_i=1-a(1-c_i)$ and $Z(F)=\mathbb E_\xi\prod_{i\in F}w_i$. The absolute characteristic factor at site $i$ is $\sqrt{1-2a(1-c_i)}\le w_i$, so by Fourier inversion and $w_i\le1$,

~~~math
                 e^{-L(J)}\le Z(J)\le Z(F)\qquad(F\subseteq J).
~~~

Let $\mu_F$ be the frequency law weighted by $\prod_{i\in F}w_i$ and normalized. Put $b_i=\mathbb E_{\mu_F}c_i$. The relative entropy $K$ of this law against uniform satisfies

~~~math
      K=\sum_{i\in F}\mathbb E_{\mu_F}\ln w_i-\ln Z(F)
                                                     \le -\ln Z(F).
~~~

Start at $F=\varnothing$. While there is $i\in J\setminus F$ with $b_i<1-\epsilon$, insert the first such $i$, recomputing the means after each insertion. The ratio $`Z(F\cup\{i\})/Z(F)`$ is less than $1-a\epsilon$, so each step costs at least $a\epsilon$ in negative log. This proves the size bound on $F$. At termination return

~~~math
                 U(F)=F\cup\{i\in I:b_i\ge1-\epsilon\}.
~~~

For its size, comparison to the exponential tilt in (2) gives $K\ge\sigma\sum_{i\in U(F)} b_i-o(1)\sigma|U(F)|$. The recorded sites themselves have a cost. Combining both terms in the entropy identity yields

~~~math
 \begin{aligned}
      sD\ge-\ln Z(F)
        &\ge \sigma\sum_{i\in U(F)}b_i
             +a\sum_{i\in F}(1-b_i)-o(1)\sigma|U(F)|
        \\ &\ge (1-\epsilon-o(1))\sigma |U(F)| ,
 \end{aligned}
~~~

since $\sigma\le a$ eventually. This proves (1). In fact the same proof bounds the loss $-\ln Z(F)$ below by $(1-\epsilon-o(1))\sigma |U(F)|$ for **every** $F$.


## The number at a fixed size

Write $\mathcal N_k(s)$ for the number of $k$-subsets of $I$ with $L(J)\le sD$. Write $\mathcal H(v)=-v\ln v-(1-v)\ln(1-v)$ with the continuous endpoint values. For fixed $0<s<1$, $k/D\to\infty$ and $k/m\to\theta<s$, we have

~~~math
       \boxed{\displaystyle
         \mathcal N_k(s)\le\binom{\lfloor sm\rfloor}{k}\exp(o(k)).}   \tag{3}
~~~

We take $k\to\infty$. In particular for $\theta=0$ the fraction is at most $\exp(k\ln s+o(k))$. For $0<\theta<s$ the log fraction divided by $m$ is at most $s\mathcal H(\theta/s)-\mathcal H(\theta)+o(1)$.

For the proof put $l=\lfloor sD/(a\epsilon)\rfloor$ and let $B$ be the upper bound on $|U(F)|$ in (1) rounded down and capped at $m$. If $k>B$ there are no masks. For $k\le B$ counting the recorded subsets and their extensions gives

~~~math
     \mathcal N_k(s)\le\sum_{0\le j\le\min(k,l)}
                   \binom mj\binom{B-j}{k-j}.                         \tag{4}
~~~

The ratio of the right hand side to $\binom Bk$ is at most $\sum_{j\le\min(k,l)}\binom mj(k/B)^j$. Choose $\epsilon\to0$ sufficiently slowly that $l=o(k)$. Then $B/m\to s$, and the log of the last sum is $o(k)$ by $\binom mj\le(\mathrm e m/j)^j$. Since $k/m$ stays strictly below $s$, replacing $B$ by $\lfloor sm\rfloor$ changes the log by $o(k)$, proving (3).

For the entire family use $\epsilon=\sqrt{\sigma}$. There are only $\exp(o(m))$ possible recorded sets, and each gives a set of size at most $(s+o(1))m$. Thus for $m\to\infty$,

~~~math
          \#\{J\subseteq I:L(J)\le sD\}
                       \le \exp((s\ln2+o(1))m).                      \tag{5}
~~~

At $k/m\to s$ this gives the sharper count $\exp(o(m))$ at that size by counting only sets missing $o(m)$ sites from their containing set. For $k/m\to\theta>s$ the family is eventually empty.

## Equality in the original prime under failure of uniform growth

At the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) take $I=[0,n)$ and $M=\ln Y(I)$, $h=M/n$. We may use $\sigma=h$ and $D=M$ in (1)–(5). Indeed the [lift](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) has log measure $H\sim h$ and degree $d$ with $d\ln n=o(M)$. Every signed return on $I$ lifts since the log norm of a nonzero signed sum is at most $nH+d\ln n=o(n)$. By the [comparison for arbitrary gaps](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) at $\min(h,H)$ and the [full pressure law](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), the log signed series at activity $h/2$ is $o(h|V|)$ on every subset $V$. Here increasing the parameter from $\min(h,H)$ to $h$ costs at most $O(|V||h-H|)$ in the log integral by the pointwise ratio of $1+t c_i$ factors. Replacing the product by the exponential costs $O(|V|h^2)$ more, proving (2).

In this case equality holds on the stated exponential scales in (3) and (5), even with the stronger test $\ln Y(J)\le sM$. For every fixed $0<v<s$, the first $\lfloor vn\rfloor$ positions have log support at most $vM+o(M)$ by the embedding bound. All their subsets pass the stronger test eventually. Use these subsets in the lower bound and then let $v\uparrow s$. Equivalently the same sharp formulas hold with any statistic between $L(J)$ and $\ln Y(J)$, including Shannon entropy and negative log collision probability.

The [fixed moment calculation](higher-collision-moments-on-one-random-mask.md#how-rare-are-masks-with-many-collisions) concerns $k$ comparable to $M$. Here $k/M$ can diverge arbitrarily slowly. The count shows what fails in trying to discard the cost of recording $F$ at $k\asymp M$. The bound on its size in (1) then need not be small compared to $k$.


## Positions of the exceptional masks

Continue at the selected near-minima. Fix $0\le\theta<s<1$ and take $k/n\to\theta$ with $k/M\to\infty$. Choose $J$ uniformly among the $k$-subsets passing any one of the tests in the preceding section at level $sM$. Let $R\ge1$ be an integer with $RM/k\to0$, so also $Rh\to0$. Then for every fixed number of offsets, the frequencies of **all binary patterns** in $J$ are balanced across residue classes modulo every $v\le R$, even when restricted to an interval.

Precisely, extend membership in $J$ by zero outside $[0,n)$. Let $B$ be the set of $i$ in any interval inside $[0,n)$ where the membership bits at $i+t_1,\ldots,i+t_l$ equal a prescribed pattern. The offsets may be arbitrary integers. For fixed $l$ we have, in probability,

~~~math
     \boxed{\displaystyle
        \max_{B,\,1\le v\le R}
         \frac1k\sum_{b=0}^{v-1}\left|\#(B\cap(b+v\mathbb Z))
                                                   -\frac{|B|}{v}\right|
                           \longrightarrow0}                         \tag{6}
~~~

We first bound the positive discrepancy on the containing sets.

### A submodular cost

Use $\epsilon=\sqrt{M/(kR)}$ in (1), so $M/(k\epsilon)\to0$ and $R\epsilon\to0$. On arbitrary sets of integer exponents put

~~~math
    W(A)=-\ln\mathbb E_\xi
                  \exp\left(-RH\sum_{i\in A}(1-c_i)\right).
~~~

This cost is increasing, invariant under translation, and submodular. Indeed the mixed derivatives of the log integral with respect to nonnegative cosine couplings are covariances of cosines, nonnegative by the [two-copy calculation](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), valid here since doubling is bijective in the odd prime field. Integrating proves the diminishing increments for $W$.

For $U=U(F)$ constructed above, comparison with the trial probability $\mu_F$ gives

~~~math
     W(U)\le K+RH\sum_{i\in U}(1-b_i)
               \le sM+RH\epsilon n=sM+o(M).
~~~

The contribution on $F$ was absorbed using $K+a\sum_{i\in F}(1-b_i)\le sM$ and $RH\le a$.

For all $A$ in any fixed multiple of the original width we have

~~~math
       W(A)\ge(1-o(1))vH\,|A\cap(b+v\mathbb Z)|\qquad(1\le v\le R).
                                                                         \tag{7}
~~~

Indeed restrict to that class and reduce the parameter to $vH$. The [power selection](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride) gives $\ln M(\beta^v)=vH$. Every signed return within this progression lifts by the same norm estimate with a fixed multiple of the width, after translating to start at the first site. Thus the comparison proving (2) applies at parameter $vH$ to this progression, uniformly as $RH\to0$. In particular $W(A)\ge h|A|-o(M)$ for every such $A$. Intervals attain this up to $o(M)$ since the integral for $W$ dominates the collision integral for fair bits, by $(1+\cos y)/2\le\exp(-(1-\cos y)/2)$, and the embedding bound applies.

Call a set tight here if $W(A)=h|A|+o(M)$. Any bounded number of unions and intersections of tight sets remain tight. Indeed the sum of the costs for an intersection and a union is bounded above by submodularity and below by (7) at $v=1$, and cardinality is additive in this identity. For every tight $A$ in the original interval,

~~~math
                  v|A\cap(b+v\mathbb Z)|\le |A|+o(n)                 \tag{8}
~~~

uniformly. We give the precise consequence for both signs of the discrepancy next.

### Passing from the cover to a uniform exceptional mask

For a set $B$ write $\Delta_v(B)$ for the sum of absolute values in (6). It equals twice the maximum over unions of residue classes of the absolute count discrepancy from the uniform shares, since the discrepancies sum to zero. For a tight $A$ inside $[0,n)$, summing the positive errors in (8) gives $\Delta_v(A)=o(n)$ uniformly. The same follows for any pattern of a bounded number of translates of $A$ intersected with an interval. Indeed expand the absent bits by inclusion-exclusion. Each term is an intersection of the interval with translates of $A$ and is tight by submodularity. Offsets outside $(-n,n)$ are constant tests and may be discarded.

Now $|F|\le l_0=sM/(a\epsilon)=o(k)$. For every fixed $\delta>0$, the number of passing masks recorded with $|U(F)|<(s-\delta)n$ is exponentially negligible on scale $k$. To see this, take $\delta<s-\theta$ and use (4) with $B=\lfloor(s-\delta)n\rfloor$. Its ratio to $\binom{\lfloor sn\rfloor}k$ is at most $\exp(-c_\delta k+o(k))$ by the product formula for binomial coefficients. The family itself has size $\binom{\lfloor sn\rfloor}k\exp(o(k))$ by sharpness of (3). Thus by a diagonal choice we need consider only sets $F$ with $|U(F)|=sn+o(n)$ uniformly. Each such $U(F)$ is tight by its cost bound.

Fix such an $F$ and choose a uniform $k$-subset of $U(F)$ containing $F$. For the moment impose no further test. Compare to a uniform $k$-subset of $U(F)$ by inserting the missing members of $F$ and removing the same number of uniformly chosen nonmembers of $F$ from the sample. This gives the required law by symmetry and changes each pattern count by at most $2l|F|=o(k)$.

For the sample without forced sites, consider first a pattern requiring only presence at $j$ distinct offsets. The mean count in each residue class is the corresponding count for $U(F)$ times $`(k)_j/(|U(F)|)_j`$, with falling factorials. For $j\ge1$ the multiplier is $O(k/n)$, so the sum of absolute discrepancies for the mean counts is $o(k)$. For the term with no requirements the interval has total discrepancy at most $v=o(k)$. Inclusion-exclusion again handles every pattern.

Finally fix the offsets, interval, pattern, modulus and union of residue classes. The count in the union minus its uniform share of the total count changes by at most $4l$ when one sampled site is exchanged. Expose the $k$ sites one at a time. The conditional means for two possibilities at a step differ by at most $4l$ by coupling the completions by transposition. The bounded differences inequality for this martingale gives a tail at distance $\eta k$ of at most $2\exp(-c_l\eta^2 k)$ for fixed $\eta>0$. There are at most $O_l(n^{l+2} R 2^R)=\exp(o(k))$ choices, since $\ln n=o(M)$ and $R=o(k)$. Thus violations of (6) at any fixed tolerance have exponentially small fraction among these extensions of each $F$.

Summing over $F$ preserves this exponential saving because (4) bounds the **total number of extensions**, counting multiplicity, by $\binom{\lfloor sn\rfloor}k\exp(o(k))$. Division by the passing family size proves (6). This is a statement about balance across residues. It does not assert independence at the different offsets or specify the common pattern frequencies.

## One generating function and its coefficients

There is also a direct route from a generating function to (3). It gives a finite inequality and a test for uniform growth. Use any statistic $T(J)$ between $L(J)$ and $\ln Y(J)$. For $z>0$, $r\ge1$ and $b=1-t(1-t)$ put

~~~math
 \begin{aligned}
    G(z,r)&=\sum_{J\subseteq I}z^{|J|}e^{-r T(J)},
    \\ \tau&=\left(\frac{1+z}{1+zb^r}\right)^{1/r}-1,\qquad
    \Psi_I(u)=\ln\mathbb E_\xi\exp\left(u\sum_{i\in I} c_i\right).
 \end{aligned}
~~~

The following finite bound uses only the prime field.

~~~math
       \boxed{\displaystyle
           \ln G(z,r)\le m\ln(1+zb^r)+r\Psi_I(\tau).}                 \tag{9}
~~~

Indeed use $e^{-T(J)}\le Z(J)$ from the cover construction. The insertion ratios of $Z$ lie in $[b,1]$ since the product defining it has nonnegative Fourier coefficients. Apply the [two-point inequality (3)](higher-collision-moments-on-one-random-mask.md#a-finite-inequality-on-the-boolean-cube) with Bernoulli parameter $z/(1+z)$. The resulting average of $Z$ before taking the $r$-th power is

~~~math
       \mathbb E_\xi\prod_{i\in I}(d+(1-d)c_i),\qquad
                   d=\left(\frac{1+zb^r}{1+z}\right)^{1/r}.
~~~

Factor out $d$ at each site and use $1+\tau c_i\le e^{\tau c_i}$ to obtain (9).

Take $w=\ln(1+z)$ with $w/\sigma\to\infty$, allowing $z$ to depend on the input. Then

~~~math
                    0\le\ln G(z,w/\sigma)=o(mw).                    \tag{10}
~~~

Indeed $\tau\le e^\sigma-1=\sigma+O(\sigma^2)$, so (2), monotonicity of $\Psi_I$ on the positive axis by convexity and zero initial derivative, and its Lipschitz constant $m$ give $\Psi_I(\tau)=o(m\sigma)$. Also $zb^{w/\sigma}/w\le e^w b^{w/\sigma}=o(1)$. The empty mask gives the lower bound.

At the selected inputs with $\sigma=h$, $m=n$ and $w/h\to\infty$, the entire limiting transform follows. For each fixed $c>0$,

~~~math
         \boxed{\displaystyle
              \frac{\ln G(z,cw/h)}{nw}\longrightarrow(1-c)_+.}      \tag{11}
~~~

The lower bounds are the empty term and the sum with $T(J)$ replaced by $M$. The latter is valid since $T(J)\le\ln Y(J)\le M$. For $c\ge1$ use monotonicity in the second argument. For $0<c<1$ use log convexity between zero and $w/h$, since $G(z,0)=e^{nw}$.

For the Tauberian direction take $T=L$. By positivity, (10) implies

~~~math
             \ln\mathcal N_k(s)\le s m\ln(1+z)-k\ln z+o(mw)
~~~

whenever the count is positive. Take $z=k/(sm-k)$. Here $w/\sigma\to\infty$ precisely in the growing ratio range of (3), with $s$ fixed and $k/m$ bounded away from $s$. Also $mw=O(k)$. The main term is $sm\mathcal H(k/(sm))$, which differs from the log binomial in (3) by $O(\ln(2k))$ by Stirling's formula. This recovers the upper bound. A lower bound on one coefficient does not follow just from positivity. The interval construction above supplies it. The covering proof gives the extra location information used in (6).

## A single finite sum for the uniform question

At every eligible input set $I=[0,n)$, $M=\ln Y(I)$ and $h=M/n$, without assuming $h\to0$. Uniform exponential growth is equivalent to the existence of an absolute $\delta>0$ such that at every sufficiently large eligible input

~~~math
        \boxed{\displaystyle
          \sum_{J\subseteq I} 2^{-n\ln Y(J)/\ln Y(I)}
                                             \ge e^{\delta n}.}     \tag{12}
~~~

In one direction $h\ge h_0>0$ and $Y(J)\le2^{|J|}$ give the lower bound $(1+\exp(-(\ln2)^2/h_0))^n$. In the other direction, failure gives the selected sequence, on which (10) with $z=1$, $\sigma=h$ and $T=\ln Y$ makes the log of the left side $o(n)$. Equivalently one may use $T=L$ or any of the intermediate statistics in the numerator with the same denominator. In terms of independent fair bits and integral powers of their collision probability, one may replace the left side by

~~~math
       \sum_{J\subseteq I} C(J)^{\lceil n\ln2/\ln Y(I)\rceil}.
~~~

Indeed $C(J)\ge2^{-|J|}$ and the rounded power is bounded under uniform growth, while rounding up only decreases the sum on the selected sequence. This version counts simultaneous collisions of several pairs on one common set of positions, with probabilities taken conditional on the set. Proving the exponential lower bound in (12) remains open.
