# Amplifying matching and guessing a hidden position

Repeated independent walks turn upper bounds with an additive error into bounds proportional to the number of draws, even for one draw. This gives a lower bound for each early entropy increment by ranking the possible first indices in order of likelihood.

## Bounds

Write $`\mu_m`$ for the law of the sum of $m$ independent uniform draws from $1,x,\ldots,x^{n-1}$ in a field. Positions are hidden and repetitions allowed. Write $`V_m`$ for its entropy in **nats**, $`\tau_y`$ for translation by $y$ and

~~~math
  b_m=\sup_{y\ne0}\mathcal O(\mu_m,\tau_y\mu_m),
        \qquad \mathcal O(P,Q)=\sum_z\min(P(z),Q(z)).
~~~

At an $n$-bit prime with $x$ of order at least $n$, use the [ordinary walk crossing](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds) $`K=\min\{j\ge1: V_j\le j\ln2\}`$ and put $`L_K=\ln(en/K)`$. Then for every $m\ge1$,

~~~math
       \boxed{\displaystyle b_m\le 8192\,m L_K/K.}                  \tag{1}
~~~

For the next bound take either the same prime setting with the [local cutoff](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) $\gamma$ or a nontorsion algebraic unit $x$ with $\gamma=\ln M(x)$. Take $`0<\sigma\le\gamma`$, $\sigma\to0$ and $M=n\sigma\to\infty$, and put $L=\ln(1/\sigma)$. Then uniformly in **all** positive integers $m$,

~~~math
        \boxed{\displaystyle
                      b_m\le (1+o(1))\,m L/M.}                      \tag{2}
~~~

For instance, on long reductions with $`S=\log_2|\Sigma|\sim M/\ln2`$ as in the [two-list question](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#the-overlap-estimate), $m=\lceil S^2/n\rceil$ gives

~~~math
            b_m\le (1+o(1))\,\frac{S}{n\ln2}\ln(n/S).
~~~

Here the reductions can be taken at $n\sigma^2\to\infty$ with $\sigma$ the log Mahler measure of the unit. Apply (2) at the unit and use the norm comparison for differences of walk readings. Specifically, if two nonzero displacements coincide upon reduction then their difference has norm at most $e^{n\sigma}(4m)^d$ when nonzero, below the prime for $d\ln(6n)=o(M)$. Thus even the supremum over translations transfers.

## Amplifying a small overlap

If $P$ is a law on an additive group and $`0\le a\le\min(1/2,\mathcal O(P,\tau_y P))`$, then

~~~math
        \mathcal O(P^{*r},\tau_y P^{*r})
                      \ge r a (1-2a)^{r-1} \qquad(r\ge1).            \tag{3}
~~~

Take a measure $U\le P$ of mass $a$ with $`\tau_y U\le P`$. Use the common part of $P$ and $`\tau_{-y} P`$, scaled down as needed. Put $`N=(P-U-\tau_y U)_+`$, of mass at least $1-2a$. Both $N+U$ and $`N+\tau_y U`$ are bounded by $P$. In the expansion of $`(N+U)^{*r}`$ keep the terms using exactly one $U$. In the second expansion use exactly one $`\tau_y U`$. These two submeasures of $`P^{*r}`$ are translates, proving (3).

To prove (2), use the [uniform bound (3)](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#the-uniform-bound). For $j=O(M)$ it gives

~~~math
       b_j\le V_j/M+o(1),\qquad
       V_j\le j\ln(e(n+j)/j) .
~~~

The second inequality counts unordered samples. We may assume $M/L\to\infty$. Indeed, where the degree bound used in that proof applies we can replace $\sigma$ by $\max(\sigma,1/\ln^4(2n))$, which only strengthens (2). For a unit with degree greater than $n$ use $`b_m\le m/n`$ directly by the uniqueness of count differences.

Pass to a subsequence where $m L/M$ has a limit. A limit greater than or equal to one gives (2) trivially, and a limit in $(0,1)$ uses the two inequalities just displayed. If the limit is zero take any small fixed $\epsilon>0$, and put $r=\lfloor\epsilon M/(mL)\rfloor$. Then $r\to\infty$ and $`b_{rm}\le\epsilon+o(1)`$. Test (3) with $`a=\min(b_m,1/(4r))`$. If $a=1/(4r)$, the lower bound tends to $e^{-1/2}/4$, impossible for small enough $\epsilon$. Hence $`a=b_m`$ and

~~~math
         r b_m(1-2r b_m)\le b_{rm}\le\epsilon+o(1).
~~~

Since $`r b_m<1/4`$, this first gives $`r b_m\le 2\epsilon+o(1)`$ and then $`r b_m\le\epsilon+O(\epsilon^2)+o(1)`$. Divide by $r m L/M\sim\epsilon$ and send $\epsilon$ to zero. This proves (2).

The same argument has a stronger consequence whenever $`b_{\lfloor c M/L\rfloor}=o(1)`$ for a fixed $c>0$. Take $r=\lfloor\lfloor c M/L\rfloor/m\rfloor$ for $m\le\lfloor c M/L\rfloor$. Then $rm\ge\lfloor c M/L\rfloor/2$ and $`b_{rm}=o(1)`$ by monotonicity. Formula (3) gives $`r b_m=o(1)`$, so $`b_m=o(mL/M)`$ uniformly through that whole range.

## A total variation comparison for a rare bit

Here is a version of the [convolution inequality for one coin](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md#a-convolution-inequality-for-a-rare-bit) with explicit constants. For two laws $P,Q$ on a finite abelian group, use subscript $y$ for translation and $`d=\|P_y-P\|_{\rm TV}`$. For $`0<t\le1/2`$ let $`I_t(P)`$ be the increase in entropy on adding an independent Bernoulli $t$ bit times $y$ to noise of law $P$. Then

~~~math
          I_t(P*Q)\le d\big((1+\ln2)t+I_t(Q)\big).                  \tag{4}
~~~

For any law $A$ define $`E_A(z)=\sum_a(A_y(a)-zA(a))_+`$. The entropy increase $`I_t(A)`$ is the divergence $`\sum_a A(a)f(A_y(a)/A(a))`$ for

~~~math
 f(u)=tu\ln u-(1-t+tu)\ln(1-t+tu),\qquad
 f''(u)=\frac{t(1-t)}{u(1-t+tu)} .
~~~

Use continuous perspective values at zero probabilities. On $0\le u\le1$ use $f(u)\le f(0)(1-u)\le t(1-u)$ by convexity. The contribution from $u>1$ is exactly $`\int_1^\infty f''(z)E_A(z)\,dz`$ by integration from $f(1)=f'(1)=0$.

Take $`A=P*Q`$. Then $`E_A(1)\le d`$ by contraction of total variation. For $z\ge2$ write $`D=(P_y-P)_+`$ and let $`D_0=\tau_{-y}D\le P`$. Since $D$ has mass $d$,

~~~math
    A_y-zA\le D*Q-(z-1)P*Q
        \le D_0*(Q_y-(z-1)Q),\qquad
    E_A(z)\le d E_Q(z-1).
~~~

On $1\le z\le2$ bound $`E_A(z)`$ by $d$ and $f''(z)$ by $t/z$. On the remaining interval use $f''(z)\le f''(z-1)$. The resulting upper bounds on the integral are $dt\ln2$ and $`d I_t(Q)`$, proving (4).

## Testing the crossing with nearly invariant noise

Take a nonzero $y$ attaining $`b_m=b>0`$. Use independent Poisson counts of mean $m/n$ at each of the $2n$ sites $x^i$, $`0\le i<2n`$, and denote the sum law by $P$. By the [translated windows estimate (5)](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#placing-many-translated-windows-in-a-single-sum), for each $`0\le i<n`$ the overlap at $v=x^i y$ is at least $b/2$. Put $s=\lceil200/b\rceil$. We have, simultaneously for these $v$,

~~~math
                   \|P^{*s}-\tau_v P^{*s}\|_{\rm TV}\le1/10.       \tag{5}
~~~

Indeed, take $U$ as in (3) of mass $b/2$ at $v$. Since $`(U+\tau_v U)/2\le P`$, a sample from $P$ can with probability $b/2$ be drawn as a sample from the normalized $U$ plus a fair bit times $v$, using the residual law otherwise. In $s$ copies the number $J$ of such bits is binomial with parameters $s,b/2$. Conditional on this count the total variation distance to a translate by $v$ is at most that of a $\mathrm{Bin}(J,1/2)$ variable on the integers to its unit translate. This is its largest atom by unimodality, at most $1/\sqrt{J+1}$. For even $J=2k$ this bound follows by induction on $k$ using the ratio $(2k+1)/(2k+2)$, and for odd $J$ by comparison with the next even count, which has the same peak. Jensen and integration of the generating function give

~~~math
     \mathbb E(1+J)^{-1/2}\le\sqrt{\mathbb E(1+J)^{-1}}
                  \le \sqrt{2/((s+1)b)}\le1/10 .
~~~

Let $Q$ be the sum law with independent Poisson counts of mean $K/n$ on the $n$ sites $x^iy$. If $T$ has Poisson law of mean $K$, then $`\mathsf H(Q)\ge\mathbb E V_T`$. By concavity and monotonicity $`V_T\ge V_K\min(1,T/K)`$. Since $`V_K>(K-1)\ln2`$, for $K\ge25$,

~~~math
    \mathsf H(Q)\ge (K-1)(\ln2)(1-1/\sqrt K)\ge K/2 .
~~~

Insert the Poisson counts one bit at a time by first taking independent binomial approximations with the same means. Compare the total increase on adding them to noise of law $`P^{*s}`$ with their sum entropy alone. Equations (4) and (5) give, after telescoping the $`I_t`$ terms without noise and taking the binomial limit on the finite group,

~~~math
 \mathsf H(Q)\le \mathsf H(P^{*s}*Q)
           \le \mathsf H(P^{*s})+\tfrac1{10}\big((1+\ln2)K+\mathsf H(Q)\big).
~~~

In particular $`\mathsf H(P^{*s})>K/4`$. But this law uses $2n$ Poisson counts of mean $sm/n$, so comparing their entropies with geometric laws gives

~~~math
                K/4 < 2sm\ln(e(1+n/(sm))) .
~~~

It follows that $`sm>K/(40 L_K)`$. Indeed the right side increases with $sm$, and at $`K/(40 L_K)`$ is at most $K(1+\ln41)/20$ since $`L_K\ge1`$ and $`\ln(41 L_K)\le L_K\ln41`$. Using $s\le201/b$ proves (1). The bound is trivial for $`K<25`$.

## Guessing the first draw

After observing the sum of $m+1$ draws, rank the $n$ possible first indices by decreasing posterior probability, using any fixed tie rule and numbering the ranks starting at one. Let $R$ be the rank of the true first index. Then

~~~math
    \boxed{\begin{aligned}
        \mathbb E R
          &=1+\frac1n\sum_{0\le i\lt j\lt n}
                  \mathcal O(\tau_{x^i}\mu_m,\tau_{x^j}\mu_m),
        \\ V_{m+1}-V_m &\ge\ln n-\ln(e\,\mathbb E R).
    \end{aligned}}                                                  \tag{6}
~~~

Indeed at any given output the expected rank is one plus the sum, over unordered pairs of indices, of the smaller posterior probability in the pair. Averaging proves the identity. The entropy increment equals the information about the first index. Its remaining entropy given the sum is the conditional entropy of $R$, at most $`\ln(e\,\mathbb E R)`$ by comparison with a geometric law on positive integers of the same mean.

For distinct powers, $`\mathbb E R\le1+(n-1)b_m/2`$. In particular at every prime input as in (1),

~~~math
      V_{m+1}-V_m \ \ge\ \ln\frac{K}{m L_K}-O(1)
                                   \qquad (m\ge1).                  \tag{7}
~~~

Under the hypotheses of (2), uniformly for $m\ge1$,

~~~math
       V_{m+1}-V_m\ \ge\ \ln\frac{2M}{e\,m L}-o(1).                 \tag{8}
~~~

Here $n m L/M=m L/\sigma\to\infty$, so the one in the bound for the rank is absorbed into the relative error. For example if $m\sim n\sigma^{1+a}$ with fixed $a>0$, (8) yields $`V_m\ge(a-o(1))m L`$. This is at least a fraction $a/(1+a)-o(1)$ of the log count of unordered samples. The same fraction holds without replacement by the [coupling estimate (6)](the-transition-on-every-sparse-set-of-available-positions.md#from-independent-flags-to-the-two-fixed-counts), whose argument applies to any additive group.

At $m\sim c M/L$ for fixed $c>0$, (8) by itself supplies at most a constant lower bound on one increment. However, if $`b_{\lfloor c M/L\rfloor}=o(1)`$, the strengthening following (3) adds a term tending to infinity on the right of (8), uniformly up to $\lfloor c M/L\rfloor$. Recovering a fixed fraction of $L$ in one increment there would require a stronger argument. None of these estimates supplies the uniform positive matching fraction in the two-list question.

## One early increment at the matching length

At all sufficiently large prime inputs take $`S=\log_2|\Sigma|`$, $m=\lceil S^2/n\rceil$ and $A=\ln(n/S)$. With no assumption on a lifting polynomial,

~~~math
 \boxed{\displaystyle
     A-2\ln(1+A)-O(1)
      \ \le\ V_{m+1}-V_m\ \le\ 2A+\ln2 .}                           \tag{9}
~~~

Indeed the [ordinary walk support bound (1)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds) gives $`S\ll K L_K`$. Hence $`L_K\ll1+A`$ by taking logs and absorbing $`\ln L_K`$. The [all-prime lower bound (2)](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $S^2/n\to\infty$. Substitute in (7). For the upper bound the [multiplicity information identity (1)](an-exact-information-benchmark-for-the-abel-polynomial.md#the-coefficient-bound) gives an upper bound $\ln(n/(m+1))+\ln(1+m/n)$ by Jensen. Use $S^2/n\le m\le n$.

Thus the information revealed about **one draw** at the matching length diverges along every sequence with $S/n\to0$, and a fixed upper bound would prove uniform exponential growth. On the long reductions used after (2), the lower bound in (9) improves to $A-\ln(1+A)-O(1)$ by (8) or the rank identity directly.
