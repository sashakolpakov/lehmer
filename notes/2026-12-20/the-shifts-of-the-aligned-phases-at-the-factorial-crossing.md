# The shifts of the aligned phases at the factorial crossing

At a fixed fraction $\theta$ of the first factorial crossing, the [single phase law](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization) gives an atom of mass $\theta$ and a uniform remainder. We show that **the same sites carry the atom on many shifted copies of the word**. At suitable shifts the remaining tuples have product Haar law. This gives tests on returning lists that involve distinct prescribed positions.

## A finite consequence for equal sums

At an $n$-bit prime $p$ take $x$ of multiplicative order at least $n$ and the half width $m=\lfloor n/2\rfloor$. Let $I_1,\ldots,I_j$ and $J_1,\ldots,J_j$ be independent uniform indices in $[0,m)$. Write $M_j$ for the probability of the event

~~~math
                   \mathcal R_j=\left\{\sum_{a=1}^j x^{I_a}
                                      =\sum_{a=1}^j x^{J_a}\pmod p\right\},
       \qquad q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\}.
~~~

Retain the inputs with $M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2}$, as in the [coefficient test (17)–(20)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-sharp-abelian-bound-and-its-converse).

**Theorem.** On every retained sequence with $m\to\infty$ and $q/m\to0$, take $j/q\to\theta$ for fixed $0<\theta<1$. There are deterministic sets of positive integers

~~~math
         D\subseteq[1,\lfloor m^{2/3}\rfloor],
                    \qquad |D|q/m\longrightarrow\infty
~~~

such that uniformly over $h\in D$,

~~~math
 \boxed{\begin{aligned}
         m\,\Pr(I_2-I_1=h\mid\mathcal R_j)&\longrightarrow 1/\theta,

         \\ m\,\Pr(J_1-I_1=h\mid\mathcal R_j)&\longrightarrow 1/\theta .
 \end{aligned}}                                                       \tag{1}
~~~

The offsets are ordinary integer differences. In the second line the zero offset has the different limit $1/\theta^2$ by cancellation. For each fixed $k\ge2$ we also have

~~~math
     m^{k-1}\Pr\big(I_a=I_1+(a-1)h\ (2\le a\le k)
                       \mid\mathcal R_j\big)\longrightarrow\theta^{1-k} . \tag{2}
~~~

The same statement holds if any of these $k$ positions, including the first, are prescribed on the other side instead. Use distinct slots on each side.

## The modular window and the joint law

For the proof use an arbitrary width $N$, a nontorsion algebraic unit $\beta$ of degree $d$ and log Mahler measure $H$, and a root $x$ of its minimal polynomial modulo a prime $p$. Assume

~~~math
      H\to0,\qquad M=NH\to\infty,\qquad
             d\ln(3N)=o(M),\qquad (M-\ln p)_+=o(M).
~~~

Write $z_i=e^{2\pi\mathrm i\xi x^i/p}$ and $V=N^{-1}\sum_{0\le i<N}z_i$. Use either of two laws for $\xi$.

* Condition the uniform law on $|V|\ge\theta$.
* Use the law $\nu_j$ with density $|V|^{2j}/M_j$ relative to uniform, where $M_j=\mathbb E_{\rm unif}|V|^{2j}$ at this width and $2j/M\to\theta$.

Here $0<\theta<1$ is fixed. Put $\omega=V/|V|$ when $V\ne0$, choosing one otherwise. Take **any** cutoff $L$ satisfying $d/H=o(L)$ and $L=o(N)$.

There is a deterministic set $D\subseteq[1,L]$ with $H|D|\to\infty$ such that for every fixed $k\ge2$, uniformly over $h\in D$, in probability,

~~~math
   \boxed{\displaystyle
     \frac1N\sum_{i=0}^{N-1}
         \delta_{(\bar\omega z_i,\bar\omega z_{i+h},\ldots,
                                      \bar\omega z_{i+(k-1)h})}
          \ \longrightarrow
       \ \theta\delta_{(1,\ldots,1)}+(1-\theta)\,\mathrm{Haar}_{(\mathbb S^1)^k}.}
                                                                         \tag{3}
~~~

Here uniformity means that for each fixed continuous test function and each $\epsilon>0$, the probability of discrepancy greater than $\epsilon$ tends uniformly to zero over $h\in D$. In particular the random fraction of exceptional lags tends to zero in probability. Terms past the right endpoint are defined by the same powers. Omitting them costs $o(1)$.

We also give a comparison for joint laws at different offsets, retaining the exact modular relations. The argument begins with a bound on the probability of alignment on a prescribed set of sites.

## An explicit cost for missing translates

The [earlier shift estimate (2)](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md) concerns tight masks at selected inputs where signed returns lift. We give a direct estimate by truncated Gaussians, allowing prescribed rotations, windows up to the field size in the sense above, and strides that can grow with the input.

Fix $C>0$ and use any positive integer $r$ with $rH\le C$ and $\mathbb Q(\beta^r)=\mathbb Q(\beta)$. Stride one always qualifies eventually. Write $g=rH=\ln M(\beta^r)$, using $M(\cdot)$ here for Mahler measure. Let $\Pi$ be orthogonal projection in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of the sequences $(z^l)_{l\ge0}$ at the contracting conjugates of $\beta^r$. Put $b_l=(\Pi e_0)_l$. For $A\subseteq[0,N)$ set

~~~math
      \Delta_r(A)=\sum_{l\ge1} b_l^2\, |A\mathbin{\triangle}(A+rl)| .
~~~

The differences are taken on $\mathbb Z$. We use the [projection identities](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#a-prediction-from-the-previous-digits-of-a-return)

~~~math
         b_0=a=1-e^{-2g},\qquad
         \sum_{l\ge0} b_l^2=a,\qquad |b_l|\le a,\qquad
         \sum_{l\ge1}l b_l^2\le d .                                  \tag{4}
~~~

The last inequality follows by [integrating the derivative of the Blaschke product](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#counting-the-fourier-modes).

For any fixed sufficiently large $\lambda$ and any fixed unit complex numbers $\omega_i$, uniformly over $r,A,\omega_i$,

~~~math
 \boxed{\begin{aligned}
     \ln\mathbb E_{\rm unif}\exp\left(
          -\lambda H\sum_{i\in A}(1-\Re(\overline{\omega_i}z_i))\right)
       &\le -H|A|-\frac{\Delta_r(A)}{4r}
                        +\epsilon_C(\lambda)M+o(M),
       \\ &\hspace{1em}\epsilon_C(\lambda)\longrightarrow0
                                   \quad(\lambda\to\infty).
 \end{aligned}}                                                       \tag{5}
~~~

In particular whenever the missing translates have cost at least $\delta rM$, the exponential probability bound for alignment on $A$ gains a fixed fraction of $M$ beyond $H|A|$.

### One residue class

First restrict to the sites $i$ of $A$ in one residue class modulo $r$ and replace the tilt $\lambda H$ by $\lambda g$. Write $A'$ for these sites and $s$ for their residue in $[0,r)$. The phases come from the powers of $x^r$ at positions $(i-s)/r$ by multiplying the frequency by $x^s$. Expanding the exponential and taking absolute values of its Fourier coefficients removes the rotations. The resulting expression is the return probability modulo $p$ of independent differences of Poisson digits of means $\lambda g/2$ at these positions.

The return probability is at most $\exp(o(M))$ times the native return probability at $\beta^r$, plus $e^{-4M}$. Indeed the native characteristic function is nonnegative, so its zero atom is maximal. The total number of Poisson steps has mean at most $\lambda g\lceil N/r\rceil\le 2\lambda M$. Discard more than $K M$ steps, with $K$ a sufficiently large constant depending on $\lambda$, at cost at most $e^{-4M}$ by the exponential Markov inequality. At each embedding with image $z$ of $\beta^r$ the remaining readings have modulus at most $KM\max(1,|z|)^{\lceil N/r\rceil}$. By [ideal counting (6)](the-multiplicities-of-binary-sums-at-every-renyi-order.md#from-the-largest-atom-to-a-bound-at-every-embedding), at most

~~~math
      5^d\max(1,(KM)^d e^{g\lceil N/r\rceil}/p)=\exp(o(M))
~~~

such readings reduce to zero. The evaluation homomorphism on $\mathbb Z[\beta^r]$ is the restriction of the given one. This proves the comparison.

### How the omitted sites increase the next charge

Use the power basis of $\beta^r$ with columns $v_l$ at the powers. Process the selected columns in decreasing order of the exponent. At the step for $i\in A'$ let $p_i$ be the squared norm of the projection of the new coordinate vector onto the row space of the matrix of columns used so far, including that step. For a rank increase $p_i=1$. Otherwise, if $R_i$ is the log volume increment on the old span, $p_i=1-e^{-2R_i}$ by the determinant lemma. Use $R_i=\infty$ at a rank increase.

Put

~~~math
        \delta_i=\sum_{l\ge1:\ i+rl\notin A} b_l^2 .
~~~

The row space contains the restriction of $(b_l)$ to the lags $l\ge0$ with $i+rl\in A$. Indeed on these columns each geometric sequence at a contracting conjugate occurs by applying its embedding and removing its nonzero power at the starting site. This also gives the real and imaginary parts. The restricted vector has squared norm $a-\delta_i$ and value $a$ at the new site. Consequently

~~~math
         p_i\ge\frac{a^2}{a-\delta_i}\ge a+\delta_i,\qquad
                    R_i\ge g+\delta_i/2 .
~~~

The native Fourier integral is at most its truncated Gaussian counterpart with parameter $8\lambda g$ since $`1-\cos(2\pi t)\ge8\|t\|^2`$ for distance to the nearest integer. By the [one-column comparison (1) and (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) this step costs at least

~~~math
            \Phi_{8\lambda g}(R_i)
                \ge \Phi_{8\lambda g}(g+\delta_i/2)
                \ge g+\delta_i/2-\epsilon_C(\lambda)g .
~~~

Indeed $g+\delta_i/2\le 2g$ by (4), so the truncation parameter $8\lambda g/(\exp(2g+\delta_i)-1)$ is at least $c_C\lambda$. The error bound there gives $\epsilon_C(\lambda)\ll_C\sqrt\lambda e^{-c'_C\lambda}$. The sum of $g+\delta_i/2$ over this class is at most $2g\lceil N/r\rceil\le2M+O_C(1)$, so the additive tail in the modular comparison is absorbed. Finally apply Hölder with exponent $r$ over all $r$ residue classes. Summing the missing weights over $i\in A$ gives $\Delta_r(A)/2$. This proves (5).

## A common set of aligned sites

Under either frequency law, after passing to a further subsequence of any subsequence there is a deterministic list of $\exp(o(M))$ subsets of $[0,N)$ from which one can choose $A=A(\xi)$ so that, in probability,

~~~math
           |A|=\theta N+o(N),\qquad
                     \sum_{i\in A}|z_i-\omega|^2=o(N).                \tag{6}
~~~

We detail the transfer from the [subset sampling argument (5)–(9)](the-phases-at-a-fraction-of-the-factorial-crossing.md#sampling-a-subset-from-a-large-frequency). By [the tail and moment formulas (2), (10)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing), both laws have $|V|\to\theta$ in probability. Restrict to a sufficiently slowly shrinking window about $\theta$ of probability $1-o(1)$. On this window the normalized law has density at most $\exp(\theta M+o(M))$ relative to uniform. For the second law this uses

~~~math
              2j\ln(\theta+o(1))-\ln M_j=\theta M+o(M).
~~~

Replace $\omega$ by the nearest of $N$ equally spaced directions and use its rotated real parts in sampling. In the proof of (5) of that argument one needs only the density upper bound and the lower bound $\theta-o(1)$ on the mean real part. For the varying direction bound the uniform average of the nonnegative product by summing over all $N$ directions, costing $\ln N=o(M)$. The rest of the entropy calculation through (9) applies unchanged since the seed is independent and sampling is conditionally independent given the frequency. The expected list size is $\exp(o(M))$, and the probability that the list contains no suitable member tends to zero for a sufficiently slow tolerance in (6). By Markov's inequality applied to both quantities one can fix a seed with list size at most twice its expectation and with failure probability tending to zero. Choose the first suitable member if one exists. Restoring the original direction and the discarded frequencies preserves (6).

For the selected $A$ we now have, uniformly over all strides in (5),

~~~math
                  \max_r \frac{\Delta_r(A)}{rM}
                                     \longrightarrow0
                                        \quad\text{in probability}.   \tag{7}
~~~

Indeed for any fixed $\delta>0$ choose $\lambda$ so that $\epsilon_C(\lambda)<\delta/16$. On the event in (6) with a fixed candidate set and a given rounded direction, the exponential in (5) is at least $\exp(-o(M))$. If $\Delta_r(A)\ge\delta rM$, its uniform probability is thus at most $\exp(-(\theta+\delta/8)M)$ eventually. The union over the list, the directions and the at most $C/H$ strides costs $\exp(o(M))$. The density bound proves (7).

### Filters supported on shifts preserving the set

For each fixed $B>0$ and each deterministic $\eta_N\to0$, consider multipliers

~~~math
     l=\sum_{j=1}^k c_j x^{t_j},\qquad k\le B,\quad |c_j|\le B,\quad
      c_j\in\mathbb Z,\quad 0\le t_j\le N,\quad
      |A\mathbin{\triangle}(A+t_j)|\le\eta_N N .
~~~

For this random family we have

~~~math
 \max_{l\not\equiv0\bmod p}
          \left|\sum_{i\notin A,\ 0\le i\lt N} z_i^l\right|
                                      =o_{\Pr}(N).                    \tag{8}
~~~

Use zero for an empty maximum. The coefficient bound is on ordinary integers before reduction. Put $s=\sum_j c_j$. On $A$, for all but $O_B(\eta_N N)$ sites, all the shifted indices belong to $A$. By the product inequality for unit complex numbers, Cauchy–Schwarz and (6),

~~~math
        \sum_{i\in A} z_i^l=\omega^s |A|+o_{\Pr}(N)
~~~

simultaneously for these filters. Now use the critical moment estimate with the same multiplier $l$ on both parts, testing

~~~math
               \Re\left(\bar\omega^s\sum_{i\in A}z_i^l+
                         b\sum_{i\notin A}z_i^l\right),
              \qquad b\in\{1,-1,\mathrm i,-\mathrm i\}.
~~~

In this test the direction can again be rounded. For any fixed positive excess over $\theta N$ by a constant fraction of $N$, the exponential Markov bound beats the density cost by a fixed fraction of $M$. The number of possible multipliers is polynomial in $N$ at fixed $B$, and the candidate sets and directions together cost $\exp(o(M))$. This proves (8) with the indicated shift requirements.

In other words, on any fixed number of such offsets $t_j$, the empirical tuple $`(z_{i+t_j})_j`$ is asymptotic to the mixture of the all-$`\omega`$ point with weight $\theta$ and the **uniform modular law** of $`(\exp(2\pi\mathrm i y x^{t_j}/p))_j`$ with weight $1-\theta$, with $y$ uniform modulo $p$. Indeed for a character with $l\ne0$ the second measure has zero coefficient, and (8) gives the result. When $l=0$ the product equals one identically. Its average on $A$ is also $\omega^s+o_{\Pr}(1)$, so $\omega^s=1+o_{\Pr}(1)$ in this case since $|A|/N\to\theta>0$. This proves the comparison even in the presence of exact modular relations. All statements here are uniform for each fixed character, hence also for each fixed continuous function by trigonometric approximation.

## Producing many offsets

Use stride one in (7), with $a=1-e^{-2H}$, and the probability distribution $\nu(l)=b_l^2/a$ for $l\ge0$. By (4) its largest atom is at most $a$ and its first moment is at most $d/a$. Since the shift discrepancy divided by $N$ is bounded by two, (7) implies

~~~math
           \sum_{l\ge0}\nu(l)\,
             \mathbb E\frac{|A\mathbin{\triangle}(A+l)|}{N}=o(1).
~~~

Consequently there is a deterministic set $D_0$ of positive lags of mass $1-o(1)$ with $\max D_0=o(L)$ and

~~~math
             \sup_{l\in D_0}\mathbb E
                     \frac{|A\mathbin{\triangle}(A+l)|}{N}=o(1).
~~~

Use Markov's inequality twice, recalling $d/H=o(L)$ and $\nu(0)=a=o(1)$. By Cauchy–Schwarz,

~~~math
       |D_0|\ge \frac{1-o(1)}{\sum_{l\ge1}\nu(l)^2}
                    \ge \frac{1-o(1)}{a}.
~~~

For each fixed integer $b\ge1$, the sumset $bD_0$ of $b$ copies has at least $b(|D_0|-1)+1$ elements by the elementary integer sumset inequality. The last two bounds on the maximum lag and the expected discrepancy still hold on $bD_0$, by the triangle inequality on translates of the zero-extended indicator. Thus we may take $b$ tending to infinity sufficiently slowly to obtain a set $D_1\subseteq[1,L]$ with $H|D_1|\to\infty$ and uniformly vanishing expected discrepancies. The same is true for every fixed multiple of its lags.

We can now apply the filter comparison to every tuple $0,h,\ldots,(k-1)h$ with $h\in D_1$ for fixed $k$, with error tending to zero in probability uniformly over the choice of $h$. Indeed choose $\eta_N$ tending to zero sufficiently slowly and use Markov's inequality on the expected discrepancies above.

To ensure product Haar limits take $D=D_1$. By the [relative norm argument (11)](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows), the minimum degree of $\beta^h$ over **all** positive $h$ tends to infinity. Hence for each fixed nonzero integer polynomial $Q$, eventually $Q(\beta^h)\ne0$ throughout $1\le h\le L$. Uniformly there,

~~~math
       \ln|\mathop{\mathrm{Norm}}_{\mathbb Q(\beta)/\mathbb Q} Q(\beta^h)|
                 \le d\ln\|Q\|_1+hH\deg Q=o(M)<\ln p .
~~~

Thus $Q(x^h)\ne0$. Each fixed nontrivial character on any fixed progression now has nonzero multiplier for every $h\in D$ eventually. Thus the uniform modular measures in the preceding comparison tend to product Haar, by testing these characters. Rotating each coordinate by $\bar\omega$ multiplies each tested coefficient by a number of modulus one and sends the common atom to one. This proves (3).

In fact the construction gives $|D|\sum_{l\ge1}\nu(l)^2\to\infty$. In terms of the [normalized fourth moment](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement) $\mathcal R=H\sum_{l\ge1}(b_l/a)^4$, the sum of squares here is $a^2\mathcal R/H$. Thus the number of offsets grows faster than $1/(H\mathcal R)$ even when the fourth moment tends to zero.

For precision about subsequences, these conclusions pass back to the original sequence by a diagonal choice. For every fixed $K$ ask for $|D|\sum_{l\ge1}\nu(l)^2\ge K$ and, for the first $K$ nontrivial characters in an enumeration over all finite progression lengths, require that the probability of an error greater than $1/K$ be below $1/K$ for each $h\in D$. If some fixed test failed infinitely often, the subsequence just constructed from those failures would contradict it. Let $K$ tend to infinity sufficiently slowly.

When the only contracting conjugate is real, we can take **all** $1\le h\le C_1/H$ in the phase law for each fixed $C_1$. Indeed $b_l=a z^l$ with $|z|=e^{-H}$. The weighted estimate (7) gives an average discrepancy $o_{\Pr}(N)$ over $1\le l\le (2C_1+2)/H$. Each $h\le C_1/H$ is a difference of $\gg_{C_1}1/H$ such lags, so the triangle inequality gives the discrepancy bound simultaneously. The same argument covers each fixed multiple of these lags. In this case the maximum discrepancy in (3) over this full interval of lags tends to zero in probability.

## From joint phases to prescribed positions

Return to the retained inputs with $q/m\to0$. By the [estimates at this width](from-additive-returns-to-few-conjugates-or-overlap.md#at-the-length-in-the-integer-test), there is a lift with $H\to0$, $d\ll\sqrt m$, $H\gg1/\ln^3(2m)$ and $q\sim mH/2$. Hence the modular window hypotheses hold with $N=m$ and $L=\lfloor m^{2/3}\rfloor$. Use (3) for the law $\nu_j$ at $j/q\to\theta$. We have $|D|q/m\to\infty$.

For any fixed allocation of the $k$ positions to the two sides let $\epsilon_a=1$ for a left slot and $\epsilon_a=-1$ for a right slot, $0\le a<k$. Write $r_+$ and $r_-$ for the two counts. Define

~~~math
         W_h=\frac1m\sum_{0\le i\lt m-(k-1)h}
                              \prod_{a=0}^{k-1} z_{i+ah}^{\epsilon_a}.
~~~

By (3), $\bar\omega^{r_+-r_-}W_h$ converges in probability to $\theta$ uniformly over the choice of $h\in D$, since the product character is nontrivial. By orthogonality, the conditional probability of the prescribed progression multiplied by $m^{k-1}$ equals

~~~math
        \frac{\mathbb E_{\rm unif}
                  [W_h V^{j-r_+}\bar V^{j-r_-}]}{M_j}
                = \mathbb E_{\nu_j}
                       \frac{W_h}{V^{r_+}\bar V^{r_-}} .
~~~

The integrand tends to $\theta^{1-k}$ in probability. Its second absolute moment is at most $M_{j-k}/M_j=O_{k,\theta}(1)$ by the [adjacent ratio limit (11)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing). Thus expectations converge uniformly as well. This proves (1) and (2).

### A finite test using only nonzero offsets

Uniform exponential growth of ordinary binary subset sums is equivalent to the following assertion. There are fixed $0<\theta<1$ and $C>0$ such that at every sufficiently large retained input, for $j=\lfloor\theta q\rfloor$,

~~~math
     \#\left\{1\le h\le\lfloor m^{2/3}\rfloor:
             m\,\Pr(I_2-I_1=h\mid\mathcal R_j)
                                        \ge\frac1{2\theta}\right\}
                               \le C m/q .                            \tag{9}
~~~

Indeed failure of uniform growth supplies retained inputs with $q/m\to0$ by the [realization argument](the-phases-at-a-fraction-of-the-factorial-crossing.md#attaining-the-limiting-coefficients). Formula (1) contradicts (9) along that sequence.

Conversely under uniform growth there is a fixed $\delta>0$ with $q\ge\delta m$ at every sufficiently large retained input, by the same reference. For $k=2$ on the left, replacing $W_h$ by $V((1+x^h)\xi)$ costs at most $h/m$ pointwise. The multiplier is nonzero by the order assumption. The [Hölder bound (16)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-equivalent-to-uniform-growth) therefore gives

~~~math
   m\,\Pr(I_2-I_1=h\mid\mathcal R_j)
        \le\sqrt{M_{j-1}/M_j}+(h/m)M_{j-1}/M_j
        \ll \sqrt{m/j}+h/j .
~~~

Here $q\le m/2$ eventually by the retained test, and $j\to\infty$. Choosing $\theta$ sufficiently small in terms of $\delta$ and the absolute constant makes the last bound strictly less than $1/(2\theta)$ throughout the indicated interval for large $m$. This proves (9) under uniform growth.

The missing result is an upper bound such as (9) without assuming growth. The joint law specifies a family of offsets on which a sequence violating growth would force both kinds of coincidence to be unusually frequent.
