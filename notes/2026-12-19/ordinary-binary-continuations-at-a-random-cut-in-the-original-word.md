# Ordinary binary continuations at a random cut in the original word

We transfer the [ordinary block overlap](an-abel-variance-bounded-below-for-ordinary-subset-sums.md) to counts of pairs of words at the original bit length. The two endpoints of a word can have exceptional laws. We take a uniform cut and obtain the conclusion at all but a vanishing fraction of the cuts.

At this length the excess cost per step can be of order $H/j$, too large for the earlier summation of absolute errors. We compare entire probability laws on digit histories, then use two continuations that share one binary word.

## Binary counts and the theorem

Assume failure of uniform growth. Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at an $n$-bit prime, $n=2^j$, with multiplier $y$. Put $\rho=n^{-1}\ln|B_n|$ for the ordinary binary subset sums on the first $n$ powers. The [selection bounds](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give a lifting unit $\beta$ of degree $d$ and log measure $H$ with

~~~math
     H/\rho=1+O(1/j),\quad H\to0,\quad H\gg(\ln j/j)^3,\qquad
                          d\ln n=o(n).
~~~

Let $P_l(x)$ be the probability that two independent fair binary words of length $l$ differ by $x$ in value. With $\ell=n+1$ and $0\le s<\ell$ take

~~~math
   \mu_s(x)=\frac{P_{s+1}(x)P_{\ell-s-1}(-y^{\ell-s-1}x)}
                         {P_\ell(0)} .
~~~

This is the law of the signed reading after $s+1$ steps, conditioned on ending at zero, with each step multiplying by $y$ before adding the digit. We also use the [omitted-site law](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#an-ordinary-prime-cycle) $m_s$, obtained by conditioning the digit just used to be zero. For either $\lambda_s=\mu_s$ or $\lambda_s=m_s$ write

~~~math
            C_s(a)=\sum_x \sqrt{\lambda_s(x)\lambda_s(x+a)} .
~~~

Take an independent signed word $a=\sum_{i<m} y^i\xi_i$ on any mask of the first $m\le R/H$ sites, $R$ fixed. At retained sites $\xi_i$ is a difference of two independent fair bits, at omitted sites it is zero, independently between sites. Use the [embedding vectors](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) $d_i=(A^{-i}c,-A^i b)$ and put $t=\sum_{i<m}\xi_i d_i$.

**Theorem.** Uniformly over the masks and lengths,

~~~math
       \boxed{\displaystyle
        \frac1\ell\sum_{s=0}^{\ell-1}
          \mathbb E_\xi\left|C_s(a)-e^{-\|t\|^2/4}\right|\to0.}        \tag{1}
~~~

The randomness in the word is separate from the pairs counted by $\lambda_s$. In particular (1) controls the actual average over all ordered pairs of subsets, counting multiplicities.

## A stationary process from finite words

Concatenate independent copies of the length $\ell$ signed word conditioned on a return. Choose the phase uniformly modulo $\ell$. The state consists of the phase and the current partial reading. This is a stationary Markov chain. With the convention for $s$ above, phase $\ell-1$ is a return to zero and the next step starts a new word. Each returning word lifts to a return in the order since a nonzero signed evaluation has log absolute norm at most $\ell H+d\ln \ell<\ln p$. Two partial words agreeing at the same phase also have identical lifts by the same bound with $2\ell$ inside the logarithm. Thus all transitions lift exactly.

In either direction the mean conditional relative entropy of the digit to $p_{\rm dig}=(1/4,1/2,1/4)$ is

~~~math
       h_0=-\ell^{-1}\ln P_\ell(0)
             \le\ell^{-1}\ln|B_\ell|\le H+O(H/j).
~~~

Indeed conditioning on the return costs $-\ln P_\ell(0)$ in relative entropy by either chain rule. The inequalities use Cauchy–Schwarz and $|B_\ell|\le2|B_n|$. We may include the clock in the filtration of the [stationary transition identities](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state). Their proofs only require the current lift to be measurable, the digit innovation to be conditionally centered, and stationarity of the filtration.

Let $Y$ be the active coordinate, $Z$ in the forward direction and $W$ in reverse time, using the state $-\beta x$ and multiplier $\beta^{-1}$ in reverse. Both use the same $A,b,c$ by [reciprocity](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width). In each direction write $q$ for the conditional digit law, $u=q_1-q_{-1}$, $r=q_1+q_{-1}$, $\eta$ for the digit minus $u$, and set

~~~math
          \varepsilon=H^2+H/j,\qquad
          \omega=u+b^*Y.
~~~

By the [entropy remainder (8)](the-transition-law-on-a-finite-graph-of-carries.md#a-nonnegative-entropy-remainder) and the [additive observable formula](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge),

~~~math
   \mathbb E\left(\omega^2+(r-1/2)^2+u^4\right)\ll\varepsilon=o(H),
        \qquad \mathbb E u^2=O(H).                                   \tag{2}
~~~

Indeed the first two terms outside the nonnegative remainders in that inequality sum to $H+O(H^2)$, and $r-1/2$ is the sum of the tilt error and $u^2/2$. The mean square bound on $u$ follows also from the one-site tilt cost. In particular $\mathbb E|\mathbb E(\eta^2\mid\mathrm{past})-1/2|=o(1)$.

## Independent digit paths and the conditional path

On histories of $m$ steps from a uniform phase and its true state, let $Q$ use the conditional chain and $P$ use independent digits of law $p_{\rm dig}$. These definitions apply in either orientation. Keep the starting state and all the digits in the history. Independent paths are continued on the order even outside the support. Their active coordinate evolves by

~~~math
                          Y_{l+1}=A^{-1}Y_l+c a_l
~~~

for successive digits $a_l$. We claim that the laws are mutually contiguous and in $P$-probability

~~~math
        \boxed{\displaystyle
          \ln(dQ/dP)=mH+\|Y_0\|^2-\|Y_m\|^2+o_{\Pr}(1).}             \tag{3}
~~~

Here contiguity means that vanishing probabilities under either law also vanish under the other. In particular histories with zero density have $P$-probability tending to zero.

For an auxiliary chain set $`w=b^*Y`$, clip it to $\bar w\in[-1/4,1/4]$ and give label $a$ probability proportional to

~~~math
           p_{\rm dig}(a)\exp(-2a\gamma^{-2}\bar w-a^2\|c\|^2),
                    \qquad\gamma=e^{-H}.
~~~

Call this law of paths $`Q_*`$. Its transition probabilities are bounded below by an absolute constant. The bias is $-\bar w+O(H+|\bar w|^2)$ and the nonzero probability is $1/2+O(H+|\bar w|^2)$ by Taylor expansion. On the true chain $\mathbb E|\bar w|^4=O(\varepsilon)$ since $w=-u+\omega$, clipping is bounded and (2) holds. Also $\mathbb E|\bar w+u|^2=O(\varepsilon)$ by contraction of clipping and the fourth moment of $u$. Bounding relative entropy by chi-squared divergence and using stationarity gives

~~~math
         D(Q\Vert Q_*)\ll m\varepsilon=o(1).
~~~

Hence their total variation distance is $o(1)$ by Pinsker's inequality.

To analyze $`Q_*/P`$ along independent digits we need control of $`w_l=b^*Y_l`$. Uniformly for $0\le l\le m$ these variables are sums of a term with fourth moment $O_R(H^2)$ and a term with second moment $O_R(\varepsilon)$. We justify this assertion next.

On the true stationary chain, with time argument in parentheses, let

~~~math
    \mathcal Y(l)=\sum_{i\ge1}(A^*)^{i-1}c\,\eta_{l-i},
                 \qquad F(l)=Y(l)-\mathcal Y(l).
~~~

The [one-direction proof (1)–(3)](two-independent-gaussian-projections-at-the-inverse-decay-time.md#one-direction-of-time) gives

~~~math
          \|b^*(A^*)^s F(0)\|_2\ll_R\sqrt\varepsilon
                     \qquad(|s|\le m+1).                             \tag{4}
~~~

Indeed the inverse filter gives the estimate at $s=0$ with error at most $`(1+\gamma^{-1})\|\omega\|_2`$. Iterating $`F(l+1)=A^* F(l)+c\omega_l`$ in either direction adds a sum of at most $m+1$ errors with coefficients $O_R(H)$. Telescoping $`A^{-l}-(A^*)^l`$ with $`A^{-1}-A^*=cb^*`$ gives the same bound for $`b^*A^{-l}F(0)`$ since each coefficient $`b^* A^{-i}c`$ is $O_R(H)$. For $`b^*A^{-l}\mathcal Y(0)`$ the innovation coefficients have squared sum $`\gamma^{-2}\|(A^{-l})^* b\|^2=O_R(H)`$ by telescoping $`I-A^*A=\gamma^2 cc^*`$. The [martingale exponential bound](the-transition-law-on-a-finite-graph-of-carries.md#fourth-moments-of-the-martingale-sum) gives fourth moment $O_R(H^2)$. The same bound holds for the extra terms in $w_l$ coming from the independent digits because there are at most $m$ terms with coefficients $O_R(H)$. This proves the assertion for $P$.

It follows that $\sum_{l<m}w_l^2$ is tight and $\max_{l<m}|w_l|\to0$ in probability by the union bound and $m\varepsilon=o(1)$. The log normalizing constant of the auxiliary probabilities when clipping is inactive is

~~~math
     -H+\gamma^{-2}w^2+O(H^2+Hw^2+w^4).
~~~

Indeed the constant before taking its logarithm is $`(1+e^{-\|c\|^2}\cosh(2\gamma^{-2}w))/2`$ and $`\|c\|^2=e^{2H}-1`$. The errors sum to $o_{\Pr}(1)$. By the [squared norm identity](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) this gives (3) with $`Q_*`$ replacing $Q$. Its right side is tight. The quadratic terms are controlled by $\sum w_l^2$ and $`m\|c\|^2`$, and the linear sum $\sum a_l w_l$ has bounded second moment by conditional centering and the preceding second moment bounds.

The densities of $Q$ and $`Q_*`$ differ by $o(1)$ in $L^1(P)$. Tightness of the log density for $`Q_*`$ implies it is bounded away from zero in probability, proving (3) for $Q$ and that $Q$-rare events are $P$-rare. Conversely $D(Q\Vert P)=mh_0=O_R(1)$, so $P$-rare events are $Q$-rare by the relative entropy bound for the two outcomes of an event.

## Sharing one binary word

For any forward list of $m$ labels taking $z$ at phase $s-m$ to $x$ at phase $s$, the path probability under $Q$ has equal forward and reverse expressions. Phase indices are cyclic. The two independent digit reference laws, one starting from $z$ and one starting backwards from $x$, are mutually contiguous on these histories by (3), since both are contiguous to the same $Q$. More precisely we can use the common space of a field endpoint, its phase and a digit list. Each endpoint determines the other at fixed digits by the affine permutation. Histories where the lifts fail to match have $Q$-mass zero and thus negligible mass in both reference laws.

Subtract (3) in the two directions. The independent digit weights match and the two $mH$ terms cancel, so under either reference law,

~~~math
     \ln\frac{\mu_s(x)}{\mu_{s-m}(z)}
            =\|X(z)\|^2-\|X(x)\|^2+o_{\Pr}(1),
                    \qquad X=(Z,W).                                \tag{5}
~~~

Start at $x$ of law $\mu_s$ at a uniform phase. Sample two forward label lists $a^-,a^+$ independently of $(s,x)$ as follows. At a retained position use three independent fair bits $B,C,D$ and put $a^-=B-C$, $a^+=D-C$. At an omitted position use $a^+=a^-=B-C$. Take independent choices across positions. Run the first list backwards from $x$ to $z$ and the second forwards from $z$ to $x'$. Then $x'=x+a$ with the displacement in (1), ordering positions by the exponents they contribute.

The first path has the reverse reference law. Regarding it as a forward history from $z$, it is contiguous to the forward reference law. This stays true on appending the conditional law of $a^+$ given $a^-$, since a bounded conditional probability with vanishing expectation tends to zero in probability. In the forward reference law $a^-$ is independent of the starting state and so is $a^+$, with the same marginal distribution. Consequently (5) applies also to the second path. Both paths lift with probability tending to one, giving

~~~math
      X(x')=X(x)+t,\qquad
      \ln\frac{\mu_s(x')}{\mu_s(x)}
                       =-2t^*X(x)-\|t\|^2+o_{\Pr}(1).                \tag{6}
~~~

## Normal approximation conditional on the cut

We finish by verifying that the normal approximation needed in (6) survives the weaker accuracy in (2) and conditioning on a phase. Use the [joint innovation representation](the-overlap-with-a-random-ordinary-subset-sum.md#one-common-sequence-of-innovations) on the stationary process,

~~~math
                 \mathcal X_l=\sum_{r\ge1} K^{r-1}d_0\eta_{l-r},
                 \qquad I-KK^*=\gamma^2 d_0d_0^* .
~~~

The proof of (2) there gives

~~~math
                \sup_{i\lt m}\|d_i^*(X_l-\mathcal X_l)\|_2
                                             \ll_R\sqrt\varepsilon .
~~~

In detail (4) above gives the first component. For the second, the discrepancy is the past filter of the sum of two errors of second norm $O(\sqrt\varepsilon)$, with scalar filter $1-\gamma B$ on projection onto $b$, up to sign and a shift. Its operator norm is at most two. The backward recursion in the cited proof adds errors with total absolute coefficient $O_R(1)$. For the random direction $t$ the independent centered coefficients now give

~~~math
          \mathbb E\left|t^*(X_l-\mathcal X_l)\right|^2
                          \ll_R m\varepsilon=o(1).                    \tag{7}
~~~

The expectation includes the uniform phase and the independent word. Summing absolute errors at all the positions would lose this estimate.

For bounded $`\|t\|`$ at fixed digits of the independent word the coefficients of $`t^*\mathcal X_l`$ have squared sum $`\gamma^{-2}\|t\|^2`$ and maximum $O(\sqrt H)$. For any smooth test with bounded first three derivatives, replace these innovations from latest to earliest by independent normals of variance $1/2$. The phase at time $l$ is known at every earlier time from the clock. Thus the conditional means still cancel on conditioning on that phase. In the quadratic errors take absolute values and average over the phases. Their sum is at most a constant times the squared coefficient sum times $\mathbb E|\mathbb E(\eta^2\mid\mathrm{past})-1/2|=o(1)$. The cubic remainders sum to $O(\sqrt H)$. Finite truncations converge in second norm by orthogonality. This proves that the mean over phases of the absolute errors in conditional expectations tends to zero. Bounded Lipschitz tests follow by smooth approximation.

Apply this to the clipped square root likelihood in (6), using (7). As in [the overlap calculation](the-overlap-with-a-random-ordinary-subset-sum.md#the-overlap-for-a-random-word), first bound $`\|t\|`$ by a large constant using $`\mathbb E\|t\|^2=O_R(1)`$. The normal law of the linear term before multiplying by $-2$ has variance $`\gamma^{-2}\|t\|^2/2`$, which can be replaced by $`\|t\|^2/2`$ at fixed bounds. The true mass ratio has conditional mean at most one at every phase and every displacement. The final Gaussian exponential has mean one. Thus removing clipping at $B$ costs at most $2/B$ in total and proves (1) for $\mu_s$.

Finally conditioning on the incoming label being zero multiplies the density by the reverse zero probability divided by its phase mean. This mean is at least $1/2$ by the autocorrelation inequality $Z'\le Z$ in the [square identity](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights). By (2) the mean total variation difference of $m_s$ and $\mu_s$ tends to zero. Hence the mean Euclidean distance of their square roots also tends to zero, sufficient for all displacements at once. This proves (1) for $m_s$.
