# Compatible long switches at consecutive binary prefixes

Let $x$ be a nonzero field element, let $B_0,\ldots,B_{n-1}$ be independent fair bits, and put $X_m=\sum_{i<m}B_i x^i$. Write $b=H_2(X_n)$ for its Shannon entropy in bits and $Y_n$ for its support size. All conclusions below also hold with $b=\log_2 Y_n$. A **switch** flips occupied bits of the given word without changing its sum. It is primitive if no nonempty proper subset of these flips has signed sum zero. Every switch splits into primitive switches on disjoint supports by repeatedly removing a minimal zero subsum.

Set $k=\lfloor n/(128b)\rfloor$ and suppose $k\ge2$. Give each of the $n$ original positions an independent uniform color from $1,\ldots,k$, independently of the word. For any prescribed set $J$ of positions $i$ with $n/2\le i+1\le n$, the following holds with probability at least $1-|J|2^{-k}$ over this **one word and one coloring**. At every $i\in J$ the word admits at least $k/4$ primitive switches whose last changed bit is $i$. In each switch the earlier changed bits have one color, distinct for the different switches at $i$. Every switch in this family changes at most $1+4n/k$ bits. The other bits of the word keep their actual values. In particular, there is a fixed coloring for which this simultaneous assertion has at least the stated probability over the word.

At $x\in\mathbb F_p^\times$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $n\le C\ln p$, all these switches can simultaneously be required to change more than

```math
              s=\left\lfloor c_C
                \left(\frac{\ln k}{\ln\ln(3+k)}\right)^{1/4}
                \right\rfloor
```

bits, for a constant $c_C>0$ and all sufficiently large $k$ depending only on $C$. Distinct switches at a fixed target meet only there. Families at different targets may share earlier sites. Thus any prescribed run of at most $2^{k/2}$ eligible consecutive widths has all these properties with probability at least $1-2^{-k/2}$. If $(b/n)\ln n\to0$, the full last half qualifies with probability tending to one.

## An exponential bound for a single retained set

At width $m$ keep its last bit as the target and retain each earlier position independently with probability $\theta$, independently of the fair word. Write $D_m(\theta)$ for the probability that the word admits no switch through its last bit using only retained earlier positions. Conditioning on the target bit being zero or one gives this same probability by complementing all bits. For $0<\theta\le1$,

```math
  D_m(\theta)\le
    \inf_{a\in\mathbb Z_{\ge1}}
    \min\!\left(1,\frac{a H_2(X_m)}{m\theta}\right)^a
    \le e\exp\!\left(-\frac{\theta m}{e H_2(X_m)}\right).
                                                        \tag{1}
```

To obtain the first-moment bound, let $F_j$ be the expected entropy of the fair sum on a density-$`\rho`$ subset of $[0,j)$, taking entropy at each fixed subset before averaging. The increment $F_j-F_{j-1}$ is $\rho$ times the expected mutual information, in bits, between the forced last bit and the sum on that bit and the retained earlier positions. These increments decrease with $j$. Align the last bits by scaling and add the extra independent bit or zero at the left, conditioning on whether that extra site is retained. Convolution decreases mutual information. Also $F_m\le H_2(X_m)$ because at any fixed subset convolution with the omitted fair bits gives the full sum. The expected information is consequently at most $H_2(X_m)/(m\rho)$. Whenever the last bit cannot be switched its conditional entropy given the retained sum and the retained set is zero at that observation. It is at most one everywhere else. This bounds $D_m(\rho)$ by the expected information. [Entropy increments for randomly retained positions](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint)

Split a density-$`\theta`$ reservoir into $a$ equally likely colors, with the other sites inactive. Conditional on the target bit, each earlier site independently gives at most one label of the form (color, bit value). Within a color, having no compatible switch is decreasing under adding such labels. This holds even if a site is formally allowed both bit values in defining the event on the full indicator cube. For two decreasing functions of disjoint sets of labels of one site, subtract their values at the all-zero configuration. Their deviations have the same sign and cannot both be nonzero, so their covariance is nonpositive. Independent sites preserve this covariance inequality by conditioning and induction, since conditional expectations preserve monotonicity. Applying it successively to products of nonnegative decreasing indicators bounds the probability that all specified colors fail by the product of their individual failure probabilities. If the whole reservoir fails, all colors fail. This proves the first inequality of (1) with $\rho=\theta/a$. Take $a=\lfloor\theta m/(eH_2(X_m))\rfloor$ when positive to obtain the second inequality. The same argument gives $D_m(\theta_1+\theta_2)\le D_m(\theta_1)D_m(\theta_2)$ when $\theta_1+\theta_2\le1$.

## Many colors work for one word

Fix $i\in J$, put $m=i+1$, and condition on its bit. For a single color the probability of having no compatible switch is at most $kb/m\le1/64$. Any switch through the target contains a primitive one through it.

For the assertion about lengths, the number of signed primitive returns of weight $w$ with this last site is at most $\exp(A_C w^5\ln(2w))$. Indeed the finite-field cell lifting counts signed identities with no nonempty proper vanishing subsum, precisely the required condition on the given signs. Fixing the terminal site fixes the translation of each normalized identity. For characteristic zero the quantitative input is the Amoroso–Viada unit equation bound. [Uniform constants by weight](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md#how-long-the-relations-must-be) · [Short-cell lifting with the signs fixed](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Choose $c_C$ small enough that $\exp(A_C w^5\ln(2w))\le k^{(w-1)/2}$ for $2\le w\le s$ and all sufficiently large $k$. A given return has its earlier $w-1$ sites in one specified color with probability $k^{1-w}$. Consequently the probability that this color contains any primitive return of weight at most $s$ through the target is at most $\sum_{w=2}^s k^{-(w-1)/2}=o(1)$. The probability of no compatible primitive switch of weight greater than $s$ is therefore at most $1/32$ for sufficiently large $k$. For the unrestricted length assertion $1/32$ works at every $k\ge2$ by the preceding $1/64$ bound.

Failure to contain a switch of the required length is still decreasing in the signed labels of that color. The probability that at least half the colors fail is at most $2^k(1/32)^{\lceil k/2\rceil}\le2^{-k}$. At most $k/4$ colors can have more than $4n/k$ positions in the entire word. Discard them and take one witness per remaining successful color. The union bound over $J$ proves the assertion. Earlier disjoint-representation estimates allow many targets after deleting dissociated sets. Here the probability controls compatible switches at the actual fair word through prescribed right ends on the same coloring. [Disjoint representations from successive passes](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md#disjoint-representations-and-their-lengths)

## What the missing switches would imply

At one width (1) gives the finite lower bound

```math
       \frac{\log_2 Y_m}{m}\ \ge
          \ \frac{\theta}{e\ln(e/D_m(\theta))}
          \qquad\text{when } D_m(\theta)>0 .
```

Thus a uniform positive probability of a forced terminal bit at a fixed positive retention density would already give the desired support exponent at those marks. For the full word, a forced-bit event sees only endpoints at which one of the two terminal-bit classes is absent. At endpoints where both are present their multiplicities may differ, so they can contribute to the information increment even when the forced-bit event is exceptionally rare. The increasing lower cutoff on the sizes of the compatible switches explains why excluding each fixed weight separately does not establish the required probability.

## The actual frequency of forced bits at a small Salem number

Fix a Salem number $1<\beta<\sqrt2$, put $r=\beta^{-1}$ and $H=\ln\beta$, and let $E_j$ be independent fair bits. At this source the full-word forced probability has the explicit limit

```math
   \lim_{m\to\infty}D_m(1)
    =d_\beta=\Pr\!\left(\sum_{j\ge1} E_j r^j<1\right).
                                                        \tag{2}
```

This also gives the limit along all degree-one reductions of the fixed source at widths $m=\lceil\log_2p\rceil$. Indeed a nonzero signed difference of that width has nonzero integral norm bounded by $m^{\deg\beta}\beta^{m-1}<p$ eventually. Hence the modular and native endpoint partitions agree.

Condition on the last bit being zero and write $V_m$ for the earlier sum at the expanding place divided by $\beta^{m-1}$. It has the law of $\sum_{j=1}^{m-1}E_j r^j$. Forcing the last bit to one requires the earlier positions to represent the old earlier sum minus $\beta^{m-1}$. This is impossible if $V_m<1$. For $V_m\ge1+\epsilon$ the expanding coordinate of this target, normalized at the last available exponent $m-2$, is $\beta(V_m-1)$. It stays in a compact subinterval of $(0,L)$ with $L=(1-r)^{-1}$, since $\beta V_m\le L$. At the contracting embedding its coordinate is the old earlier sum there minus $r^{m-1}$. The earlier sum converges in law to $\sum_{j\ge0}E_j r^j$, which lies in $(0,L)$ almost surely. Both limiting real series are atomless. Indeed the terms along a stride $a$ with $r^a<1/2$ have distinct infinite binary expansions and give an atomless component independent of the rest.

At each neutral embedding the earlier sum has bounded mean by geometric summation and variance $O_\beta(m)$. The neutral norm of the target is at most $m^{3/4}$ with probability tending to one. The native binary interior result represents every such order point when the normalized real coordinates stay in a fixed compact subinterval of $(0,L)$. Its two fixed-length wings move the real coordinates into a central box, with bounded neutral cost, and that box has neutral radius linear in $m$. Thus the proof applies to this $o(m)$ neutral norm. First exclude a fixed margin near the two contracting boundaries and the expanding threshold, then shrink these margins to zero using the limiting laws. This proves (2), with the same probability for last bit one by complementation. [Two-wing interior proof](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Central box with linear neutral radius](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

The right side of (2), defined for any $H>0$, satisfies as $H\downarrow0$

```math
            \ln d_{e^H}
           =-\frac{\ln2}{H}\ln(1/H)+O(1/H).
                                                        \tag{3}
```

For the lower bound, requiring the first $\lceil H^{-1}\ln(2/(e^H-1))\rceil$ bits to vanish leaves deterministic tail at most $1/2$. For the upper bound put $t=1/H$ and $N=\lfloor H^{-1}\ln(1/H)\rfloor$. Exponential Markov bounds the probability by $e^t2^{-N}\prod_{j=1}^N(1+\exp(-t r^j))$. The logarithm of this product excluding $e^t2^{-N}$ is at most $\sum_{q\ge0}\exp(-e^{Hq})=O(1/H)$, by integral comparison. The identification with a sequence of Salem sources tending to one is conditional on the existence of such a sequence.

To compare this frequency with growth, let $U_m$ count the forced last bits along all successive prefixes of one fair word. On each endpoint fiber, inspect bits from last to first. Split mass equally at branches with two possible bits and give all the mass to the sole child at a forced branch. Each word in that fiber receives mass $2^{U_m-m}$. Summing over fibers gives $\mathbb E 2^{U_m}=Y_m$. The native support has $\lim m^{-1}\ln Y_m=H$, whereas the product of the individual exponential moments has rate $\lim m^{-1}\sum_{i=1}^m\ln(1+D_i(1))=\ln(1+d_\beta)$. Formula (3) quantifies their separation if Salem numbers tend to one. [Exact chronological moment and the golden-ratio example](../2026-12-09/how-chronological-repair-choices-propagate-across-one-ordinary-word.md#the-exact-joint-moment-of-forced-bits) · [Native Salem support bounds](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

In fact, for every fixed $\epsilon>0$ and fixed Salem source as above there are $C_{\beta,\epsilon},c_{\beta,\epsilon}>0$ such that

```math
      \Pr\!\left(\left|U_m/m-d_\beta\right|>\epsilon\right)
               \le C_{\beta,\epsilon}e^{-c_{\beta,\epsilon}m}.
```

For a position $i\ge l$, whether it is forced in its actual prefix is bounded above by whether it is forced using only the preceding $l$ bits. The latter event has probability $D_{l+1}(1)\to d_\beta$. A lower event is that the sum of $r^j$ over the preceding $l$ bits opposite to the target, plus $r^l/(\beta-1)$, is strictly below one. Reversing the target must use total opposite-bit mass at least one at the expanding embedding, even if every older bit is available. The lower event has probability tending to $d_\beta$ by the atomless series in (2). Both comparison indicators use only $l+1$ consecutive bits. Choose a fixed $l$ so their expectations are within $\epsilon/4$ of $d_\beta$. Within each residue class of positions modulo $l+1$ the indicators of either kind are independent. The elementary binomial deviation bound in each class, followed by a union bound and allowance for the first $l$ positions, proves exponential concentration. In particular $U_m/m\to d_\beta$ almost surely for one infinite word. The same probability estimate holds at the reducing primes above for all sufficiently large $p$.

There is already a numerical separation at Lehmer's degree-ten Salem number. Take the rational enclosing endpoints $a=1.176280818$ and $b'=1.176280819$, where its polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ has opposite signs. With $N=40$ and scale $Q=10^9$, bound $Qr^j$ below by $\lfloor Q(b')^{-j}\rfloor$ and above by $\lceil Qa^{-j}\rceil$ for $1\le j\le N$. Bound the scaled tail by $T_0=\lceil Qa^{-N}/(a-1)\rceil$. Count subsets of upper weights with sum strictly below $Q-T_0$ for the lower bound, and subsets of lower weights with sum strictly below $Q$ for the upper bound. Splitting into two lists of twenty weights each, sorting the second half's subset sums, and counting its entries below the remaining threshold for each sum of the first half gives

```math
   \frac{9580795752}{2^{40}}\le d_\beta
                 \le\frac{9938149825}{2^{40}}<0.00904 .
```

Thus the independent product predicts rate below $0.009$ (using $\ln(1+0.00904)<0.009$), whereas the exact joint rate exceeds $0.162$. Even the event $U_m\ge m/5$ has exponentially small fair probability, yet its complement contributes at most $2^{m/5}=o(Y_m)$ to the exact moment. Here the product underestimates the joint moment exponentially. At the golden ratio the previously computed product overestimates it exponentially.
