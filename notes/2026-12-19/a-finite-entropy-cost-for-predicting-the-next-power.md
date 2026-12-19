# A finite entropy cost for predicting the next power

Read one fair binary word at $x$ and $x^q$ in the same prime cycle. How well can the first reading predict the second? We give an estimate even when the normalized loss at the minimizing multiplier is large. The argument uses a sequence of shorter words and counts the conditional entropy only once per step.

## An inequality in every finite cycle

Let $W_m(T)=\sum_{a=0}^{m-1}B_a T^a$ with independent fair bits and use Shannon entropy in nats. For any $x\ne0$ modulo a prime, any integer $q\ge2$ and any $n\ge1$ write

~~~math
 \begin{aligned}
     C_q(n)&=\mathsf H(W_n(x^q)\mid W_n(x)),
     \\ J_l(m)&=\mathsf H\big((W_m(x^{q^i}))_{0\le i\le l}\big),
     \\ m_l&=\lceil n/q^{l-1}\rceil \quad(l\ge1).
 \end{aligned}
~~~

Then for every $L\ge1$,

~~~math
 \boxed{\displaystyle
   L C_q(n)+J_0(n)\ge J_L(m_{L+1})
       +\sum_{l=1}^{L}\big(J_l(m_l)-J_l(m_{l+1})\big).}                \tag{1}
~~~

Indeed the additional conditional entropy on adding the last coordinate to the first $l$ at width $m_l$ is bounded by its conditional entropy given just the preceding coordinate. The latter pair has the distribution of the original two readings restricted to sites divisible by $q^{l-1}$. The conditional entropy there is at most $C_q(n)$. To see this, reveal the bits outside those sites in the conditioning at width $n$ and subtract their known contributions. Hence $J_l(m_l)\le J_{l-1}(m_l)+C_q(n)$. Summing proves (1).

## A lower bound without assuming small losses

At $n=2^j$ take any [ordinary minimizing multiplier](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment) $x$ over primes of bit length $n^2$ and orders at least $n^2$. Let $S=\ln Y_n(x)$ be its log support size and $s=s_j=S/n$. Use its native lift $\alpha$ of degree $d<n$, and write

~~~math
       H=\ln M(\alpha),\qquad e_v=[\mathbb Q(\alpha):\mathbb Q(\alpha^v)],
       \qquad L=\left\lfloor\frac{\ln(1/s)}{2\ln q}\right\rfloor .
~~~

**Theorem.** Uniformly as $s\to0$, for $2\le q\le s^{-1/2}$ we have

~~~math
   \boxed{\displaystyle
       C_q(n)\ge n qH\cdot\frac1L\sum_{l=1}^L\frac1{e_{q^l}}
                     -\frac{S-nH}{L}-O(S e^{-c/\sqrt s}).}            \tag{2}
~~~

In particular the whole main term is at least $nH$ for every such $q$. No comparison with the next minimum is assumed.

We use $H\le s$ by the [full gcd comparison (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). The [block boundary argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#why-one-fixed-prime-stride-suffices) gives exponent gcd one for the minimal polynomial of $\alpha$. Consequently the [degree loss bound (4)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) yields $`e_{q^l}\le2\varphi(\mathop{\mathrm{rad}} q)`$, where the radical is the product of the distinct primes dividing $q$. For odd $q$ one can omit the factor two. For even $q$, $`2\varphi(\mathop{\mathrm{rad}} q)\le\mathop{\mathrm{rad}} q\le q`$. Hence $e_{q^l}\le q$ in both cases.

For every entropy used in (1) the joint partition is the native one. Indeed the largest exponent in the dilated words at step $l$ is $q^l(m_l-1)<qn$. The [norm comparison](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#counting-the-long-words-at-the-same-multiplier) applies through this width, since $q\le s^{-1/2}$ and $s\gg(\ln j/j)^3$. Write

~~~math
        H_l=\sum_{i=0}^l\ln M(\alpha^{q^i})
            = H\sum_{i=0}^l q^i/e_{q^i}\le 2\sqrt{s} .
~~~

The equality uses the absolute logarithmic height. The minimal polynomials in this sum are distinct since the largest modulus of a conjugate of $\alpha$ exceeds one. The joint reading is exactly the reading modulo their product.

### The entropy increments on each shorter word

For the native joint reading, at every $m\ge1$,

~~~math
              J_l(m)-J_l(m-1)\ge H_l(1-C e^{-c/H_l}).                \tag{3}
~~~

Here one first fixes the polynomial and allows arbitrary native widths in proving (3). The increments decrease since each is the mutual information of the initial bit with the sum, and adding an independent final bit can only decrease that information. This uses invertibility of multiplication by the variable.

To verify the uniform constant, write $f$ for the degree of the product. Its log support at length $w$ is at most $wH_l+O_f(\ln(2w))$ by counting each coordinate separately with the [embedding bound](../2026-12-18/the-generating-function-of-extra-ordinary-words-at-one-multiplier.md#identifying-the-coefficients). Use the coefficient columns of the powers in the remainder basis. By the [endpoint leverage estimate (8)](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#application-at-a-stride) all leverages are at most $3H_l$ after some fixed starting width. That argument only needs invertibility and the endpoint information bound on an interval of at least half the prefix length, so it applies to the product.

The log square root of the Gram determinant at width $w\ge f$ is at least $(w-f)H_l$. Indeed the complementary shift lattice of the product has this lower bound on log covolume by Gram–Schmidt and Jensen. Each residual polynomial is the product times a monic polynomial and its coefficient norm dominates its Mahler measure. The two volumes agree by complementary minors since the first $f$ columns form the identity and monic division gives the whole integral kernel. Apply the [finite Gram estimate (1)](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#the-finite-comparison) from the fixed starting width with its parameter a sufficiently small constant times $1/H_l$, rounded down. Divide by $w$ and let $w\to\infty$. The fixed dimension and starting terms disappear and the limiting entropy per bit is at least the right side of (3). Decreasing increments prove (3) without any dependence on the starting width.

Now insert (3) into (1), including the terminal term. With $\varepsilon=C\exp(-c/\sqrt{s})$ we obtain

~~~math
 \begin{aligned}
     L C_q(n)+J_0(n)
       &\ge (1-\varepsilon)
          \left(m_{L+1}H_L+\sum_{l=1}^L(m_l-m_{l+1})H_l\right)
       \\ &=(1-\varepsilon)\left(nH+\sum_{l=1}^L m_l q^l H/e_{q^l}\right)
       \\ &\ge(1-\varepsilon)\left(nH+nqH\sum_{l=1}^L1/e_{q^l}\right).
 \end{aligned}
~~~

Since $J_0(n)\le S$ and $q\le s^{-1/2}$, reducing $c$ absorbs the factor $q$ in the exponential error. This proves (2).

## What accurate prediction would force

For example set $q=2$ and $l=\lceil 2\log_2 j\rceil$. Then

~~~math
                 \frac{s_{j+l}}{s_j}
                   \le \frac{C_2(n)}{S}+\frac1L+O(1/j+e^{-c/\sqrt s}).              \tag{4}
~~~

Indeed (2) gives $H/s\le C_2(n)/S+1/L+O(\exp(-c/\sqrt s))$. Using the lift as a competitor at width $2^l n$ and the embedding bound gives $s_{j+l}\le H+O(dj/(2^l n))$. Since $d\ln2\le S$ by injectivity on the first $d$ bits, the relative error is $O(1/j)$. In particular perfect prediction forces $s_{j+l}\ll s_j/\ln(1/s_j)$, using $s_j\gg j^{-3}$. The same holds if $C_2(n)\ll S/\ln(1/s)$.

There is also a conclusion at the current width. Put

~~~math
       \mathcal V=\{1,2\}\cup
       \{v\ge3:v\text{ odd},\ \gcd(v,\varphi(\mathop{\mathrm{rad}}v))=1\}.
~~~

For any $q\in\mathcal V$ greater than one and $I\subseteq\mathcal V\cap[1,q)$, along any indices where $s\to0$, $q b_j\to0$ and $q\le s^{-1/3}$, we have uniformly

~~~math
       \mathsf H\big(W_n(x^q)\mid (W_n(x^i))_{i\in I}\big)
                                             \ge (1-o(1))S .          \tag{5}
~~~

There is no stability hypothesis on future minimum rates. In particular if $s_j\to0$, for any fixed $0<\epsilon<1$ and fixed finite range of these exponents, the number of indices $j\le N$ at which **any** of the conditional entropies in (5) falls below $(1-\epsilon)S$ is $O_\epsilon(1+\ln N)$, allowing dependence on the range. Indeed all such indices eventually have $b_j$ bounded below by a positive constant by (5). Use $b_j\le\ln(s_j/s_{j+1})$ and the rate lower bound. This works even if one chooses the worst tied pair at each width.

For the proof use the actual gcd at threshold $\ln\sqrt2$ of the native minimizing lift, and let $P$ be its nontorsion part. Here we distinguish the quantities

~~~math
               H_P=\ln M(P),\qquad X=S-nH_P\le(2+o(1)) b_j S
~~~

by the [two-block estimate (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). The [power fiber estimates (10)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#excluding-the-sign-pairing) show that the powered factors $G_v$ of $P$ for $`v\in I\cup\{q\}`$ are pairwise coprime and have log measures $vH_P$, with $E_{G_v}(n)+\deg G_v\ll X$. Here $G_v$ keeps maximum multiplicity at each $v$-th power. At two the sign pairing is excluded and fiber uniformity applies. For the mixed odd exponents use also the [composite power theorem (2)](composite-powers-at-a-minimizing-multiplier.md#result), applied separately to each exponent.

Reveal all bits outside a word of length $m=\lceil n/q\rceil$. This can only decrease the conditional entropy, leaving the conditional entropy at length $m$. The joint reading there has the same partition at the lift since every dilation fits inside $n$. Its log support is at most

~~~math
                     mH_P\sum_{v\in I\cup\{q\}}v+O(q X)
~~~

by the [recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) at each $G_v$, since $\deg G_v\ll X=o(m)$. The same bound with the sum over $I$ alone applies to the conditioning entropy. The joint log support per bit is $O(q^2s)=O(s^{1/3})$.

For the lower bound, the full gcd of the joint reading at threshold $\ln\sqrt2$ is divisible by $`\prod_{v\in I\cup\{q\}}G_v`$. Indeed inserting zeros at stride $v$ embeds the joint minimizing lattice isometrically in the relation kernel at width $n$. Variational inclusion puts it in the original minimizing lattice, so $P\mid W(T^v)$ for each row $W$, and $G_v\mid W$. Use the [peak and entropy bound at (18)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy) for the joint reading. The extension to a product of unit rings uses the same properties as in [the projected formula for a pair](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#the-projected-volume-for-the-pair). The kernel is saturated, shifting acts invertibly, and the Fourier estimate integrates over the product of the character tori, where orthogonality gives the joint kernel. The bound up to the common measure term gives joint entropy at least

~~~math
       mH_P\sum_{v\in I\cup\{q\}}v-O(q S\exp(-c/s^{1/3})).
~~~

Subtract the earlier upper bound for $I$. The result is at least $n H_P-O(qX)-o(S)=(1-o(1))S$, proving (5).

Thus successful prediction of the square to accuracy $O(S/\ln(1/s))$ in conditional entropy forces both a large individual loss at the current width and the later decrease in (4). Controlling how often large losses still occur when prediction is poor remains open.
