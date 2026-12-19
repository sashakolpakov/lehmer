# A sparse integer correction for every residue request

The [interval construction](prescribing-the-actual-middle-coefficients-on-a-full-interval.md) gives simultaneous control of residue classes. We use a smaller modulus to bound the **integer corrections**. Almost every coefficient is a centered lift of the requested residue, and the **sum** of the sizes of all the extra multiples is small. Even the edge positions, where we impose no residue constraints, contribute to this sum. For parity the set of odd coordinates is prescribed on the whole interior. All but $o(d)$ of those odd coefficients equal $1$ or $-1$.

## One experiment for all requests

Take a nonzero multiplier $x$ at a prime $p$, and let $b$ be the Shannon entropy in nats of a fair binary sum on the first $N$ powers divided by $N$. Take $d\to\infty$ and $N/d\to\infty$. Start with two independent fair binary words on

~~~math
          [-N-d,-d),\qquad [2d,2d+N).
~~~

Call $z\in\mathbb Z^d$ available if both readings can be increased by $\sum_{i=0}^{d-1}z_i x^i$ by replacing the words on their respective intervals. Each request starts afresh from the same two words.

Take $m=2^r$ with $r\ge1$, an integer $L\ge 10\ln(2rd)$ and an integer $1\le s<d/2$. Put

~~~math
            I=[s,d-s),\qquad
            \eta=r L^2 m b.
~~~

Suppose $\eta\to0$ and $s+1\ge C_0 r L m b d$ for a sufficiently large absolute $C_0$. For a request $`y\in\{0,\ldots,m-1\}^I`$ write $\mathcal Z_y$ for the available vectors with $`\|z\|_\infty\le L(m-1)`$ and $z_i\equiv y_i\bmod m$ on $I$. Define the centered random lift $Y$ by setting its coordinates outside $I$ to zero, and independently on $I$ choosing

~~~math
             Y_i=\begin{cases}
                     y_i     &\text{with probability } 1-y_i/m,
                     \\ y_i-m   &\text{with probability } y_i/m .
                  \end{cases}
~~~

**Theorem.** With probability tending to one over the two starting words,

~~~math
      \boxed{\displaystyle
            \sup_y\ \mathbb E_Y\min_{z\in\mathcal Z_y}
                         \frac{\|z-Y\|_1}{m d}=o(1).}                 \tag{1}
~~~

The minimum over an empty set is infinity. One can use the bound $O(\eta^{1/4}+d^{-1})$ in (1). Thus all residue requests are feasible. For each request there is an available $z$ with

~~~math
       \sum_{i\in I}\mathop{\mathrm{dist}}\big((z_i-y_i)/m,\{0,-1\}\big)
           +\frac1m\sum_{i\notin I}|z_i|=o(d).                         \tag{2}
~~~

The stronger (1) also controls how often the choice between the two neighboring lifts must be changed from independent centered choices.

**Adversarial integer requests.** Let $0\le q<m$ be an integer. For every $v\in[-q,q]^I\cap\mathbb Z^I$, use $y=v\bmod m$. The expected number of sites on which $Y$ differs from $v$ is at most $qd/m$. On $I$ any disagreement between $Y$ and a lift in $\mathcal Z_y$ costs at least $m$ in absolute error. Thus simultaneously for every such $v$ there exists $z\in\mathcal Z_y$ agreeing with $v$ **exactly** on all but

~~~math
                qd/m + O(d\eta^{1/4}+1)
~~~

sites in $I$. In particular, if $q=o(m)$ this gives $o(d)$ exceptions even for signs chosen adversarially. The exceptional sites can depend on the request.

**Parity.** Take $m=2$. For **every** prescribed $T\subseteq I$, one can require $z$ odd on $T$ and even on $I\setminus T$. For independent fair signs on $T$, the expected minimum total absolute error from those signs extended by zero to the other positions is $o(d)$. Thus no requested nonzero coordinate is lost. The number of coefficients whose integer value differs from the signed prescription and the total magnitude of these differences are both $o(d)$ for a fraction $1-o(1)$ of the sign choices, uniformly in $T$.

### At the short fiber threshold

Take $n=2^j$, $N=2n$, and a minimizing multiplier at bit length $4n^2$ as in the [Abel test](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient). Take $d$ the degree of the lifted unit. Suppose $b=O((\ln j/j)^3)$, as would follow if growth failed with a finite limsup at the original squared-logarithm Abel scale. Then $N/d\to\infty$, $d\to\infty$ as in the [interval theorem](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#the-binary-replacement-theorem). For any fixed $0<\epsilon<1$ one may take

~~~math
     L=\lceil 20j\rceil,\qquad
     m=2^{\lfloor(1-\epsilon)\log_2 j\rfloor},\qquad
     s=\lceil d j^{-1-\epsilon/2}\rceil .
~~~

Indeed $\eta\ll (\ln j)^4 j^{-\epsilon}$ and $rLmb\ll (\ln j)^4 j^{-1-\epsilon}$. By taking $\epsilon$ half as large we can accommodate any deterministic integer request of magnitude at most $j^{1-\epsilon}$ with $o(d)$ exceptional sites. Both displacement equalities lift to the unit by the [norm bound](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#returning-to-the-two-outside-words). These are the actual integer power basis coefficients. The result leaves open whether one can eliminate all corrections, and whether there is uniform exponential growth.

## A comparison for sums of independent bits

For laws on a finite interval of integers let $W(A,B)$ denote the least $\mathbb E|A-B|$ over couplings. It obeys the triangle inequality by conditioning two couplings on their common variable. If $S$ is a sum of $h$ independent bits with probabilities $p_i$ and mean $\mu$, write $V=\sum_i(p_i-1/2)^2$. For a second such sum $S'$ of the same length,

~~~math
              W(S,S')\le V+V'+|\mu-\mu'|.                            \tag{3}
~~~

To prove this replace a pair of probabilities $p,q$ by two copies of $(p+q)/2$. In the law of the pair sum, mass $(p-q)^2/4$ moves from one to each of zero and two. The coupling cost is $(p-q)^2/2$ even after adding the other bits, using the same other bits. This equals the decrease in $V$. Repeatedly average a largest and a smallest probability. The squared range is summable, so the final law is binomial with parameter $\mu/h$, at total cost at most $V$ by continuity of the finite laws. Two binomials of the same length can be coupled using the same uniform random numbers in every trial at cost $|\mu-\mu'|$. This proves (3), including the trivial case $h=0$.

### Two product paths through the same row families

Consider $L$ independent random binary row laws on $[0,w)$ with $w=d-s$. Let $J$ be all row data. The expected entropy deficit in **bits** of each row from length $w$ is at most $D$. Independently shift every row through a uniform amount in $`\{0,\ldots,s\}`$, adding the shifts to $J$. Pad by zero to length $d$.

We construct two arrays, denoted by the superscripts $+$ and $-$. **Each array separately**, conditional on $J$, will have the product law of the shifted rows. For an arbitrary parity request $`a\in\{0,1\}^I`$ and independent fair signs $\sigma_i$ on $I$, the difference $Z$ of the two column-sum vectors will obey

~~~math
 \begin{aligned}
   \Pr(\exists i\in I:\ Z_i\not\equiv a_i\bmod 2\mid J)&\le B(J),
       \\ \mathbb E(\|Z-\sigma a\|_1\mid J)&\le A(J).
 \end{aligned}                                                        \tag{4}
~~~

Take $\sigma a$ zero outside $I$. The signs are generated in the coupling and are independent fair signs given $J$. The bounds $A,B$ are functions of the row data alone, **independent of the request**. For $D/(s+1)$ sufficiently small they satisfy, with $\tau=LD/d$,

~~~math
                 \mathbb E B\le 2d\,2^{-L},\qquad
                 \mathbb E A\ll d(\sqrt{\tau}+\tau).                  \tag{5}
~~~

### Conditional biases

Expose columns from left to right. At each column the marginal law on a side, given both past arrays, will consist of independent bits with the conditional probabilities of that side's rows given their own pasts. Padding zeros are ignored. The active positions in the sense of nonpadding are the same on both sides. For a single product path at this column write $p_l$ for these probabilities, $\delta_l=p_l-1/2$, and put

~~~math
              D_i(J)=\sum_l\mathbb E(\delta_l^2\mid J).
~~~

The conditional expectation here uses one array with its prescribed product law. By the entropy chain rule and the one-bit deficit inequality $1-h_2(p)\ge 2(p-1/2)^2/\ln2$,

~~~math
            \sum_i\mathbb E D_i(J)\ll LD,\qquad
            \mathbb E\delta_l^2\ll D/(s+1)\quad(i\in I).                \tag{6}
~~~

Indeed every row covers $I$, and for each fixed interior column the uniform shift averages over $s+1$ different coordinates of that row. At the given column put $\mu^\pm=\sum_l p_l^\pm$. Even though the two histories can be dependent,

~~~math
                   \mathbb E(|\mu^+-\mu^-|\mid J)
                                     \le2\sqrt{D_i(J)} .              \tag{7}
~~~

Subtract their common conditional mean and use independence of the row histories **within each array**. This is why the construction needs product laws on each side.

Outside $I$ couple the two column sums by (3), then sample the individual bits conditionally on their own sum on each side. By (7) this costs at most $2D_i(J)+2\sqrt{D_i(J)}$ in expected absolute error. The separate arrays retain their required conditional laws.

### Reserving one fair bit

At a column in $I$ try the rows in order, independently on each side given both pasts. A bit of probability $p_l$ can be drawn as the more likely value with probability $2|\delta_l|$ and as a fresh fair bit otherwise. Stop at the first fair component and reserve it without drawing its value. Let $k$ count the initial fixed values, calling $k=L$ a failure. On one product path define

~~~math
 \begin{aligned}
   \pi_i(J)&=\mathbb E\left(\prod_{l=1}^L 2|\delta_l|\ \middle|\ J\right),
   \\ t_i(J)&=\mathbb E\left(\sum_{v=1}^L\prod_{l=1}^v 2|\delta_l|\ \middle|\ J\right).
 \end{aligned}
~~~

These are the conditional failure probability and the expected value of $k$. By independence of the different rows under the unconditional single-array law and (6), for $u=C\sqrt{D/(s+1)}\le1/2$ with a suitable absolute $C$,

~~~math
                 \mathbb E\pi_i\le u^L,\qquad
                 \mathbb E t_i\le 2u .
~~~

If either side fails, complete the columns according to their separate conditional laws and generate an independent fair sign. Charge at most $L+1$ for absolute error. Otherwise couple the remaining two sums of length $L-1$ by (3), including the initial fixed bits in these sums. Write $V^\pm$ for the sum of squared biases on each side before the trials. Conditional on the trial outcomes, the respective squared bias sums for the remaining columns are at most $V^\pm+k^\pm/4$, and the new means differ from $\mu^\pm-1/2$ by at most $k^\pm+\sqrt{V^\pm}$. Indeed each fixed value changes the mean by at most one, and the reserved row had bias at most $\sqrt{V^\pm}$. Complete individual bits conditionally on the coupled sums.

Let $h$ be the difference of these sums. Generate a fresh independent sign $\sigma_i$. Give the reserved bits the same fair value if $h\equiv a_i\bmod 2$, and otherwise give them opposite values with difference $\sigma_i$. Each has the required fair marginal. The resulting parity is correct, and

~~~math
                   |Z_i-\sigma_i a_i|\le 3|h|
~~~

since there is no error at $h=0$. The separate product laws are preserved conditional on both pasts throughout. In particular one need never condition the pasts on success when bounding the total cost. Taking $\pi_i=t_i=0$ outside $I$, (3), (7) and Jensen's inequality prove (4) with

~~~math
 \begin{aligned}
       B(J)&=2\sum_i\pi_i(J),
       \\ A(J)&=C'\sum_i\left[D_i(J)+\sqrt{D_i(J)}+
                             t_i(J)+(L+1)\pi_i(J)\right] .
 \end{aligned}
~~~

Here $C'$ is absolute. For the sum over sites one can save the factor $d/(s+1)$ implicit in the pointwise estimate. In the bounds on $\pi_i,t_i$ keep the first factor $u_i=2\mathbb E|\delta_1|$ at its actual value, bounding only the other factors by $u$. Then

~~~math
          \sum_{i\in I}\mathbb E\left[t_i+(L+1)\pi_i\right]
                 \ll\sum_{i\in I} u_i\ll\sqrt{d D}.
~~~

Indeed $(L+1)u^{L-1}\ll1$, and the entropy chain rule on the first row bounds the sum of its expected squared biases by $O(D)$. Finally (6) gives $\sum_i \mathbb E\sqrt{D_i(J)}\ll\sqrt{dLD}$ by Cauchy–Schwarz. This proves (5).

## Producing the integer changes

Use $L$ rows at each level $0\le l<r$. Each such row uses $2^{l+1}-1$ disjoint pairs of colors. Start with twice as many pairs as the total required. Color the chunks

~~~math
              [2di,2di+d),\qquad 2\le |i|\le \lfloor N/(2d)\rfloor-1
~~~

independently and uniformly with the resulting $K\le8Lm$ colors. As in the [paired construction](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#producing-the-rows-from-the-outside-bits), put fresh fair bits on the chunks. For each pair use a fresh fair auxiliary binary word of width $w=d-s$ in the first color, and its complement in the second. In each color record both outside readings with the auxiliary reading added to each. Write $F$ for the family of auxiliary words feasible in the first color with their complements feasible in the second, preserving all four readings by replacements on the corresponding chunks. The [chunk estimate](prescribing-chosen-residues-with-disjoint-binary-replacements.md#independent-rows-with-room-for-translations) gives

~~~math
                       \mathbb E(w-\log_2 |F|)\ll K d b.
~~~

Fix a coloring attaining this bound on average over the pairs. As in the [construction with fewer colors](almost-linear-contraction-of-binary-projection-deficits.md#prescribing-actual-coefficients-with-fewer-colors), retain half of them with individual expected deficits bounded by twice the average. Allocate these pairs to rows. This selection depends only on expectations at the given coloring, so the rows are independent.

Take the uniform law on the ordinary integer sumset of all the families of a row. Each point lies in $[0,2^{l+1})^w$. Every difference of two points is realizable as a common outside displacement. Indeed, given summands $u,u'$ from a family, use $u$ in the first color and the complement of $u'$ in the second. Then the combined outside change on each side is the reading of $u'-u$. By the [binary sumset bound](../2026-12-18/quadratic-entropy-loss-for-integer-sums-and-short-shifts-at-every-small-modulus.md#sums-of-different-binary-families), the expected entropy deficit from $(l+1)w$ of each row is at most $C(l+1)Kdb$ bits.

Thus we have a common bound $D=C' r Lm d b$. In each row sample the lower $l$ bits of every coordinate according to its sumset law and condition on these bits. The expected entropy deficit of the remaining top binary row is at most $D$ by the chain rule. **A difference of top rows multiplied by $2^l$ is now the exact integer difference of two sumset points**, since there are no higher bits in that level.

Independently shift each retained row and its chunks by a uniform amount from zero through $s$. The shifted chunks stay disjoint in the outside intervals. Move the starting bits with their chunks and fill unused locations with independent fair bits. The starting words still have the required independent fair law conditional on the shifts. Include the sampled row data, lower digits, shifts and starting words in $J$.

Apply (4) separately at each level with the same bound $D$. The lower bound on $s+1$ makes $D/(s+1)$ sufficiently small. Write $A_l,B_l$ for the bounds at level $l$ and put

~~~math
             A=\frac1m\sum_{l\lt r} 2^l A_l,\qquad B=\sum_{l\lt r} B_l .
~~~

Since $\tau=L D/d\ll\eta$, (5) gives

~~~math
                  \mathbb E A\ll d\sqrt{\eta},\qquad
                  \mathbb E B\le 2rd\,2^{-L} .
~~~

With probability tending to one over $J$ we therefore have $A\le d\eta^{1/4}$ and $(L+1)B\le d^{-1}$ by Markov's inequality and the lower bound on $L$.

### Carries and the reference lift

Fix such data and any request $y$. At level $l$ prescribe as $a_i^l$ the bit at position $l$ of

~~~math
                     y_i-\sum_{h\lt l}2^h Z_i^h \pmod {2^{l+1}}
~~~

on $I$. Run (4) with fresh randomness, continuing even if a previous level failed. With conditional probability at least $1-B$ all requests succeed and

~~~math
                          z=\sum_{l\lt r} 2^l Z^l
~~~

belongs to $\mathcal Z_y$. Indeed each step fixes the next residual bit while preserving all lower bits. The chunks are disjoint across rows and levels, and $`\|Z^l\|_\infty\le L`$.

In parallel form an ideal sum $Y$ by the same residual rule, using the ideal earlier increments and replacing $Z_i^l$ by $\sigma_i^l$ times the ideal requested bit at that step. Outside $I$ set the ideal increments to zero. The signs are independent fair signs across positions and levels conditional on $J$. Hence the ideal coordinates are independent, have mean zero and magnitude strictly below $m$, and have the requested residues. This gives exactly the centered law in (1).

To control the carries let $E_l$ denote the actual partial sum minus the ideal one before step $l$. Let $G_l$ be the event that all steps before $l$ succeeded. Write $`a^{*,l}`$ for the ideal requested bits, taking both requests zero off $I$. On $G_l$ each entry of $E_l$ is divisible by $2^l$ on $I$. In particular if the two requested bits differ then $|(E_l)_i|\ge 2^l$. Thus conditional on any such past and $J$,

~~~math
          \mathbb E\|E_l+2^l\sigma^l(a^l-a^{*,l})\|_1=\|E_l\|_1 .
~~~

Indeed the two equally likely signs change the absolute value by opposite amounts wherever the requested bits differ. Add the actual error at this level by the triangle inequality and (4). Since $G_{l+1}\subseteq G_l$, we obtain

~~~math
       \mathbb E(1_{G_{l+1}}\|E_{l+1}\|_1\mid J)
         \le \mathbb E(1_{G_l}\|E_l\|_1\mid J)+2^l A_l.
~~~

Summing gives $`\mathbb E(1_{G_r}\|z-Y\|_1\mid J)\le m A`$.

On failed runs use any successful lift of $y$ instead. One exists because $B<1$, and its normalized error is at most $L+1$. The ideal law is unchanged. Taking expectations bounds the left side of (1) by $A/d+(L+1)B$ uniformly in the request, as required. Forgetting the auxiliary data preserves the probability bound for the two starting words.
