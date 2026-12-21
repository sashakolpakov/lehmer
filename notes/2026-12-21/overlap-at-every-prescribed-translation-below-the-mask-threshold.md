# Overlap at every prescribed translation below the mask threshold

## Uniformity in a fixed translation

Use powers $1,x,\ldots,x^{N-1}$. For a mask $A$ of positions write $\nu_A$ for the law of the sum of a uniform subset of $A$ **given the mask**. Its overlap at a translation $y$ is

~~~math
             O_y(A)=\sum_z\min(\nu_A(z),\nu_A(z-y)).
~~~

This is one minus the total variation distance. Adding positions increases overlap weakly by convolution. We use either of the following settings.

* At an odd prime $P$ take $n=\lceil\log_2 P\rceil$, $N\le n$ and $x$ of multiplicative order at least $n$. Use the field $\mathbb F_P$ and the [local cutoff](../2026-12-20/a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime)

~~~math
 \gamma=\min\big(\{1/100\}\cup
  \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
       \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod P\}\big),
~~~

where $P_\beta$ is the minimal polynomial.

* At a nontorsion algebraic unit $x$ use the field $\mathbb Q(x)$ and $\gamma=\ln M(x)$. The unit may vary. There is no degree condition on $N$.

Suppose $0<\sigma\le\gamma$, $\sigma\to0$ and $N\sigma\to\infty$. Put $`q_*=\sigma/\ln2`$. In particular one can take $\sigma=\ln M(x)$ in the second setting when the log Mahler measure tends to zero and $N\ln M(x)\to\infty$.

**Theorem.** For every fixed $0<\epsilon<1$, take an independent mask of density $`q\le(1-\epsilon)q_*`$ on any sublist of the $N$ positions. Then

~~~math
                  \boxed{\displaystyle
                     \sup_{y\ne0}\mathbb E O_y(A)=o(1).}              \tag{1}
~~~

The same holds for a uniform $k$-set on the whole interval with $`k\le(1-\epsilon)Nq_*`$. The translation may vary with the input and must be chosen before seeing the mask. In the prime setting it can be any nonzero residue. The [linear estimate for a prescribed translation](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) alone gives only a constant bound when both the expected mask size and the additive dimension are comparable to $N\sigma$.

We first justify the entropy input on $2N$ sites, then prove a bound for sums with several arbitrary nonzero multipliers. The last section uses (1) to compare two dependent random masks even when success is very rare.

## Sparse probes on the doubled interval

Write $m=2N$, $M=m\sigma$. For each fixed $\eta>0$ on a further subsequence of every subsequence there is $L>0$ with the following property. For every sufficiently small fixed $\delta>0$, put $p=e^{-L/\delta}$. At each position $i$ of any subset $I\subseteq[0,m)$ offer the signed power $\pm x^i$ independently with probability $\delta\sigma/p$, with signs fixed in advance. Given the offers $D$, add each offered value with independent probability $p$ to form $Y$. Uniformly in $I$ and the signs,

~~~math
                  \mathsf H(Y\mid D)\ge(1-\eta)\sigma|I|-o(M).        \tag{2}
~~~

Here and below entropy is in nats. For units with $H=\ln M(x)\to0$, this follows from [sparse entropy with offers](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound). To see the scaling, use Poisson offers first and pool $b=\lfloor H/\sigma\rfloor$ copies. The pooled rate is at least $(\delta/2)H/p$ and the conditional law of the sum needs only the pooled counts. Take $L=2L_0$ for the constant $L_0$ of that theorem at parameter $\delta/2$. Conditional entropy increases on adding independent offers, and the pooled entropy is at most $b$ times the one-copy entropy. Since $H/b\ge\sigma$, this gives (2). Coupling Poisson and Bernoulli offers costs $O_{\delta,p}(m\sigma^2)=o(M)$ in entropy by charging $\ln2$ per unmatched coin.

If instead all sublists $J$ in the doubled interval have log binary support at least $c|J|$ for a fixed $c>0$, use $L=1$. By the [partition into dissociated sets](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) the expected number of signed zero words on the offers, including the zero word, is at most $\exp(O_c(m(\delta\sigma/p)^2))$. Indeed this count averaged over offers is the character integral of the product of $1+2(\delta\sigma/p)\Re\chi(x^i)$, over the sites of $I$. The partition argument applies also with Haar characters of the additive order in the unit setting. Each binary fiber has size at most the count by subtraction of one word. By Jensen the entropy loss is $o(M)$, while the expected input entropy is at least $|I|(\delta\sigma/p)p\ln(1/p)=\sigma|I|$. This case includes units with $H$ bounded away from zero, by the [interval lower bound](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) and its [extension to every shape](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#transferring-the-linear-rate-to-arbitrary-shapes).

### Why the prime cutoff works up to twice the bit length

At a prime, let $\rho$ be the minimum log binary support per position over nonempty subsets of $[0,n)$. Pass to a subsequence where $\rho$ converges. If it stays positive, every sublist of $[0,2n)$ has log support at least $\rho/2$ times its size by keeping its larger half in the split at $n$.

Otherwise $\rho\to0$. We detail the change to the [common lift proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) to allow $m>n$. Use its notation $C_s(J)$ for the minimum log determinant plus $s$ times codimension over sublattices of the integral kernel, $M_s(J)$ for the largest minimizing lattice, and $D_s(J)$ for its codimension. A width denotes an initial interval. With $I_0$ attaining $\rho$ and $a=\ln\sqrt2$, that proof gives

~~~math
 \begin{aligned}
       C_a(I_0)&\le48\rho |I_0|,\qquad
       b=C_a(n)/n\le96\rho,\qquad
       D_a(2n)\le4nb/\ln(1/b),
       \\ t&=\ln(1/b)/(16b),\qquad C_t(2n)\le2nb+n/4 .
 \end{aligned}
~~~

Now $C_t(4n)\le4nb+n/2<\ln P$ by subadditivity for large $n$. Thus $M_t(4n)$ is saturated in the ambient integer lattice. The [shift and gcd argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) applied at widths $2n,4n$ supplies a primitive irreducible common factor of $M_t(2n)$ vanishing at $x$ modulo $P$. Its degree is at most $D_t(2n)\le D_a(2n)=o(n)$, eventually at most $n/20$. By nesting it divides every row of the padded $M_a(I_0)$, of rank $r\ge(1-48\rho/a)|I_0|$. The echelon bound in that proof gives log measure at most $48\rho|I_0|/r=o(1)$. The factor has unit extreme coefficients since it does not vanish at zero and its measure is below two. A cyclotomic factor would have order at least $n$ and give log determinant at least $r(\ln2)/3$ on $M_a(I_0)$ by the cycle bound there, impossible.

The resulting unit $\beta$ satisfies $\sigma\le\gamma\le\ln M(\beta)\to0$. By the same projection estimate at width $2n$, each binary fiber at the prime on any $J\subseteq[0,2n)$ gives at most $\exp(40te^{-2t}|J|)$ readings at $\beta$. Fixed signs only complement bits. Given the offered sites, transfer (2) from the unit, losing at most $40te^{-2t}m\delta\sigma/p=o(M)$ in expectation. This proves (2) in all cases.

## Several prescribed multipliers on one random list

Fix finitely many colours $a$ with fixed positive probabilities $\pi_a$ summing to one. For each colour choose a nonzero field element $c_a$ arbitrarily before sampling. Take a uniform $k$-subset of $[0,m)$ and colour its sites independently with law $\pi$. Denote the coloured set by $U$. At each site of colour $a$ use a fair bit with weight $c_a x^i$, independently, and denote by $h(U)$ the entropy of the sum for that coloured set.

For $k/M\to\lambda\in(0,\infty)$ we claim

~~~math
               \boxed{\displaystyle
                \mathbb E h(U)\ge\min(k\ln2,M)-o(M).}                 \tag{3}
~~~

In fact the probability of falling below the minimum by any fixed positive multiple of $M$ is exponentially small in $M$. The important point is that the field elements can vary without a bound on their size or on the number of powers needed to represent them.

To prove both assertions, we can condition $U$ on any family of probability $e^{-o(M)}$ and prove (3) for that law. Give the sites a uniform order. Given $U$, sample a sum from its original law, then draw two independent uniform bit lists $B,B'$ from that sum's fiber. Each list has the original product law given $U$. The exchangeable word $W$ has letters $(i,a,B_i,B'_i)$ with values $(B_i-B'_i)c_a x^i$ summing to zero. Its projection $W_0$ keeps the positions and colours. Then

~~~math
 \begin{aligned}
    \mathsf H(W)&=\mathsf H(W_0)+2k\ln2-\mathbb E h(U),
    \\ \mathsf H(W_0)&=k(\ln m+\mathsf H(\pi))+o(k).
 \end{aligned}                                                       \tag{4}
~~~

Indeed the divergence of $W_0$ from $k$ independent uniform positions with colours $\pi$ is $o(k)$, since requiring distinct positions costs $O(k^2/m)=o(k)$ and the family restriction costs $o(k)$. Its one-letter marginal therefore differs by $o(1)$ in total variation from the reference by subadditivity of entropy and Pinsker. The colour log weights are bounded, giving the second identity.

Take a prefix $A$ of length $b$ and a following block $D_0$ of length $l$ with $b+l\le k/2$, $b\le\kappa l$ and $\theta=l/M$ bounded below for fixed small $\kappa>0$, so next-letter conditional entropy drops by at most $\kappa$ through the block. As in the [exchangeable block argument](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber), these entropies decrease by exchangeability and lie between $\ln m-O(1)$ and $\ln m+O(1)$ through half the word by (4). Use more than this bounded variation divided by $\kappa$ successive intervals with endpoints growing by a factor greater than $1+1/\kappa$.

Let $P_A$ be the next-letter law given the prefix, and $Z$ the block sum. Both the block and the suffix determine $Z$ given $A$. Consequently

~~~math
           \mathsf H(W)\le k\,\mathbb E\mathsf H(P_A)
                                  -\mathsf H(Z\mid A)+O(b),           \tag{5}
~~~

by subtracting at least the entropy of $Z$ as conditional mutual information. In particular $\mathsf H(Z\mid A)=O(M)$.

For fixed small $\alpha>0$ let $I_a$ consist of the sites with some letter of colour $a$ and unequal bits having $P_A$-mass at least $\alpha/m$. Put $u=\mathbb E\max_a |I_a|/m$. We have

~~~math
 \mathbb E\mathsf H(P_A)\le
    \ln m+\mathsf H(\pi)+(1+u)\ln2
                   +O(\sqrt\kappa+\alpha\ln(1/\alpha))+o(1).          \tag{6}
~~~

In fact, given the full prefix, the expected divergence of the remaining positions and colours from their product reference is at most $o(k)+2b\ln2$. Conditioning on the prefix sites and colours uses the chain rule for divergence, and giving its bits costs at most $2b\ln2$ more. By exchangeability, subadditivity and Pinsker the position and colour marginal of $P_A$ has expected distance $O(\sqrt\kappa)+o(1)$ from the reference. This bounds its entropy above by using the reference log weights. The first bit costs at most $\ln2$. The second costs at most $\ln2$ on $i\in I_a$, whose expected mass is at most $\mathbb E\sum_a\pi_a |I_a|/m+O(\sqrt\kappa)+o(1)$. Off those sites only a total mass $O(\alpha)$ can have unequal bits. Recording that exceptional flag gives (6).

The block entropy satisfies, for any prescribed tolerance $\zeta>0$ and suitably chosen parameters,

~~~math
                         \mathsf H(Z\mid A)\ge Mu-\zeta M.            \tag{7}
~~~

Here we use only **one colour per prefix**. Choose a colour attaining $\max_a |I_a|$, then one qualifying unequal-bit letter per site of that colour. The [independent probe comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) applies to these letters. Their values have the form $\pm c_a x^i$, all with the same multiplier given $A$. Division by that multiplier preserves the entropy of their probes, so (2) gives conditional probe entropy at least $(1-\eta)Mu-o(M)$.

For clarity, the comparison bounds this probe entropy above by

~~~math
     \mathsf H(Z\mid A)+M\left[\kappa\theta+
          O\left(\frac1\alpha
              \left(\frac{\delta}{\theta}+L\sqrt\kappa\right)\right)
          +o(1)\right].
~~~

Indeed the dummy-slot estimate (5) there uses the entropy drop and gives entropy at most $\mathsf H(Z\mid A)+\kappa l+\ln(l+1)=O(M)$ for the thinned block. This suffices in (7) there. Its coin estimate (9) bounds the sum of insertion costs over the chosen letters by $O((mp/\alpha)(1/\theta+\ln(1/p)(\sqrt\kappa+O(l^{-1/2}))))$. Multiply by the offer probability $\delta\sigma/p$, using independent Bernoulli offers, and use $\delta\ln(1/p)=L$. These comparison steps allow arbitrary group values. Choose $\eta$ small first, obtain $L$ on the extracted subsequence, then take $\kappa$ small at fixed $\alpha,L$ and finally $\delta$ small at fixed lower bound on $\theta$. This proves (7).

Combining (4)–(7) gives

~~~math
                  \mathbb E h(U)\ge(1-u)k\ln2+uM-o(M)
~~~

with arbitrarily small relative losses by first taking $\alpha,\zeta$ small and then the other parameters as above. The bound by the minimum is independent of $u$. The proof works on a further subsequence of any hypothetical violating subsequence. Conditioning on a lower-tail family of probability $e^{-o(M)}$ would contradict this bound, proving also the exponential assertion.

## Putting the translation in the second colour

Fix $`q=(1-\epsilon)q_*`$ and $`q'=\epsilon q_*/2`$. On $[0,m)$ take two independent masks $A_1,A_2$ of densities $q,q'$ with multipliers $1,y$ respectively. Given the masks use independent fair bits, also at positions used twice. The expected entropy deficit of the sum from $(|A_1|+|A_2|)\ln2$ is $o(M)$. Indeed after dropping sites used twice the remaining sites have independent colours given the uncoloured set, with probabilities proportional to $q(1-q')$ and $q'(1-q)$. These probabilities tend to fixed positive limits. Coupling to their limits costs $o(M)$ in expected entropy since changing one coefficient costs at most $\ln2$ by conditioning on its bit. The number of retained sites divided by $M$ tends in probability to $(1-\epsilon/2)/\ln2$, so (3) applies by conditioning on the size. Sizes outside any fixed neighbourhood have exponentially small probability by the binomial bound, and the sizes divided by $M$ have bounded second moments. The expected number of double sites is $mqq'=o(M)$.

Now add the bits of $A_2$ after those of $A_1$. A new fair bit translating the current noise law by $v$ costs at most $(1-O_v)\ln2$ in entropy gain, by the [common mass bound](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation). Further noise only increases overlap. Thus the expected deficit is at least

~~~math
        q'\ln2\sum_{j=0}^{N-1}\mathbb E O_{yx^j}(A_1)
                       \ge q'N\ln2\,\mathbb E O_y(A).
~~~

For the last step, restrict the first mask to the original sublist shifted by $j$ and divide by $x^j$. Since $q'N\ln2=\epsilon M/4$, this proves (1) uniformly. Smaller densities follow by monotonicity. For the uniform $k$-set use the independent mask at density $`(1-\epsilon/2)q_*`$, whose size is at least $k$ with probability tending to one. Couple by taking its size independently of a uniform permutation.

## Finite changes and dependent masks

Let $S$ be any preassigned set of at most $r$ positions, $r$ fixed. Uniformly for $y\ne0$ and the independent masks in (1),

~~~math
             \mathbb E\big[O_y(A\cup S)-O_y(S)\big]=o(1).             \tag{8}
~~~

Indeed cancel the common atoms of $\nu_S$ and its translate. The remaining measures have disjoint supports, each a sum of at most $2^r$ atoms counting multiplicity. After convolution with $\nu_{A\setminus S}$, bound their overlap by the sum over pairs as in the [forcing estimate](short-deterministic-masks-and-the-early-tail.md#forcing-positions-in-an-independent-mask). Each shift is nonzero and prescribed, so (1) applies.

On the given sublist suppose the smallest number $w$ of positions reaching overlap $1/2$ at $y$ tends to infinity, allowing $w=\infty$ if unattainable. This follows, for example, when the minimum size of a signed representation of $y$ on that sublist tends to infinity. Let $`f(A)=\mathbf1_{\{O_y(A)\ge1/2\}}`$ and $F(q)=\mathbb E_q f$. In the full range $`0<q\le(1-\epsilon)q_*`$,

~~~math
            \frac{qF'(q)}{F(q)}\longrightarrow\infty
                            \qquad\text{whenever }F(q)>0.             \tag{9}
~~~

In particular $F(aq)=o(F(q))$ for any fixed $0<a<1$, by integration. If $A'$ independently refreshes each membership bit of $A$ with any fixed positive probability, drawing a fresh bit of the same bias when it does, then

~~~math
              \boxed{\displaystyle
                \Pr(f(A')=1\mid f(A)=1)=o(1)}                         \tag{10}
~~~

whenever the conditioning event is nonempty.

To prove these statements fix $r\ge1$. Eventually $w>r$, so forcing any $r$ or fewer sites starts with overlap below $1/2$ by at least $2^{-r}$. By (8) every such forced success probability is $o(1)$. The [global Fourier bound and influence identity](short-deterministic-masks-and-the-early-tail.md#integrating-the-influence-bound) therefore give

~~~math
       \sum_{|U|\le r}\widehat f_q(U)^2=o(F(q)),\qquad
       q(1-q)F'(q)=\sum_U |U|\,\widehat f_q(U)^2 .
~~~

In the global bound one can take the parameter to be twice the largest forced probability including the empty set, when $F(q)>0$. The derivative ratio is at least $(r+1)(1-o(1))$. For the second assertion write $t<1$ for the probability of leaving a bit unchanged without refreshing it. The normalized centered coordinates of the two masks have correlation $t$ at matching sites and are independent across sites. Hence

~~~math
          \mathbb E[f(A)f(A')]=\sum_U t^{|U|}\widehat f_q(U)^2
                       \le (o(1)+t^{r+1})F(q).
~~~

Let $r$ increase after the input limit to obtain (9) and (10).

The second event may even test a different multiplier. Let $B$ be another independent-coordinate mask, possibly at a different density in $(0,1)$. Match sites of $A$ to sites of $B$ by a fixed partial bijection, for example a shift. Allow dependence within each matched pair, of absolute correlation at most a fixed $t<1$, taking the pairs and remaining singletons independently. For any indicator $g(B)$ of probability $G>0$,

~~~math
                \mathbb E[f(A)g(B)]=o\big(\sqrt{F(q)G}\big).
~~~

Indeed in the product expansions only corresponding sets of matched sites survive. Each degree $j$ term acquires a product of correlations bounded in modulus by $t^j$. By Cauchy–Schwarz, degrees up to $r$ cost $o(\sqrt{F(q)G})$ and higher degrees cost at most $t^{r+1}\sqrt{F(q)G}$. In particular if $G=O(F(q))$, conditioning on success of $f$ leaves probability $o(1)$ for success of $g$.
