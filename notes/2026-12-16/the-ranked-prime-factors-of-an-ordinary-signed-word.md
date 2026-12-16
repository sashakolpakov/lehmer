# The ranked prime factors of an ordinary signed word

Let $P$ be the minimal polynomial of a fixed nontorsion algebraic unit $\alpha$ of degree $d$, with $0<H=\ln M(P)<(\ln2)/3$. Take $j=3^k$ and a polynomial $R$ with a sign at every one of the $j$ sites. Its absolute resultant $Z=|N_{\mathbb Q(\alpha)/\mathbb Q}R(\alpha)|$ lies between one and $e^{T_j}$, where $T_j=jH+d\ln j$. Rank the rational prime factors of $Z$ with multiplicity, take their logarithms, divide by $T_j$ and pad with zeros. Write $V_j$ for this decreasing random sequence. [The norm bounds and the fair-word largest-prime law](large-prime-factors-of-signed-words-at-their-first-three-power-return.md)

At **every fixed Salem number** in the indicated range, one can sample ordinary signed words so that $V_j$ converges in distribution to the Poisson–Dirichlet law $\mathrm{PD}(1)$. At the even positions sample uniformly among their distinct signed values in $\mathbb Z[\alpha]$ and choose a word representing the value. Do the same independently at the odd positions. This specifies how repeated representations are weighted. It yields the exact growth rate
~~~math
       \lim_{k\to\infty}\frac1{3^k}\ln\max_{R}P^+(|\operatorname{Res}(P,R)|)=H,       \tag{1}
~~~
where the maximum uses ordinary sign words of length $3^k$ and $P^+(1)=1$.

With **independent fair signs at every site**, the same ranked law holds in the iterated small-measure limit in arbitrary signature. Precisely, for every sequence of units $P_i$ with $H_i\to0$ and every bounded continuous function $F$ of finitely many ranked coordinates,
~~~math
  \lim_{i\to\infty}\limsup_{k\to\infty}
    |\mathbb E F(V_{3^k}(P_i))-\mathbb E_{\mathrm{PD}(1)}F|=0 .         \tag{2}
~~~
This implication makes no assertion that a sequence with $H_i\to0$ exists. Both normalizations $T_j$ and $jH$ give the same limits in (1) and (2).

For comparison, sum any growing number $l_j$ of independent signed words coefficientwise, with $\ln l_j=o(j)$. For **every fixed nontorsion unit** the ranked law of the norm is then $\mathrm{PD}(1)$ as $j\to\infty$, with arbitrary integer widths and without a measure cutoff. Normalize by $jH+d\ln(j l_j)$ and assign the empty factor list when the norm is zero. In this variant the coefficients can have magnitude greater than one.

The law $\mathrm{PD}(1)$ can be constructed by repeatedly breaking off a uniform fraction of the remaining unit interval and sorting the resulting lengths. In particular a part lies in $[a,b]\subset(1/2,1)$ with probability $\ln(b/a)$. For (1), take any such interval with $a$ arbitrarily close to one. A positive limiting probability supplies a word there at every sufficiently large width, and the norm gives the opposite inequality.

For the Salem maximum the sharper numerator is $jH+(d-2)\ln j+O_P(1)$ by the full-support estimate at the critical width. [Largest prime at one exact level](the-prime-average-of-the-reciprocal-three-power-level.md#the-largest-prime-at-one-exact-level-for-a-salem-source)

## Two ways to obtain the required collision estimate

For a real Salem number $\alpha>1$ in the stated range, $1<\beta=\alpha^2<2$. The length-$h$ binary sums at $\beta$ have cardinality at least $\beta^h$. Indeed, adding the real interval $[0,1]$ to the length-$h$ support covers $[0,1+\sum_{i<h}\beta^i]$ because at each step the offset $\beta^i$ is at most $1+\sum_{t<i}\beta^t$. The length of the covered interval is at least $\beta^h$. An affine change to signed digits preserves cardinality. The even and odd strips have $j/2+O(1)$ positions each. A uniform draw among the distinct native values of either strip has collision probability at most $\exp(-jH+O_P(1))$ since $H=\ln\alpha$. In fact this sampling proof works for any source at which both native strip supports have at least $\exp(jH-o(j))$ distinct values.

For independent fair bits at small $H$, the disjoint-strip estimate gives an even number $r$ of independent strips. Each strip law convolved $r/2$ times has collision probability at most $\exp(-jL+O_P(1))$ with $L=H(1-Ce^{-c/H})$ and absolute $c,C>0$. In the Salem sampling above take $r=2$ and $L=H$. In both constructions every convolution used is supported in a rectangle in the embedding space with volume parameter $\exp(jH+o_P(j))$. [Fair-word strip estimate (4)](large-prime-factors-of-signed-words-at-their-first-three-power-return.md#a-wider-band-for-the-ordinary-fair-word)

For the third assertion put $m=\lfloor l_j/2\rfloor$. The absolute Fourier transform of the sum is bounded by the squared absolute transform of the $m$-fold convolution of one word. Its native collision probability is bounded by
~~~math
 \left[e^{-H}\frac{\Theta(m e^{-2H}/2)}{\Theta(m/2)}\right]^j
                 =\exp(-jH+o_P(j)),
 \qquad \Theta(v)=\sum_{h\in\mathbb Z}e^{-2\pi^2v h^2}.
~~~
The convolution has rectangle volume parameter at most $(Cj l_j)^d e^{jH}$. Take $L=H$ here. The probability of a native zero is at most $\exp(-jH+o_P(j))$ by splitting the sum into $m$ and $l_j-m$ words and using Cauchy–Schwarz. [Gaussian collision estimate (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#full-coverage-from-two-independent-parts-of-the-same-word)

## Simultaneous divisibility at several rational primes

Let $K=\mathbb Q(\alpha)$ and $\mathcal O$ be its ring of integers. Fix pairwise disjoint closed intervals $[a_i,b_i]\subset(0,1)$ with positive length. Write $T$ for the applicable normalization. Sum over tuples $(\mathfrak p_i)$ of degree-one prime ideals of $\mathcal O$ with $\ln N\mathfrak p_i/T\in[a_i,b_i]$. The residue characteristics are distinct. If
~~~math
             \min_i a_i>1-L/H,\qquad \sum_i b_i<L/H,                  \tag{3}
~~~
then the expected number of these tuples dividing the sampled nonzero value $R(\alpha)$ tends to $\prod_i\ln(b_i/a_i)$. This statement counts prime ideals. A rational prime factor of the norm is counted with its full valuation in $V_j$, giving at least the prime-ideal counts in each interval.

To prove this, expand the joint divisibility indicator by additive characters of $\mathcal O/\prod_i\mathfrak p_i$. The terms in which all characters are trivial sum to the product of the harmonic prime-ideal sums in the bands. These tend to the indicated product by Mertens' theorem, since residue degrees greater than one give a convergent reciprocal sum. In every other term take the product $\mathfrak a$ of the prime ideals at which the character is nontrivial. The character has annihilator exactly $\mathfrak a$. The sums of reciprocals for the unused prime factors remain bounded. For a fixed set of active bands, their disjointness recovers the tuple of active ideals from $\mathfrak a$.

The rectangular large sieve at norms $X\le N\mathfrak a<2X$ still applies to all the primitive additive characters in this sum. Different annihilators give distinct characters on $\mathcal O$. For two inequivalent frequencies at $\mathfrak a,\mathfrak b$ every representative of their difference is a nonzero element of $\mathfrak D^{-1}(\mathfrak a\mathfrak b)^{-1}$, where $\mathfrak D$ is the different. Its absolute norm is at least $(4|\Delta_K|X^2)^{-1}$. This is precisely the separation used in the rectangular sieve proof. Its squared-transform bound is $O_K(X^2+V)$ times the native collision probability for a law in a rectangle of volume parameter $V$. [Large-sieve separation argument](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve) · [Huxley, the large sieve in algebraic number fields](https://doi.org/10.1112/S0025579300002540)

Fourier inversion gives each primitive term on this dyad a weight at most $1/X$ after the unused reciprocals are summed. Hölder with the $r$ strips, or the squared-transform bound for the many-copy law, now bounds the absolute total on the dyad, up to a factor depending on the fixed bands and $P$, by
~~~math
            \left(X+e^{jH+o_P(j)}/X\right)e^{-jL+o_P(j)} .
~~~
Every active product has log norm between $(\min a_i)T$ and $(\sum b_i)T$. By (3) the dyad error is exponentially small in $j$ and there are $O_P(j)$ dyads. For the many-copy sampling, zero values would have satisfied every divisibility test. The total number of tuples is at most $\exp((\sum b_i)T+o_P(j))$ by counting rational primes and their at most $d$ lifts each. Multiplying by the zero probability above gives $o(1)$. This proves the joint estimate with zeros removed.

## Recovering the ranked distribution

In every sampling the normalized sum of log factors is at most one. The Arratia–Kochman–Miller criterion requires, for each finite family of disjoint bands with $\sum b_i<1$, a lower limit of $\prod_i\ln(b_i/a_i)$ for the expected product of their counts, with multiplicities. The prime-ideal estimates give this lower bound. For $L=H$ every family qualifies, proving the fixed-source convergence in the first and third assertions. [Arratia, Kochman and Miller, Lemma 2](https://arxiv.org/pdf/1401.1555#page=5)

For (2), along a sequence with $H_i\to0$ each fixed family eventually satisfies (3). To justify the iterated limit, a violation for one test function would leave a subsequence of sources and arbitrarily large widths at each source on which its expectation stays separated from its proposed limit. Choose widths from those violations sufficiently large to enforce the lower bounds, within a vanishing error, for a growing list of rational band families satisfying (3). The list can grow slowly enough to exhaust all such families since $L/H_i\to1$. Rational inner intervals give the criterion for real intervals. The ranked sequences along this diagonal must then converge to $\mathrm{PD}(1)$, a contradiction. This does not supply a rate of convergence uniform in the source degree.
