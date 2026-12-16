# Sieving ordinary binary endpoints for large prime ideal factors

Fix a nontorsion algebraic unit $\alpha$ with $0<H=\log M(\alpha)<\log 2$. Write $F=\mathbb Q(\alpha)$, let $\mathcal O$ be its ring of integers and let $R=\mathbb Z[\alpha]$. The fair binary word of width $m$ is $W_m=\sum_{j=0}^{m-1}B_j\alpha^j$ for independent bits of probabilities $1/2,1/2$. For an independent copy $W_m'$ set

~~~math
 h=\tfrac12(1-e^{-2H}),\qquad
 s=\lim_{m\to\infty}-m^{-1}\log\Pr(W_m=W_m').
~~~

Write $\psi(v)=((1+v)\log(1+v)+(1-v)\log(1-v))/2$ and put $t=\psi(\sqrt{1-e^{-4H}})/2$. Use the exponent $\Lambda=s/2$ if $t\le H/2$, and $\Lambda=\max(s/2,t)$ otherwise. For every fixed $0<\gamma<\Lambda/2$, a proportion $\gg_{\alpha,\gamma}1/m$ of all binary words have absolute field norm greater than one, squarefree, and **free of rational prime divisors below $e^{\gamma m}$**. The packing argument below gives at least $\exp((\gamma h/H-o(1))m)$ distinct ordinary endpoints with pairwise coprime norms of this kind.

One may choose $\gamma$ so that each norm has at most $\lfloor2H/\Lambda\rfloor$ prime factors. In particular **two rational prime factors suffice for $M(\alpha)\le4/3$**, including the degree-ten Lehmer unit, and seven suffice throughout $1<M(\alpha)<2$. These conclusions hold for words of every sufficiently large width for each fixed source. The estimates count labeled binary words with their original fair probabilities.

There is also a consequence in a single prime field. At every scalar reduction of $\alpha$ on a density-one set of primes, the first $O_\alpha(\log\log p)$ powers already have an ordinary subset sum that is a primitive root of $\mathbb F_p$. The same set of endpoints meets **every multiplicative translate** of the primitive roots, using just the words with squarefree ideals and the bounded number of factors above.

## Distribution in squarefree ideal moduli

The largest native atom is at most $e^{-hm}$ at every width. This gives $s\ge h$. The limit defining $s$ exists since matching on two independent consecutive blocks suffices for a full match. The embedding box gives $s\le H$, since it contains at most $\exp(Hm+O_\alpha(\log(2m)))$ algebraic integers of the word set by packing. In particular $h/H>1/2$ throughout the stated range, since $(1-e^{-2H})/(2H)$ is decreasing and its value at $\log 2$ exceeds $1/2$. [Finite native atom inequality](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Box estimates and collision rates](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#the-centered-multiplicative-moments)

Choose a fixed integer $b\ge2$ divisible by $[\mathcal O:R]$, so $b\mathcal O\subset R$. Let $E$ be the event $W_m\equiv1\bmod b\mathcal O$ and put $\beta=1/[R:b\mathcal O]$. For every fixed $0<\lambda<s/2$ and every $A>0$, the following sum tends to zero faster than the indicated inverse power:

~~~math
 \sum_{\substack{N I\le e^{\lambda m}\\ I\ {\rm squarefree},\ (I,b)=1}}
 \left|\Pr(E,\ W_m\in I)-\frac{\beta}{NI}\right|
 \ll_{\alpha,\lambda,A}m^{-A}. \tag{1}
~~~

Here the contribution of the trivial conductor needs to be handled with its factor $1/NI$. Modulo $b\mathcal O$, the law on the image $R/b\mathcal O$ has relative error smaller than any power of $1/m$. More generally this holds for its joint image with every modulus of norm at most $m^K$ for fixed $K$. Indeed the fixed-source all-ideal pointwise mixing estimate in the order $R$ gives relative error $m^{-B}$ once the number of bits exceeds $O_\alpha(\log(2Q)(\log\log(3Q)+B\log m))$ for a joint image of size $Q$. We may choose $B$ arbitrarily large. Outside $b$ the map $R\to\mathcal O/I$ is onto, since multiplication by $b$ is invertible there. The two images at $b$ and $I$ are independent as groups by the Chinese remainder theorem. [All-ideal pointwise estimate](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md)

Expand the condition at $b$ in its finitely many additive characters $\theta$ on $R/b\mathcal O$, and the condition at $I$ in additive characters of $\mathcal O/I$. Group the latter characters according to their exact conductor $J\mid I$. This is the annihilator ideal of the character, so every primitive character at $J$ occurs once. Write $\widehat\mu_m(\chi)=\mathbb E\chi(W_m)$. For a large conductor dyad $Q<NJ\le2Q$ the relevant sum, before accounting for multiples of $J$, is bounded by

~~~math
 \frac1Q\sum_{Q<NJ\le2Q}\ \sum_{\psi\ {\rm primitive\ at}\ J}
       |\widehat\mu_m(\theta\psi)|
 \ll_\alpha
 \left(Q+\frac{\exp(Hv+O_\alpha(\log(2v)))}{Q}\right)
 \exp(-sv+o_\alpha(v)),
 \quad v=\min\left(\lfloor m/2\rfloor,\lfloor2\log Q/H\rfloor\right).
 \tag{2}
~~~

To see this, take the first two blocks of $v$ bits. Remaining independent bits have Fourier modulus at most one. Cauchy–Schwarz separates the two blocks in the sum over primitive characters. Multiplication by $\alpha^v$ permutes the primitive characters at each $J$ and permutes the finite family of twists $\theta$. For each block the rectangular additive large sieve gives $(Q^2+V)\sum_w\Pr(W_v=w)^2$ up to a field constant. Here $V\le\exp(Hv+O_\alpha(\log(2v)))$ is the embedding box volume. Multiplying its coefficients by the fixed twist on $R$ preserves their squared mass. The rectangle bound works for **all distinct primitive ideal conductors** in the dyad. The representative of a difference of two distinct frequencies at $J,J'$ lies in the inverse different times $(JJ')^{-1}$, so its absolute norm is at least $(4|\operatorname{disc}F|Q^2)^{-1}$. This is exactly the separation in the rectangular sieve proof. [Rectangular sieve and separation argument](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve) · [Huxley's number-field large sieve](https://doi.org/10.1112/S0025579300002540)

The bound in (2) is $O(Q^{-\eta})$ for some $\eta>0$ throughout the growing dyads up to $e^{\lambda m}$. When $v=\lfloor2\log Q/H\rfloor$ the exponent of $Q$ is $1-2s/H+o(1)<0$. Otherwise $Q\ge e^{Hm/4-O_\alpha(1)}$ and $Q\le e^{\lambda m}$. The two terms then save an exponential in $m$ because $\lambda<s/2$ and $(H-s)/2<H/4$.

In the expansion at $I$ each conductor is weighted by $1/NI$. Summing this over the multiples of $J$ costs at most $O_\alpha((1+m)^{[F:\mathbb Q]})/NJ$, by bounding the sum of inverse ideal norms up to $e^{\lambda m}$ with the Dedekind zeta function at $1+1/m$. For $NJ>m^K$, sum (2) over dyads and choose $K$ large enough to absorb this cost and $m^A$. For $NJ\le m^K$, every nontrivial joint character has expectation $O(m^{-B})$ by the small-modulus estimate above, with only polynomially many ideals and characters to count. The trivial character contributes exactly $\beta/NI$. This proves (1).

### Increasing the level by interlacing the two blocks

When $t>H/2$, formula (1) also holds for every $\lambda<t$. Starting at $e=1$, double $e$ as long as $[\mathbb Q(\alpha^e):\mathbb Q(\alpha^{2e})]=2$. This terminates, giving $[F:\mathbb Q(\alpha^{2e})]=e$. The logarithmic Mahler measure of $\alpha^{2e}$ is $2H$ by the height formula, and $1,\alpha,\ldots,\alpha^{e-1}$ are independent over $\mathbb Q(\alpha^{2e})$. In a prefix of length $u$ rounded down to a multiple of $2e$, assign residues $0,\ldots,e-1$ modulo $2e$ to the first block and the other $e$ residues to the second. Their laws differ by multiplication by $\alpha^e$. The first is a sum of $e$ independent words at $\alpha^{2e}$ with coefficients $1,\ldots,\alpha^{e-1}$. Equality of two such sums requires equality in every component. Thus its squared mass is at most $\exp(-tu)$ by the native atom bound at $2H$. Each block fits the full embedding box of volume $\exp(Hu+O_\alpha(\log(2u)))$. [Field-degree argument and strip decomposition](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md)

Apply Cauchy–Schwarz and the same rectangular sieve with $u=\min(m,2\log Q/H)+O_\alpha(1)$ rounded down as above. The bound replacing (2) is $(Q+\exp(Hu+O_\alpha(\log(2u)))/Q)\exp(-tu)$ up to a fixed constant. Below $Q=e^{Hm/2}$ it saves a power since $2t/H>1$. Above that point the first term saves a power for $\lambda<t$ and the second does so because $H-t<H/2$. This proves (1) for all $\lambda<\Lambda$.

## Applying the linear sieve

Use the fair mass restricted to $E$, with local divisor densities $1/N\mathfrak q$ for prime ideals outside $b$. The condition at $b$ itself excludes every prime ideal over $b$ and the zero endpoint. The prime ideal Mertens theorem gives sieve dimension one and a product of order $1/\log z$ through norm $z$. Given $\gamma<\Lambda/2$, choose $2\gamma<\lambda<\Lambda$. The dimension-one lower linear sieve has a strictly positive lower function at every parameter greater than two. Its total remainder is bounded by the absolute remainder sum (1). It therefore gives mass $\gg_{\alpha,\gamma}1/m$ free of prime ideals below $z=e^{\gamma m}$. [Prime ideal Mertens theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/explicit-mertens-theorems-for-number-fields/969F21CD6A8BA66944D9CF1A99A8AC80) · [Lower linear sieve and its functions](https://www.math.fsu.edu/e-prints/archive/paper444.pdf#page=3)

One can apply the ordinary integer-indexed sieve here. Enumerate prime ideals outside $b$ in order of norm and label them successively with the rational primes $p_i$. By the prime ideal theorem $N\mathfrak q_i/p_i\to1$. For any $\epsilon>0$ a squarefree label product $d$ corresponds to an ideal of norm at most $C_{\alpha,\epsilon}d^{1+\epsilon}$. This follows by absorbing the finitely many exceptions to $N\mathfrak q_i\le p_i^{1+\epsilon}$ into the constant. Use integer sieve level $e^{\lambda' m}$ with $2\gamma<\lambda'<\lambda$ and $\epsilon$ small enough. Sieving the labels up to $2e^{\gamma m}$ includes all norms below $e^{\gamma m}$ for large $m$. The dimension-one Mertens product estimate for the label intervals also follows from the norm estimate: the effective upper and lower norm endpoints are at most $2z$ and at least $w/2$ in a label interval $[w,z)$ for large $w$. Its inverse product is at most $(\log z/\log w)(1+O_\alpha(1/\log w))$. This verifies the linear-sieve hypotheses including the needed margin at parameter two.

For squarefreeness we need one more estimate. Every nonzero word and every nonzero difference of two words of width $v$ has norm at most $\exp(Hv+O_\alpha(\log(2v)))$. Thus distinct native endpoints at width $v$ remain distinct modulo an ideal of norm $Q$ if this upper bound is less than $Q$. For $e^{\gamma m}\le Q\le \exp(Hm+O_\alpha(\log(2m)))$ choose $v=\min(m,\lfloor(\log Q-C_\alpha\log(2m))/H\rfloor)$, with $C_\alpha$ sufficiently large. Conditioning on the remaining bits gives, uniformly in the ideal and the residue $a$,

~~~math
              \Pr(W_m\equiv a\bmod I)\le e^{-hv}
                    \le Q^{-h/H}m^{O_\alpha(1)} .                 \tag{3}
~~~

Use (3) at $I=\mathfrak q^2$ for prime ideals $N\mathfrak q\ge e^{\gamma m}$ that could occur twice in a nonzero word. Summing their probabilities costs at most $m^{O_\alpha(1)}\sum_{N\mathfrak q\ge e^{\gamma m}}(N\mathfrak q)^{-2h/H}$, which decays exponentially since $2h/H>1$. Units have mass at most $m^{O_\alpha(1)}e^{-hm}$: their archimedean logarithms belong to a box of diameter $O_\alpha(m)$ in the unit lattice, with bounded torsion. Removing squares and units preserves the claimed lower bound.

Two further exclusions make the rational norm squarefree. In a norm dyad $[Q,2Q]$ there are $O_F(\sqrt Q)$ prime ideals of residue degree at least two, as their rational primes are at most $\sqrt{2Q}$. Using (3) and summing over $Q\ge e^{\gamma m}$ costs exponentially little fair mass since $h/H>1/2$. For two different degree-one prime ideals over the same rational prime $\ell$, their product has norm $\ell^2$ and there are $O_F(1)$ pairs per $\ell$. Applying (3) to those products costs exponentially little just as for square divisors. The remaining prime ideals consequently have distinct rational prime norms.

The factor count follows from $\log|N W_m|\le Hm+O_\alpha(\log(2m))$. Choose $\gamma<\Lambda/2$ sufficiently close to $\Lambda/2$ that $H/\gamma<\lfloor2H/\Lambda\rfloor+1$. Throughout $H<\log2$ the inequality $h/H>1/2$ gives $\lfloor4H/s\rfloor\le7$.

For the two-factor bound it suffices that $t/H>2/3$. Write $I(u)=\psi(\sqrt{1-e^{-2u}})$. Its derivative is $(1-v^2)\operatorname{arctanh}(v)/v$ at $v=\sqrt{1-e^{-2u}}$. This decreases in $v$, since its derivative there is $1/v-(1+1/v^2)\operatorname{arctanh}(v)<0$. Hence $I(u)/u$ is decreasing. At $u=2\log(4/3)$ put $w=1-e^{-2u}=175/256$. Integrating the positive series for $\operatorname{arctanh}$ gives $I(u)\ge w/2+w^2/12+w^3/30>7/18>(4/3)\log(4/3)$, where $\log(4/3)<7/24$ follows from the cubic Taylor upper bound. Thus $t/H=I(2H)/(2H)>2/3$ for $H\le\log(4/3)$.

For the packing, select a surviving value and delete all surviving values whose norms share any of its rational prime divisors. There are at most $O_{\alpha,\gamma}(1)$ prime ideals over those divisors per selection. By (3) they remove fair mass at most $m^{O_\alpha(1)}e^{-\gamma hm/H}$. Iteration proves the stated packing bound. Each selected element has a prime ideal with odd valuation absent from every other selected element, so the elements are independent in $F^\times/(F^\times)^2$.

The norm can also be required to exceed $e^{(m-1)H}m^{-C_\alpha}$ throughout this packing. At each embedding $\sigma$, divide the word by $\max(1,|\sigma\alpha|)^{m-1}$ in absolute value. For $|\sigma\alpha|\le1$, condition on all but the first $v=\lceil c\log m\rceil$ bits. For an expanding embedding, first reverse the word and use $\alpha^{-1}$ instead, with the same normalized absolute value. Two distinct native values of this free block are separated at $\sigma$ by at least $v^{-O_\alpha(1)}e^{-Hv}$, by the nonzero integral norm of their difference and the bounds at the other places. A disk of radius $m^{-C}$ therefore contains at most one such value for $C>Hc+2$ and large $m$. Its conditional probability is at most $e^{-hv}$. Choose $hc>3$ and take a union bound over the embeddings. The excluded probability is $O_\alpha(m^{-3})$, so the sieve and packing estimates persist. In the two-factor case the largest rational prime divisor is consequently at least $e^{(m-1)H/2}m^{-O_\alpha(1)}$.

## Prescribing quadratic characters in a single prime cycle

For each sufficiently large fixed $m$ take $J\ge\exp((\gamma h/H-o(1))m)$ words from the packing, and denote their zero-one polynomials by $P_1,\ldots,P_J$. For **every** assignment $\varepsilon_j\in\{1,-1\}$ a positive density of rational primes admit a scalar reduction $x$ of $\alpha$ with

~~~math
                 \left(\frac{P_j(x)}p\right)=\varepsilon_j
                 \qquad(1\le j\le J).
~~~

In fact take $K$ to be the normal closure of $F$. For large $m$ every prime in the selected norms is unramified in $K$, since the lower cutoff eventually exceeds all the fixed ramified primes. At a prime ideal of $F$ dividing $P_j(\alpha)$, every prime of $K$ above it still gives valuation one. All other selected elements have valuation zero there. Thus their square classes are independent even over $K$. The extension of $K$ by their square roots has group $(\mathbb Z/2)^J$. In its normal closure over $\mathbb Q$, the group fixing $K$ surjects onto this group. The lifts of the desired sign vector occupy fraction $2^{-J}$ of that subgroup. The conjugacy-invariant union of their conjugacy classes describes primes at which at least one marked root realizes the signs. Chebotarev gives relative density at least $2^{-J}$ among primes splitting completely in $K$. We discard the finitely many primes dividing any selected norm. Here $p$ tends to infinity **after** the width and sign vector have been fixed. The assertion below about primitive roots has the different quantifiers $m\asymp_\alpha\log\log p$. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

## Primitive roots at an ordinary prefix

Put $n=\lceil\log_2 p\rceil$, $b_0=\log 2$, and take $m=\lceil C_\alpha\log n\rceil$. On the dyad $2^{n-1}<p<2^n$ use the same native word law conditioned on the surviving squarefree nonunits above. The retained fair mass is $\gg_\alpha1/m$. Its normalized law $\nu$ has squared mass at most $\exp(-sm+o_\alpha(m))$, since conditioning costs at most a factor $O_\alpha(m^2)$ in the unconditioned squared mass. The full native partition at this width reduces injectively at every scalar root for all large $p$, by the difference norm bound.

Take $k=\lfloor2b_0n/(Hm)\rfloor$ independent draws from $\nu$, and write $L_0=\lfloor2H/\Lambda\rfloor$. A product has at most $kL_0$ prime ideal factors with multiplicity. There are at most $k^{kL_0}$ allocations among $k$ ordered factor ideals. Given each ideal, at most $m^{O_\alpha(1)}$ of its generators are endpoints, by the same unit-lattice bound applied to ratios of generators in the embedding box. Cauchy–Schwarz on each product fiber therefore bounds the squared mass of the product law by

~~~math
       \exp\big(-skm+ k L_0\log k+O_\alpha(k\log(2m))+o_\alpha(km)\big).
~~~

Its archimedean box volume is at most $\exp(2b_0n+o_\alpha(n))$. Apply the rectangular sieve to the product law over the degree-one primes in the dyad. Outside $o(2^n/n)$ rational primes, the sum of nontrivial multiplicative character moments at every scalar reduction is bounded by

~~~math
 \sum_{\chi\ne1}|\mathbb E_\nu\chi(W_m\bmod p)|^{2k}
 \le \exp\big(b_0n-skm+kL_0\log k+o_\alpha(n)\big).
~~~

Indeed the centered multiplicative energy of a nonzero law is bounded by the nonzero additive energy, by Parseval in the two groups. The sieve gives the latter after summing over the dyad, and Markov removes a vanishing prime fraction. [Centered multiplicative moment argument](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#the-centered-multiplicative-moments)

Since $s>H/2$, choosing $C_\alpha$ sufficiently large gives $\max_{\chi\ne1}|\mathbb E_\nu\chi|\le e^{-c_\alpha m}$ for some $c_\alpha>0$ independent of any further enlargement of $C_\alpha$. In fact after division by $2k$ the exponent per bit is at most $H/4-s/2+L_0/(2C_\alpha)+o_\alpha(1)$. On density-one primes $2^{\omega(p-1)}\le n^4$. Increase $C_\alpha$ so that $n^4e^{-c_\alpha m}=o(1)$. The character expansion of the primitive-root indicator then gives, uniformly for every $t\in\mathbb F_p^\times$,

~~~math
 \Pr_\nu(tW_m\bmod p\text{ is primitive})
       =(1+o_\alpha(1))\,\frac{\varphi(p-1)}{p-1}.
~~~

In the full fair law the simultaneous requirement of a surviving ideal and a primitive residue therefore has probability $\gg_\alpha\varphi(p-1)/(m(p-1))$. The asymptotic above is for the conditioned law. [Primitive-root character expansion and divisor bound](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#from-moments-to-generators-and-products)

At the full natural width the entire native partition still injects at all sufficiently large scalar primes, because $H<\log2$. Thus the pairwise coprime family also supplies distinct ordinary sums there. Its growth exponent depends on the source through $H$ and $s$. A positive exponent uniform as $H\downarrow0$ remains open.

One can combine the prefix theorem with the [multiplicative-index estimate](exponential-decay-from-a-divisor-of-the-multiplicative-index.md) to restrict the original finite-field problem. Fix any function $g(p)\to\infty$ and put $k_p=\min(n,\lceil g(p)\log\log p\rceil)$ and $a=\lfloor\log_2 n\rfloor$. It suffices to prove an absolute positive support exponent on density-one primes for the multipliers $x$ simultaneously satisfying all three conditions below.

1. The order of $x$ exceeds $\sqrt p$.
2. Its index has no divisor in $[\exp(Ca/(\log a)^2),n/a^3]$, with $C$ from the index estimate.
3. The ordinary subset sums on the first $k_p$ sites meet every multiplicative translate of the primitive roots.

Indeed if uniform growth fails, its fixed-source formulation supplies a unit with $H>0$ smaller than both $\log(6/5)$ and the proposed exponent per bit. Its natural-width support is at most $\exp(Hn+O_\alpha(\log n))$ at every reducing prime. It has high-order scalar reductions on a positive lower proportion of primes. At all sufficiently large such reductions its near-maximal frequency count exceeds $p(5/6)^a$ by the fixed-source estimate, so on density-one primes the index avoids the displayed interval. On a further density-one set all these reductions meet condition 3 because $k_p\ge C_\alpha\log n$ eventually. These same reductions contradict the proposed support bound. The argument allows $g$ to diverge arbitrarily slowly. The fixed divisor interval has a proved Fourier estimate, while uniform ordinary-sum growth for the remaining class above is unresolved. [Fixed-source Fourier and high-order estimates](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) · [Fixed-source equivalence for ordinary growth](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)
