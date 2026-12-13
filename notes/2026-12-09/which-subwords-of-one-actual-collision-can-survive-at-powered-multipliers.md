# Which subwords of one actual collision can survive at powered multipliers?

Let $B,B'$ be independent fair binary words on $n$ sites, $W=B-B'$, and $T=\{i:W_i\ne0\}$. Condition on an actual original collision $\mathcal A=\{\sum W_i x_i=0\}$ at a list in an abelian group, and put $E=-\ln\Pr(\mathcal A)$. A probe is any other labelled list $a=(a_i)$ in a discrete abelian group. Define
$$
 c(a)=\Pr\!\left(\sum W_i a_i=0\right),\qquad D(a)=\ln(2^n c(a)).
$$
Thus $D$ is the deficit from the largest possible binary collision entropy. Signs of a subword below are the actual signs of the observed difference $W$.

## Weighted count of all partial sums

For each fixed target $v$ one has the identity
$$
 \mathbb E\!\sum_{\substack{U\subseteq T\\\sum_{i\in U}W_i a_i=v}}2^{|U|}
     =2^n\Pr\!\left(\sum_i W_i a_i=v\right)\le e^{D(a)}.                 \tag{1}
$$
Indeed the chance a specified $U$ is occupied is $2^{-|U|}$. Its signs then range independently and uniformly. Thus the left side sums the returning-sign probabilities over all $U$. Under the fair difference law the exact occupied set is uniform over all $2^n$ subsets, giving the identity. The endpoint difference law is the autocorrelation of the fair sum law, maximized at zero by Cauchy–Schwarz.

In particular let $\mathcal L$ be any collection of probes with a finite prescribed set $V_a$ for each. For any $t>0$,
$$
 \Pr\!\left(\exists a\in\mathcal L,\ U\subseteq T:\ |U|\ge t,\
       \sum_{i\in U}W_i a_i\in V_a\ \middle|\ \mathcal A\right)
 \le 2^{-t}e^E\sum_{a\in\mathcal L}|V_a|e^{D(a)}.                       \tag{2}
$$
The subword, the probe, and the target within its list can be chosen after seeing the entire collision. The same formula in the opposite direction is a stride-one lower bound: if the event has conditional probability $\rho>0$, then
$$
 E\ge t\ln2+\ln\rho-\ln\!\left(\sum_a|V_a|e^{D(a)}\right).              \tag{3}
$$
It suffices in (3) to witness one long partial return, without agreement between the two complete powered readings. This estimate alone gives no unconditional lower bound on $\rho$.

## Intermediate words in the original endpoint fiber

Assume multiplication by two is injective in the original group. Pin every coordinate outside $T$ to the common bit. In the resulting Boolean interval of dimension $m=|T|$, let $\mathcal I$ be all words with the original endpoint of $B$. If $s>0$, then with conditional probability at least $1-e^{-s}$ on $\mathcal A$,
$$
 |\mathcal I|\ge2^m e^{-E-s},\qquad
 H_2\!\left(\sum_i C_i a_i\ \middle|\ B,B'\right)
      \ge m\ln2-2E-2s-D(a)\quad\text{for every probe }a,                 \tag{4}
$$
where $C$ is uniform on the realized $\mathcal I$ and the collision entropy is evaluated for that pair. Its number of probe outputs is at least the exponential of this entropy.

Given $T$, let $r_T$ be the probability that a uniform signing of $T$ vanishes at the original list. The probability of $\mathcal A$ given $T$ is $r_T$. Consequently $\Pr(r_T<e^{-E-s}\mid\mathcal A)\le e^{-s}$. For a colliding pair each choice of intermediate bits in $T$ is a signing; preserving the original endpoint is equivalent to that signing summing to zero because $2$ is injective and the original signing vanishes. Hence $|\mathcal I|=2^m r_T$ for this particular pair. For any probe and any $T$, $2^m c(a_T)\le 2^n c(a)$, because forcing the two fair full words to agree on $T^c$ already has probability $2^{m-n}$. The total number of colliding probe pairs in the whole interval is $2^{2m}c(a_T)$. It bounds that count inside $\mathcal I$ as well. Divide by $|\mathcal I|^2$ to obtain (4). The one random event used to prove (4) works for **all probes at once**, including rearrangements chosen after the pair.

There is a min-entropy estimate costing only one $E$ for a prescribed family. Let $K_a(T)$ count the ternary signed returns at $a$ supported in $T$, including zero. For a uniform set $T$ one has $\mathbb E K_a(T)=2^n c(a)$: each signed return of weight $w$ receives weight $2^{-w}$ by containment, exactly $2^n$ times its fair difference probability. The conditional measure of $T$ on $\mathcal A$ has density $r_T e^E$, so
$$
 \mathbb E\!\left[K_a(T)/r_T\mid\mathcal A\right]\le e^{E+D(a)} .
$$
Every probe fiber on $T$ has size at most $K_a(T)$, by subtracting one member. Hence for a prescribed family of $N$ probes, except on conditional probability $e^{-s}$, every probe has min-entropy on the uniform middle fiber at least $m\ln2-E-D(a)-\ln N-s$.

Moreover if $b_m=2^{-n}\binom nm$, then with conditional probability at least $1-e^{-s}$,
$$
         \ln r_T\ge -E-s-\ln(n+1)-\ln b_m .                               \tag{5}
$$
For each given $m$ the probability before conditioning of an original collision with smaller $r_T$ is at most $e^{-E-s}/(n+1)$. Summing and dividing by $e^{-E}$ proves (5). In particular the same original endpoint occurs at least $(4/3)^n e^{-E-s}/(n+1)$ times inside this single interval: for each $m$, $2^m/b_m\ge(4/3)^n$, since $b_m2^{-m}$ is one term of the binomial sum $(3/4)^n$.

## Every large integer stride at the original prime

Take $n=\lfloor\log_2p\rfloor$. On the density-one set of the [same-prime stride reduction](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#growth-at-every-large-integer-stride-after-compression), a hypothetical slow high-order sequence can be compressed at the same prime and width to a high-order $z$ with $|S_n(z)|=\exp(o(n))$. For any $J_p=p^{o(1)}$, the probes $a_i=z^{ji}$ have $D(a)=o(n)$ uniformly for $(\ln n)^4\le j\le J_p$. The sharper cutoff using the first return span also applies. Condition on a fair original collision at $x_i=z^i$. Then the following hold with probability tending to one.

* The observed pair differs on $(1/2+o(1))n$ sites. In fact outside an interval of radius $u$ about $n/2$, the conditional probability is at most $2\exp(E-2u^2/n)$ by the fair binomial law. The middle words in its original fiber realize $2^{\,n/2-o(n)}$ distinct outputs at every tested stride, even after any permutation of a probe's coefficients. Their conditional collision entropy is $(n/2-o(n))\ln2$. This number is optimal in the exponent since the entire interval has only $2^{|T|}$ words.
* No signed subword on more than $o(n)$ of the occupied sites sums to zero at any of the tested powered multipliers. More generally the same exclusion holds for targeting $k(S_n(z)-S_n(z))$ whenever $k\ln |S_n(z)|=o(n)$: use $|V_a|\le |S_n(z)|^{2k}$ in (2). Thus the powered images of all linear-sized subwords of this one collision are separated from every such ball in the original additive Cayley graph.
* For every tested stride $j$, take any decomposition of the actual original difference into deletion-minimal zero subsums with its given signs. The parts contained in single residue classes of positions modulo $j$ cover only $o(n)$ sites **in total**, simultaneously for every choice of decomposition. To see this, concatenate the classes into consecutive blocks, preserving the order within each. Use this permutation of the $z^j$ probe. Its full $D$ is unchanged. Any union of original parts each contained in one class gives zero in this probe, since the contribution of each class after concatenation is a scalar multiple of its original sum. Apply (2) to these additional $|\mathcal L|$ probes. This also allows any lane-balanced subword, whether supplied as a union of parts or selected directly.

In the last two statements a joint quantitative bound on the largest exceptional size is $(E+\max_a D(a)+\ln\sum_a |V_a|+s)/\ln2$ outside conditional probability $e^{-s}$. With $s\to\infty$, $s=o(n)$ all the stated errors are sublinear. The results describe the interior of actual equal pairs at stride one. A lower bound on how often a long partial return must nevertheless persist, as in (3), remains open.

## Zero-error decoding on the random interval

There is a further common density-one set with the following property. On the slow sequences just considered, let $b$ be the first return span after compression. Every integer $j$ from $L(b)\ln n\,\omega(1)$ through any prescribed $J_p=p^{o(1)}$ gives **distinct** values on all $2^{|T|}$ words in the observed interval, simultaneously except on conditional probability $e^{-c n}$ at each good prime. Here $L(b)=(\ln(2b)/\ln\ln(5b))^4$ from the [relative height argument](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#growth-at-every-large-integer-stride-after-compression). Its published exponent-13 alternative works with the same proof. For prime powers one may replace $L(b)$ by the [cubic logarithmic loss](how-a-prime-power-stride-recovers-the-cubic-height-bound.md), using $jv(b)/\ln n\to\infty$. Distinctness holds with the other coordinates pinned to any common values.

For the sieve let $X=2^n$, and take an integer signed word $F$ of width $w\le n$, with a monic irreducible unit factor $P$ and complex root $\alpha$. Draw the random occupied set $T$ from the *native* conditional law of the difference given equality at $\alpha$. For each $m_0\le n$ take its first $\min(|T|,m_0)$ sites $R$. For fixed $F,P,j,m_0$, average over $T$ the fraction among the $3^{|R|}$ signed words $G$ on $R$ for which the nonzero $\operatorname{Res}(P,G(U^j))$ is divisible by a particular dyadic prime. In this expression $U$ is the indeterminate of both polynomials. The sum of the fractions over $X\le p<2X$ is $O((1+j)\ln(2n))$. Indeed the log of each nonzero norm is at most $(\deg P)\ln n+j(n-1)\ln M(P)$, with $M(P)\le\sqrt n$. The shape law used for averaging is independent of the prime.

Weight by $3^{-w}j^{-2}$ and sum over $m_0,w\le n$, the at most $3^w$ words, the at most $n$ factors, and $1\le j\le 2X$. The total over dyadic primes is $O(n^4\ln(2n))$. Drop the $O(X\ln(2n)/n^4)=o(X/\ln X)$ primes where this weighted sum exceeds $n^8/X$. Every other prime, every root $z$ of every marked $P$, and every indicated truncation satisfy
$$
 \Pr_T\!\left(\exists G\text{ on }R:\ G(\alpha^j)\ne0,\ G(z^j)=0\right)
       \le n^8 3^{w+m_0}j^2/X .                                          \tag{6}
$$
Choose $m_0=\lfloor0.6n\rfloor$. The exponent $0.6\ln3-\ln2$ is strictly negative. At the slow mark take for $P$ its exact native label and for $F$ one shortest return of width $o(n)$, as supplied by that same-prime transfer. The native conditional law of $T$ agrees exactly with the prime one. The height bound in the stated range gives $\ln M(\alpha^j)>\tfrac12\ln n$, so no nonzero signed word of width $n$ can vanish at $\alpha^j$ by the Euclidean coefficient bound for the Mahler measure. Equation (6), summed over $j\le J_p$, now implies exact injection on the $R$-sites except on probability $e^{-c n}$. The fair binomial tail conditional on $\mathcal A$ also shows $|T|\le0.6n$ with probability $1-e^{-c n}$, proving injection on the whole interval.

## Explicit branching at the degree-ten Lehmer number

For any fixed Salem number $1<\beta<4/3$, set $K=\lceil\ln2/\ln\beta\rceil$. At its reducing primes in the same density-one set, choose an actual fair collision at its root. With probability tending to one, the uniform intermediate word in the original fiber has at every stride $K\le j\le J_p=p^{o(1)}$ min-entropy bounded below by
$$
                    n\ln\!\left(\frac{4}{3\beta}\right)-o(n).             \tag{7}
$$
In particular at Lehmer's number each of these scalar readings, starting at five, distinguishes at least $2^{(0.1808049\ldots-o(1))n}$ values in the same observed Boolean interval. The threshold $K$ and the native support upper bound $C_\beta n^{\deg\beta}\beta^n$ are given in the [fixed Salem calculation](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#the-first-stride-giving-full-exponential-growth-for-a-fixed-salem-number).

Use that upper bound to obtain $E\le n\ln\beta+O_\beta(\ln n)$, a fixed signed return $F$ at $\beta$, and exact native equality at ordinary width for all sufficiently large reducing primes by the ordinary norm bound. At all $j\ge K$, distinct binary sums at the real base $\beta^j\ge2$ imply no nonzero native signed returns. Equation (6) supplies exact injection on the first $\min(m,m_0)$ sites from $T$ except on exponentially small probability. On the whole interval every probe fiber has size at most $2^{m-\min(m,m_0)}$ since fixing the other bits makes the probe injective. The largest probability for the uniform middle word is thus at most $2^{-\min(m,m_0)}/r_T$. If $m\le m_0$, use $2^m/b_m\ge(4/3)^n$ in (5). If $m>m_0$, use $2^{m_0}>(4/3)^n$ for large $n$ and $b_m\le1$. Both cases give (7) on taking $s\to\infty$ with $s=o(n)$.

The identity (1) for every target, the exact conditional middle-fiber size, and the signed-return bound on its probe multiplicities were checked by exhaustive enumeration at widths two through seven for $(p,z,j)=(11,3,2),(17,3,3),(31,2,5)$, including all equal and unequal original pairs in (1).
