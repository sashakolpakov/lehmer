# The self-dual theta ratio at the full binary width

Put $n=\lceil\log_2p\rceil$ for an odd prime $p$. Let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ for $x\ne0$ in $\mathbb F_p$. Write

~~~math
 L_j(x)=\left\{v\in\mathbb Z^j:\sum_{i=0}^{j-1}v_ix^i=0\bmod p\right\},
 \quad \rho_\lambda(L)=\sum_{v\in L}e^{-\lambda\|v\|^2},\quad
 \theta(\lambda)=\sum_{k\in\mathbb Z}e^{-\lambda k^2}.
~~~

Set $G_j(x)=\rho_\pi(L_j(x))/\theta(\pi)^j$ and $s_j(x)=G_j(x)/G_{j-1}(x)$, with $G_0=1$. The nome $e^{-\pi}$ corresponds to the fixed point $i$ of modular inversion in the convention $q=e^{\pi i z}$.

The weighted theorem below needs only $O(X^{1/4})$ exceptional primes to approximate the full theta sums, simultaneously on every mask at a multiplier. The first theorem also recovers every individual relation in an explicit norm ball. For the original ordinary subsets, one collision that fails after reversing the order of the positions forces more than $e^{0.07n}$ outputs outside the same quarter-power exceptional set.

**Theorem.** There is a set of exceptional primes with $O(X^{0.98})$ members up to $X$. Outside this set the following hold simultaneously for every $x\ne0$, with an absolute $c>0$. Consider all nonzero polynomials of degree below $n$ that vanish at $x$ modulo $p$ and whose sum of squared integer coefficients is at most $2n/25$.

* If there are none, $G_n(x)=\theta(\pi)^{-n}(1+O(e^{-cn}))$ and $s_n(x)=\theta(\pi)^{-1}(1+O(e^{-cn}))$.
* Otherwise all of them share one uniquely determined primitive irreducible factor $P$ vanishing at $x$, normalized to positive leading coefficient. For $j=n-1,n$ the theta mass agrees to relative error $O(e^{-cn})$ with that of the lattice of integral multiples of $P$ of degree below $j$.
* Writing $d=\deg P$ and $u=M(P)$, the ordinary support and the terminal ratio satisfy

~~~math
 \ln Y_n(x)\ \ge
 \ n\ln\frac{\theta(\pi)}{\theta(\pi u^2)}
       +d\ln\theta(\pi u^2)-O(e^{-cn}),\qquad
 s_n(x)\ \le\ \frac{\theta(\pi u^2)}{\theta(\pi)}(1+O(e^{-cn})).        \tag{1}
~~~

The first term in (1), divided by $n$, is $\tfrac12\ln u+O((\ln u)^2)$ as $u\downarrow1$. The factor $1/2$ comes from modular inversion. Thus unusually small ordinary supports force a polynomial of small measure at the same prime and the full width.

## A uniform norm cutoff from the modular fixed point

For any subgroup $L\subseteq\mathbb Z^n$ give $L$ point probabilities proportional to $`e^{-\lambda\|v\|^2}`$. For $0<t<\lambda$,

~~~math
 \frac{\rho_{\lambda-t}(L)}{\rho_\lambda(L)}
     \le \left(\frac{\theta(\lambda-t)}{\theta(\lambda)}\right)^n.       \tag{2}
~~~

Indeed, at each positive parameter the expected squared norm on every coset $L+a$ is at least that on $L$. In the span this follows from the discrete Gaussian covariance inequality of Regev and Stephens-Davidowitz, adding the squared mean. A perpendicular component of the translation adds its squared length. Average over the cosets in $\mathbb Z^n$ with their Gaussian masses. The expected squared norm on $L$ is therefore at most $-n(\ln\theta)'(\lambda)$. Integrating proves (2), since $-(\ln\rho_\lambda(L))'$ is the expected squared norm. [Regev and Stephens-Davidowitz, Corollary 3.2](https://arxiv.org/pdf/1502.04796#page=5)

Poisson summation gives $`\theta(\lambda)=\sqrt{\pi/\lambda}\,\theta(\pi^2/\lambda)`$. Its logarithmic derivative at $\pi$ is $-1/(4\pi)$. For any fixed $b>1/(4\pi)$, (2) and Markov's inequality give uniformly in $L$

~~~math
 \mathbb P_{L,\pi}(\|v\|^2>bn)
 \le \left(e^{-tb}\frac{\theta(\pi-t)}{\theta(\pi)}\right)^n
 \le e^{-c_b n}.                                                         \tag{3}
~~~

The logarithm in parentheses has negative derivative at $t=0$. One sufficiently small fixed $t>0$ works. This bounds the relative tail even when the lattice has exponentially small probability for the ambient Gaussian. Padding by zero applies the bound at width $n-1$. [Theta inversion, DLMF](https://dlmf.nist.gov/20.7.viii)

## Counting the primes before choosing the multiplier

Take $b=2/25>1/(4\pi)$. The number of integer vectors of squared length at most $bn$ is at most $e^{\gamma n}$, where $\gamma=\pi b+\ln\theta(\pi)$, by summing the ambient Gaussian. Crucially $2\gamma<0.98\ln2$. For instance $\theta(\pi)\le1+2e^{-\pi}/(1-e^{-3\pi})<1.087$.

In a dyad with fixed $n$, list every primitive irreducible factor of the nonzero polynomials in this ball. There are at most $n e^{\gamma n}$ factors up to sign. Each has measure at most $\sqrt{bn}$ by multiplicativity, Jensen and Parseval. Any two distinct factors have a nonzero integral resultant of magnitude at most $2^{n^2}(bn)^n$, by the product over pairs of roots. Discard every prime in the dyad dividing any such resultant. There are at most $n^{O(1)}e^{2\gamma n}$ of them. Summing dyads gives the stated $O(X^{0.98})$. All polynomial contents involved have magnitude less than $p$ for large $p$.

At each remaining prime every nonzero relation in the ball has a factor vanishing at $x$. Two different such factors would contradict the sieve. Conversely every integer multiple of this $P$ vanishes at $x$; divisibility over $\mathbb Q$ gives divisibility over $\mathbb Z$ by primitivity. The finite-field and native lattices therefore agree on the whole ball. By (3) each assigns the same unnormalized mass there, within a relative $O(e^{-cn})$ of its total. The argument includes the case of no relation by comparison with the zero lattice. It also shows that on **every** mask of at most $\lfloor bn\rfloor$ sites the entire ordinary binary equality partition agrees with the native one, since every binary difference there lies in the ball.

## The support of the ordinary binary word

The normalized theta mass $G_n(x)$ is at least the collision probability of two ordinary fair words. Indeed at a frequency with phase $\psi$ at one site, put $u_0=\sin^2(\psi/2)$. The fair difference has Fourier factor $1-u_0$. By Jacobi's triple product the Gaussian factor is $\prod_{h\ge1}(1-\eta_hu_0)$ with $\eta_h=4q^{2h-1}/(1+q^{2h-1})^2$, $q=e^{-\pi}$. Since $\sum_h\eta_h\le4q/(1-q^2)<1$, the latter factor is at least $1-u_0$. Multiply over sites and average over characters. Cauchy–Schwarz gives $Y_n(x)\ge1/G_n(x)$. [Jacobi product](https://dlmf.nist.gov/20.5.E3) · [General comparison at fixed nomes](../2026-12-16/the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md)

For the native coefficient lattice at width $j\le d$ only zero occurs, giving normalized ratio $1/\theta(\pi)$. At $j>d$, the shifts of $P$ through $T^{j-d-1}P$ form an integral basis. The distance $\delta_j$ of the last shift from the real span of the others is the minimum of $`\|PV\|_2`$ over real monic cofactors of the prescribed degree. By Parseval and Jensen, $\delta_j\ge M(P)$, including nonmonic $P$. Slice by the last cofactor coefficient $k$. Its slice is a translate of the previous lattice at perpendicular distance $|k|\delta_j$. The parallel Gaussian mass is maximal at the centered translate by Poisson summation. Thus the native normalized ratio is at most $\theta(\pi u^2)/\theta(\pi)$. Multiplication through width $n$ and the relative comparison at $n-1,n$ give (1).

For example if $u\ge1.17$, then $\ln Y_n(x)>0.05n$ for all sufficiently large $n$. This follows already from $\theta(\pi)>1+2e^{-\pi}$ and $\theta(\pi(1.17)^2)\le1+2e^{-\pi(1.17)^2}/(1-e^{-3\pi(1.17)^2})$. With no relation the rate is at least $\ln\theta(\pi)-o(1)$. More generally, write $g=\ln Y_n(x)/n$. If $g\to0$, then (1) forces $H=\ln M(P)\to0$ by strict decrease of $\theta$. Taylor expansion at the fixed point gives $H\le2g+O(g^2+e^{-cn})$. Whenever $g$ stays below $b\ln2$ by a fixed margin, the first $\min(d,\lfloor bn\rfloor)$ sites have distinct binary sums by the mask observation, so $d\le\ln Y_n(x)/\ln2$. For order at least $n$, a sequence with $g\to0$ must eventually carry a nontorsion unit: measure below two forces unit end coefficients, and a marked cyclotomic has index at most $2n^2$ by the totient bound $k\le2\varphi(k)^2$. Orders between $n$ and $2n^2$ already have rate at least $1/5$ outside a set of $O(X^{0.42})$ primes, using the native root-of-unity support bound and its prime sieve (enlarge the exceptional set accordingly). [Root-of-unity estimate and exceptional primes](../2026-12-17/the-sharp-root-of-unity-support-rate-for-binary-masks-in-prime-cycles.md)

## One terminal ratio at the fixed point

The positive gap is equivalent to a uniform inequality $s_n(x)\le1-\eta$ for some $\eta>0$, at every sufficiently large prime of a density-one set and every $x$ of order $>2n^2$. Indeed if all nontorsion units have measure at least $t$, with $1<t\le2$, the preceding theorem gives

~~~math
 \limsup_{p\to\infty,\ p\ {\rm outside\ the\ exceptional\ set}}
       \ \max_{\mathrm{ord}_p(x)>2n^2} s_n(x)
             \le \frac{\theta(\pi t^2)}{\theta(\pi)}<1.
~~~

Here every possible factor is nontorsion and any nonunit has measure at least two. In particular this direction uses only $O(X^{0.98})$ exceptional primes. The order cutoff disposes of cyclotomic factors in the terminal statistic. The support estimate above also covers the lower orders down to $n$.

For the converse, the finite-field ratios at a fixed nome are nondecreasing with the width. In $L_{j+1}(x)$ take the two sublattices with first or last coordinate zero. Both are isometric to $L_j(x)$ (use $x\ne0$), and their intersection is isometric to $L_{j-1}(x)$. Positive correlation of sublattices under their centered Gaussian gives $\rho_\pi(L_j(x))^2\le\rho_\pi(L_{j+1}(x))\rho_\pi(L_{j-1}(x))$. Thus $G_n(x)\le s_n(x)^n$, and the ordinary collision comparison proves $Y_n(x)\ge s_n(x)^{-n}$ at **every** prime. [Regev and Stephens-Davidowitz, Theorem 5.1](https://arxiv.org/pdf/1502.04796#page=8) · [Related comparison with matching subset sizes](one-gaussian-collision-ratio-bounds-ordinary-binary-support-at-the-same-width.md)

If a fixed nontorsion algebraic unit $\alpha$ has degree $d$ and measure $u$, then at every degree-one reduction $x$ the ordinary support satisfies $Y_n(x)\le(Cn)^d u^{n-1}$. Indeed the complex endpoints at each embedding $\sigma$ have modulus at most $n\max(1,|\sigma\alpha|)^{n-1}$. Rescale each real or complex coordinate by the reciprocal of this bound. The absolute norm of a nonzero difference is at least one, so distinct rescaled points have sup-distance at least $(n^d u^{n-1})^{-1/d}$. A grid in $d$ real dimensions gives the bound, and reduction can only merge endpoints. On the positive-density set of completely split primes one may also require the order to exceed $2n^2$. In each dyad the excluded primes divide some nonzero norm $N(\alpha^k-1)$ with $k\le2n^2$. Each norm is at most $2^d u^k$ in absolute value, so their product has logarithm $O_\alpha(n^4)$, excluding a density-zero set. [Chebotarev's theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

Consequently the limsup of the maximal terminal ratio on **any** density-one prime set is at least $1/u$ for every such unit. A bound $s_n(x)\le1-\eta$ there would force $u\ge1/(1-\eta)$ for all of them. This connects a single ratio of two neighboring theta values at $i$ to the uniform positive-gap question. Neither the lattice correlation inequality nor the norm cutoff bounds that ratio away from one uniformly in the surviving polynomial $P$. [Published finite-field equivalence and exceptional-prime quantifiers](https://arxiv.org/pdf/1810.13363#page=3)

## One polynomial on every mask outside at most $O(X^{1/4})$ primes

There is a stronger conclusion for the theta values themselves. Outside a set of $O(X^{1/4})$ primes up to $X$, at every $x\ne0$ one can choose a **single** primitive irreducible $P$ with $P(x)=0$, or the zero lattice model. For every $`J\subseteq\{0,\ldots,n-1\}`$ simultaneously, take integer coefficient vectors supported on $J$. The theta mass of those that vanish at $x$ equals the theta mass of those divisible by $P$ times $1+O(e^{-c'n})$, uniformly for an absolute $c'>0$. The zero lattice model retains only the zero polynomial. In particular the conclusions about $G_n$, $s_n$ and $Y_n$ in (1) hold with this smaller exceptional set. The exact agreement of all relations in the larger ball in the first theorem used its larger exceptional set.

Here is a weighted proof. In a fixed dyad sample an integer polynomial $F$ with $n$ independent discrete Gaussian coefficients at $\pi$. Give it no label if it is zero, if it lies outside the ball of squared radius $bn$, or if it does not vanish at $x$. Otherwise assign one of its primitive irreducible factors vanishing at $x$ according to a fixed ordering. Write $b_P$ for the probability of each label at this mark, $c_x=\sum b_P$, and $a_x=\max b_P$, with maximum zero for the empty set.

For two independent samples, the probability that they receive different nonempty labels is $c_x^2-\sum b_P^2\ge c_x(c_x-a_x)$. Summed over all $(p,x)$ in the dyad, this probability is $O(n^C)$ for an absolute $C$. Indeed for each fixed pair of polynomials in the ball there are at most $n^2$ pairs of distinct factors. Each nonzero resultant has logarithm $O(n^2+n\ln n)$, hence only polynomially many prime divisors. At each such prime a primitive factor has at most $n$ residue roots, since it does not reduce to the zero polynomial. Averaging over the two samples preserves this bound. [Averaged resultant argument for binary words](../../research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md)

Put $B_n=\theta(\pi)^{-n}$, the probability of the zero vector. Discard each prime where some $x$ has $c_x-a_x>B_n e^{-\xi n}$. There are at most $O(n^C B_n^{-2}e^{2\xi n})$ discarded primes since $c_x\ge c_x-a_x$. Choose a fixed $\xi>0$ sufficiently small that $2(\ln\theta(\pi)+\xi)<(\ln2)/4$. This is possible since $\theta(\pi)<1.087<2^{1/8}$. Summing dyads gives $O(X^{1/4})$.

At a remaining mark take a maximizing $P$, or the zero model if there is no label. The total normalized mass *inside the ball* of relations not in the model is at most $B_n e^{-\xi n}$. For a particular mask $J$, prescribing zeros on the complement costs exactly $\theta(\pi)^{-(n-|J|)}$. Consequently the corresponding error within that mask, using its own ambient normalization, is at most $\theta(\pi)^{-|J|}e^{-\xi n}$. This is at most $e^{-\xi n}$ times the model mass, because zero belongs to the model. Estimate (3) for the masked relation lattice itself handles the part outside the ball with relative error $O(e^{-c_b n})$. That estimate was uniform on all lattices padded to width $n$. These are deterministic comparisons at an already selected prime, so taking all masks costs no further primes. The relative claim follows with $c'=\min(\xi,c_b)$.

### A finite-field consequence for arbitrary word reversals

At every sufficiently large prime outside $O(X^{1/4})$ exceptions, two subsets with equal sums at $x$ whose reflected subsets under $i\mapsto n-1-i$ have different sums force

~~~math
                              Y_n(x)>\exp(0.07n).
~~~

There is no bound on the number of differing sites, no location restriction, and no order condition. Earlier estimates give larger growth exponents under different exceptional-prime or witness assumptions. [Full-width density-one theorem](../2026-12-17/how-many-ordinary-words-distinguish-a-multiplier-from-its-inverse.md) · [Short witnesses at every prime](../2026-12-17/short-failures-of-digit-reversal-force-growth-at-every-prime.md)

Suppose $Y_n(x)\le e^{0.07n}$. The zero model is impossible since $\ln\theta(\pi)>0.07$. By (1) the maximizing $P$ has $M(P)<1.3$: already $\ln(\theta(\pi)/\theta(\pi(1.3)^2))>0.07$ by the elementary geometric bounds above. Its two nonzero end coefficients therefore have magnitude one. Smyth's nonreciprocal bound implies that $P$ is reciprocal up to sign, also allowing cyclotomic factors. [Smyth's bound](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

There are $\exp(o(n))$ possible bounded-measure polynomials of degree below $n$ on the dyad by the bounded-measure census. For each such monic unit polynomial in the list of possible irreducibles, consider the ordinary binary outputs at its root $\alpha$. Stop at the first prefix exceeding $e^{0.07n}$ distinct values, or at $n$ if there is no such prefix. There are at most $2e^{0.07n}$ distinct values on the stopped prefix. Discard the primes dividing the nonzero integral norms of their pairwise differences. Each log norm is $O(n\ln n)$, by the bound $n^{\deg P}M(P)^{n-1}$. This costs only $\exp(0.14n+o(n))$ primes in the dyad, absorbed by $O(X^{1/4})$. For a surviving prime with small $Y_n$, the stopped count cannot exceed the threshold, since all distinct stopped values remain distinct after reduction. Hence the full ordinary binary equality partition agrees at $x$ and $\alpha$. Reciprocity of $P$ now preserves every equality under reversal, contradicting the witness. [Subexponential bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Positive angular bounds for the same ordinary word

Let $H_j$ denote the Shannon entropy in nats of a fair binary sum at $x$ and put $b_j=H_j-H_{j-1}$. Form the Euler product

~~~math
 E_n(q)=\prod_{\substack{j\le n\\31\nmid j}}(1-q^j)^{24b_j/\ln2}.
~~~

The lower bound for $\ln Y_n$ in (1) also holds for $H_n$: Shannon entropy dominates the negative logarithm of collision probability, and that probability is bounded by $G_n(x)$. At each primitive $`31`$st root $\zeta$, summation by parts gives $\ln|E_n(\zeta)|=24(\ln31)H_n/(31\ln2)+O(1)$. In particular, outside the quarter-power exceptional set, $M(P)\ge1.17$ guarantees a positive linear lower bound at all thirty roots for the same prime-field input. The lower bound also holds throughout the thirty arcs in the entropy theorem, with the constant stated there. [Entropy at the cusps and on the arcs](reading-ordinary-subset-sum-entropy-at-the-level-31-cusps.md)

A reversal witness alone gives explicit positive peaks there as well. If $k$ is the largest number of sites having distinct binary sums, Bedert's bound gives $\ln Y_n\le2k\ln(4n/k)$. At $k\le n/200$ the right side is at most $n\ln(800)/100<0.07n$. Thus the witness forces $k>n/200$, and conditioning on the remaining bits gives $H_n\ge k\ln2$. At each primitive root this proves $\ln|E_n(\zeta)|\ge(24\ln31/6200)n-O(1)$. These results are for the entropy-weighted product of one ordinary word. The level-$`31`$ parity product of the unrestricted minimum still lacks an independent positive angular bound. [Bedert's subset-sum bound](https://link.springer.com/article/10.1007/s00493-023-00069-w) · [Parity product of the minimum scores](the-angular-tail-of-the-first-drop-euler-product.md)
