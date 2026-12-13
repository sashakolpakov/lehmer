# Two collisions below the entropy scale in a prime cycle

At $x\in\mathbb F_p^\times$ let $e^{-E}$ be the collision probability of the fair binary sum on $1,x,\ldots,x^{n-1}$. A signed return is a difference of two binary words whose evaluations at $x$ agree. Its weight is the number of changed sites. Normalize a nonzero return by removing its initial monomial and making it monic. Its factors are monic integer polynomials with unit constant term. Write $H(G)=\ln M(G)$ with multiplicities.

Suppose $n=\lceil\log_2p\rceil$, the order of $x$ exceeds $\sqrt p$, and $v=E/n\to0$. Put $L=\ln(n/E)$ and $r=\lceil E/L\rceil$. There are two different normalized returns of width at most $n$ such that

$$
 \operatorname{wt}(W_1),\operatorname{wt}(W_2)\le 2r,\qquad
 H(\gcd(W_1,W_2))\ll 1/L.                                                    \tag{1}
$$

The first word may be **any** nonzero return meeting the weight budget. More precisely, choose any $a\to\infty$ with $a=o(L)$. At $r=\lceil E/(L+\ln L-a)\rceil$ both weights are at most $2r$ and the entire gcd has logarithmic measure $O(e^{-a})$. At every eligible prime one can choose both returns so their gcd contains a nontorsion irreducible factor reducing to $x$. On a density-one set of primes this marked-factor conclusion holds for every admissible first return. [Hamming bound and sparse resultant sieve](what-the-sparsest-modular-collisions-determine-about-their-common-roots.md)

## The finite estimate

Fix an arbitrary nonzero first signed word $W_1$ on $n$ sites. Let $J$ count the nontorsion irreducible factors of its normalization, with multiplicity, so its noncyclotomic part has at most $2^J$ monic divisors. Write $A=E+(J+3)\ln 2$. There is an absolute $C$ such that for $1\le r\le n/2$, if

$$
 \binom nr>4(2n+1)e^E,\qquad
 h=C\,\frac rn\exp\!\left(\frac A r+C\frac rn\right)<1,                     \tag{2}
$$

there is a nonzero modular return $W_2$ of weight at most $2r$, distinct from $W_1$ up to sign and monomial translation, with $H(\gcd(W_1,W_2))<h$. This part makes no assumption on the multiplicative order or the relation between $p$ and $n$.

Let $B$ be a fair binary center and let $M,M'$ be independent uniform $r$-subsets of the sites, independently of $B$. The words $Y=B\mathbin\oplus M$ and $Y'=B\mathbin\oplus M'$ are marginally fair. Conditional on $B$ their modular endpoints have the same law $\mu_B$ and are independent. Consequently

$$
 \Pr(Y(x)=Y'(x))=\mathbb E\sum_z\mu_B(z)^2
 \ \ge\ \sum_z(\mathbb E\mu_B(z))^2=e^{-E}.                                 \tag{3}
$$

To bound common divisors, fix the center $B$, a unit polynomial $G$ with $H(G)\ge h$, and the signs $\sigma_i=1-2B_i$. Flipping a site adds $\sigma_iT^i$ modulo $G$. First sample two ordered lists of $r$ sites independently, uniformly, with replacement. On the additive dual of $\mathbb Z[T]/(G)$ the probability that their endpoint sums coincide is

$$
 \int\left|\frac1n\sum_{i<n}\chi(\sigma_iT^i)\right|^{2r}\,d\chi .
$$

Let $D$ be a dissociated set of $b$ powers modulo $G$. For any translated mask $D_j=(D+j)\cap[0,n)$ and arbitrary signs on its sites, $Z_j=\sum_{i\in D_j}\chi(\sigma_iT^i)$ satisfies $\|Z_j\|_{2r}\le C_1\sqrt{r|D_j|}$. Indeed the mask remains dissociated because multiplication by $T$ is invertible, and changing signs preserves dissociation. In each real or imaginary direction the exponential of the real projection of one character is bounded by its endpoint chord on $[-1,1]$. Multiplying these bounds and integrating gives a moment generating function at most $(\cosh u)^{|D_j|}\le e^{|D_j|u^2/2}$ at real tilt $u$. All nonconstant terms in the chord product integrate to zero by dissociation. The resulting Gaussian tail for the two coordinates gives the stated moment bound by integration.

The $2n-1$ shifts from $-(n-1)$ to $n-1$ cover each site exactly $b$ times. Minkowski's inequality and $\sum_j|D_j|=nb$ therefore give

$$
 \left\|\frac1n\sum_{i<n}\chi(\sigma_iT^i)\right\|_{2r}
 \le \frac{C_1\sqrt r}{nb}\sum_j\sqrt{|D_j|}
 \le C_2\sqrt{r/b}.                                                         \tag{4}
$$

A list has distinct sites with probability $\prod_{j<r}(1-j/n)\ge e^{-r^2/n}$ for $r\le n/2$. Conditioning both lists to have distinct sites gives the uniform mask law. Hence, at **each** center,

$$
 \Pr(G\mid Y-Y'\mid B)\le e^{2r^2/n}(C_2^2r/b)^r.                         \tag{5}
$$

The full-polynomial dissociation estimate gives $b\ge c n\min(1,H(G))$, including repeated factors of $G$. Apply (5) to each divisor of the noncyclotomic part of $W_1$ with $H(G)\ge h$. By (2), with $C$ sufficiently large, their combined probability is at most $e^{-E}/4$. The zero difference and all signed monomial translates of $W_1$ fitting the width together cost at most $(2n+1)/\binom nr$. Indeed, given $B,M$ and a prescribed signed difference there is at most one possible $M'$. By (3) a modular collision survives these exclusions. If its gcd with $W_1$ had logarithmic measure at least $h$, its entire noncyclotomic part would be one of the excluded divisors. This proves (2). [Full-polynomial dissociation estimate (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#from-sparse-activity-to-the-full-fair-bridge)

## Applying the estimate at logarithmic width

Uniformly in the first word, $J\ll\ln^4(2n)$ by $M(W_1)\le\sqrt n$ and the degree-uniform Dobrowolski bound for its nontorsion factors. At the eligible marks $E\gg n(\ln\ln n/\ln n)^3$. Thus $J+\ln n=o(E/L^2)$. A nonzero first return of weight at most $2r$ exists whenever $\binom nr>e^E$, by (3), since $Y=Y'$ costs exactly $1/\binom nr$. [Factor count and finite dissociation lower bound](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#two-observed-words-at-fair-activity)

For $r=\lceil E/L\rceil$, writing $z=E/r=L+o(1)$ gives $(r/n)e^{A/r}=e^{z-L+o(1)}/z\ll 1/L$. Also $r\ln(n/r)-E\sim r\ln L\gg\ln n$, so the first inequality of (2) holds. More generally, at $r=\lceil E/(L+\ln L-a)\rceil$, $z=L+\ln L-a+o(1)$. This gives $(r/n)e^{A/r}\ll e^{-a}$ and $r\ln(n/r)-E=(a+o(1))r\gg\ln n$. This proves the second assertion. For $r=\lceil(1+\delta)E/L\rceil$ with fixed $\delta>0$ the same expression is $O_\delta(v^{\delta/(1+\delta)}/L)$.

The estimates also control the dissociated rank of the whole gcd, including its cyclotomic factors. Use all monic divisors of $W_1$ in the union, and exclude any divisor whose dissociated rank exceeds $C r\exp((E+\ln(8\tau(W_1)))/r+2r/n)$ using (5). Here $\tau$ is the divisor count and $\ln\tau(W_1)\ll n^{2/3}\ln(2n)+\ln^5(2n)=o(E/L^2)$ at these marks. Thus the gcd's rank is $O(n/L)$ or $O(ne^{-a})$ at the two respective cutoffs. Its degree obeys the same bound by independence of its first power-basis coordinates. Also, increasing the constant in the measure cutoff makes the probability of a bad divisor at most $e^{-c r}$ **conditional on the actual collision in (3)**. The conditional probability of a zero difference or a signed translate is at most $(2n+1)e^E/\binom nr$. [Divisor count (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#two-observed-words-at-fair-activity)

## Keeping a marked nontorsion factor at every prime

The finite proof uses only the additive endpoint map of the binary words in (3). It also applies if that map takes values in $\mathbb Z[T]/(P)$. At every eligible prime with sufficiently small $v$, the finite lifting estimate supplies a nontorsion irreducible unit polynomial $P_x$ with $P_x(x)=0\bmod p$. The exponent $E'$ of the fair binary collision modulo $P_x$ satisfies

$$
 E\le E'\le E+\omega,\qquad
 \omega=Cn\exp[-c_1\exp(c_2/v)] .
$$

Use (3) at this algebraic target to obtain the first nonzero return. Then apply (2) at the same target, replacing $E$ by $E'$ in the probabilities and keeping the stated choice of $r$. At both cutoffs $\omega/r=o(1)$ since $r\asymp E/L$. Thus all the logarithmic measure, degree and rank bounds survive, as does the strict binomial inequality. Both polynomials are now multiples of $P_x$ over the integers and both vanish at $x\bmod p$. Their gcd therefore has strictly positive logarithmic measure. Here the first word can be any admissible multiple of $P_x$. On a density-one set of primes the sparse resultant sieve gives a marked nontorsion factor shared by every return in the weight range. [Every-prime projection estimate at fair activity](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#when-the-observed-gcd-contains-a-marked-factor) · [Sparse resultant sieve](what-the-sparsest-modular-collisions-determine-about-their-common-roots.md#recovering-a-marked-factor-at-logarithmic-width)

## Many pairs from a single center

There is also a simultaneous version. Use $r=\lceil E/L\rceil$ and fix $0<\gamma<1$. At every eligible slow sequence one can choose at least

$$
 \exp\big[(1-\gamma-o(1))r\ln L\big]
$$

distinct normalized signed returns of weight at most $2r$. All contain the same marked factor $P_x$. Every pair has entire gcd of logarithmic measure at most $L^{-\gamma}$. All the returns can be realized by flips of size $r$ around **one fixed binary center**.

In (3) at the native target choose a center whose conditional collision probability is at least $e^{-E'}$. Sample pairs of masks at that center conditioned on this collision. The native divisor bound (5) was uniform in the center. For any prescribed nonzero first word of width at most $n$, the probability that its gcd with the next difference has logarithmic measure at least $L^{-\gamma}$ is at most

$$
 \exp\!\left[E'+J\ln 2+2r^2/n
              +r\ln\!\frac{C r L^\gamma}{n}\right]
 \le \exp[-(1-\gamma-o(1))r\ln L].
$$

Indeed $E'/r=L+o(1)$ and $\ln(n/r)=L+\ln L+o(1)$. The probability of the zero word or any signed translate of the prescribed word is at most $(2n+1)e^{E'}/\binom nr\le\exp[-(1-o(1))r\ln L]$. Both bounds are uniform in all the words already chosen. A union bound over the previous choices therefore leaves positive mass for a new word until the asserted family size is reached. Each pair shares its own native endpoint at the chosen center.

At a hypothetical slow sequence the term budget $2r$ still grows. A positive lower bound for the measure of these marked two-word gcds, uniform as their number of terms grows, would exclude the sequence. That lower bound remains open.
