# The modular discriminant error from crossings of binary support sizes

For a nontorsion algebraic unit $\alpha$, let $Y_m(\alpha)$ be the number of distinct sums $\sum_{j=0}^{m-1}\epsilon_j\alpha^j$ with $\epsilon_j\in\{0,1\}$. Fix any nonempty family $\mathcal A$ of such units and put
~~~math
 W_m=\min_{\alpha\in\mathcal A}Y_m(\alpha),\qquad
 k_m=\lceil\log_2 W_m\rceil,\qquad b_m=k_m-k_{m-1},\qquad W_0=1.
~~~
Adding a digit gives $W_{m-1}\le W_m\le2W_{m-1}$, so $b_m\in\{0,1\}$. Define the integer power series and its comparison form on the open unit disk by
~~~math
 U(q)=q\prod_{m\ge1}(1-q^m)^{24b_m},\qquad
 \Delta(q)=q\prod_{m\ge1}(1-q^m)^{24}.
~~~
Write $h=\inf_{\alpha\in\mathcal A}\lim_{m\to\infty}m^{-1}\log_2Y_m(\alpha)$. The maximum logarithmic error on all circles is exactly
~~~math
 \boxed{\quad
 \sup_{t>0}t\max_{|q|=e^{-t}}\left|\log\frac{U(q)}{\Delta(q)}\right|
     =4\pi^2(1-h).\quad}                                                   \tag{1}
~~~
The logarithm is normalized to zero at $q=0$. The supremum is approached on the positive radius as $t\downarrow0$.

## Proof and consequence for a uniform gap

Concatenation gives $Y_{u+v}(\alpha)\le Y_u(\alpha)Y_v(\alpha)$ for each fixed unit. Its limiting base-two log growth is therefore the infimum of its finite-width rates. This gives $k_m\ge mh$ at every width. Conversely $W_m\le Y_m(\alpha)$ for each fixed $\alpha$. Taking the upper limit after dividing the logarithms by $m$, and then the infimum over $\alpha$, gives $k_m/m\to h$. This argument allows a different minimizer at each finite width.

The omitted factors through $N$ number $A(N)=N-k_N\le(1-h)N$, and $A(N)/N\to1-h$. The logarithm of the product quotient has nonnegative Taylor coefficients, so its maximum absolute value on each circle is its value at the positive radius. Put $K(u)=-\log(1-e^{-u})$. For $t>0$ summation by parts gives
~~~math
 t\sum_{m\ge1}(1-b_m)K(mt)
   =\int_0^\infty\frac{t A(\lfloor u/t\rfloor)}{e^u-1}\,du.
~~~
The numerator is bounded by $(1-h)u$ and tends to $(1-h)u$ as $t\downarrow0$. Integrating $u/(e^u-1)$ gives $\pi^2/6$. This proves both (1) and the claimed radial limit.

For the family of all nontorsion units, any strict bound below $4\pi^2$ in (1) would prove a uniform positive Mahler-measure gap. Indeed each unit has support rate at most $\log_2 M(\alpha)$ by counting native sums in a conjugate box. Conversely the fair binary Shannon entropy per digit is bounded below by $c\min(1,\log_2 M(\alpha))$ for an absolute $c>0$, and the support rate bounds this entropy from above. The strict inequality in (1) therefore characterizes a positive gap even if the infimum is unattained. The precision test on the binary digits of the minimizing polynomial score characterizes attainment. [Entropy and support estimates, Theorem 5 and (1.4)–(1.6)](https://arxiv.org/pdf/1510.04043#page=3) · [Score valuations and attainment](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md)

For the entire family of nonreciprocal algebraic units, the existing bounds $0.40361289\le h\le\log_2\theta<0.405686$, where $\theta>1$ solves $\theta^3=\theta+1$, give the unconditional interval
~~~math
  4\pi^2(1-0.405686)<\sup_{t>0}t\max_{|q|=e^{-t}}|\log(U/\Delta)|
                      \le4\pi^2(1-0.40361289).
~~~
For all nontorsion units together the strict saving remains open. [Nonreciprocal binary support bounds, (1)](../2026-12-13/when-an-arithmetic-expression-separates-a-power-from-its-inverse.md)

## A comparison with one classical modular form

For each integer $L\ge1$, the following three conditions are equivalent.

1. The infimum of the binary growth rates is at least $1/L$.
2. At every real $0<q<1$ the normalized products satisfy
   ~~~math
                    \frac{U(q)}q\ \le\ \frac{\Delta(q^L)}{q^L}.           \tag{7}
   ~~~
3. Inequality (7) holds along some sequence of real $q$ tending to one.

Indeed, $h\ge1/L$ gives $k_m\ge\lfloor m/L\rfloor$ at every width. The count on the right is that of positive multiples of $L$ through $m$. Summing both against the decreasing kernel $K(mt)$ gives (7), including the direction of the inequality since each retained factor is less than one. Conversely let $q=e^{-t}$. The proof of (1) gives $-t\ln(U(q)/q)\to4\pi^2 h$, and the cusp limit of $-t\ln(\Delta(q^L)/q^L)$ is $4\pi^2/L$. Taking the limit in (7) on the indicated sequence proves $h\ge1/L$. In particular some finite level works precisely when $h>0$. The comparison uses the classical weight-twelve form $z\mapsto\Delta(Lz)$ on $\Gamma_0(L)$, after stripping the leading monomials. [Discriminant product and transformation](https://dlmf.nist.gov/27.14.vi)

For the family of nonreciprocal units, level three works and level two fails by the two-sided bounds above. For the single degree-ten Salem benchmark $\lambda$, the least such level is five: $2^{1/5}<\lambda<2^{1/4}$ and its native rate is $\log_2\lambda$ by (4). The lower bound can also be read from the sign of its minimal polynomial at $23/20$ and the upper bound at $19/16$, since its only real root above one is $\lambda$ and $2^{1/5}<23/20<19/16<2^{1/4}$. Thus a universal comparison, if it exists, requires $L\ge5$. For the sharp first-drop product $F_{20}$ of the score-valuation test, (7) with $F_{20}$ in place of $U$ on any sequence approaching one and at any single finite level would rule out a drop altogether. Indeed after a drop $F_{20}/q$ is a finite product with only a finite order of vanishing at $q=1$, whereas $\Delta(q^L)/q^L$ has exponential decay there. At the benchmark $F_{20}=\Delta$ and the inequality holds for every $L$. [Exact first-drop dichotomy](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md)

## One finite cyclic group for an entire prefix

Take $\mathcal A$ to be all nontorsion algebraic units, and fix $N\ge1$. There are arbitrarily large primes $p$ at which, simultaneously for $1\le m\le N$,
~~~math
     W_m=\min_{x\in\mathbb F_p^\times,\ \mathrm{ord}_p(x)>p^{1/3}}Y_m(x).
                                                                            \tag{2}
~~~
Here $Y_m(x)$ counts the same binary words by their sums in the additive cyclic group of order $p$. The minimizing residue may depend on $m$. In fact the minimum over all such pairs with $X<p\le2X$ gives this entire prefix for every sufficiently large $X$.

To prove it, list the nonzero differences of length-$N$ words, cancel initial powers of $T$, and normalize the leading sign. Each resulting polynomial is monic with unit constant term. Let $\mathcal P$ be the finite set of their distinct monic irreducible factors, augmented by $T^2-3T+1$. The latter has a real root greater than two, which gives the full $2^m$ native values at every width. Every collision at a native unit is certified by its minimal polynomial on this list. Thus this list and the free case suffice to compute all $W_m$.

Exclude the finitely many primes dividing a resultant of two distinct members of $\mathcal P$. At every remaining prime a scalar $x$ kills at most one member of the list. If it kills a cyclotomic member $\Phi_r$, its order is at most $r$, so for all sufficiently large $p$ it cannot meet the order cutoff. If it kills a nontorsion member $P$, the word differences vanishing at $x$ are exactly those divisible by $P$ over $\mathbb Z$. This follows by reducing the factors of each normalized difference. Otherwise all words are distinct. Thus every eligible mark gives $Y_m(x)\ge W_m$ on every sufficiently large prime.

Choose primes splitting completely in the composite splitting field of $\mathcal P$. For each nontorsion $P\in\mathcal P$, primes in $(X,2X]$ where some scalar root has order at most $p^{1/3}$ divide the product of the nonzero resultants $\operatorname{Res}(P,T^j-1)$ through $j\le(2X)^{1/3}$. Its log absolute value is $O_P(X^{2/3})$, since the individual logs are at most $(\deg P)\log2+j\log M(P)$. Together these exclusions remove $o_N(X/\log X)$ primes. Chebotarev gives a positive proportion of completely split primes in the same interval. At each surviving split prime every native count in the finite list is realized, proving (2). The prime here depends on the prefix length. [Splitting primes and order estimate for binary support](../2026-12-15/selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md#upper-comparison-on-every-interval-of-primes)

## Two values of the product at the original prime multiplier

Fix $x\ne0$ in $\mathbb F_p$, put $k_m=\lceil\log_2Y_m(x)\rceil$, and form the same increments $b_m$ and product $U_x$. The support grows by at least one per step until it equals the whole field, since equality at a step would make it invariant under addition of the nonzero step. Thus $U_x$ is a polynomial. For an integer width $N\ge1$, take $q=e^{-1/N}$ and put
~~~math
 J_N(x)=\frac{1}{24N}\log\frac{U_x(q^2)/q^2}{U_x(q)/q}
      =\frac1N\sum_{m\ge1}b_m\log(1+e^{-m/N}).
~~~
Writing $g(u)=\log(1+e^{-u})$ gives uniform finite-width bounds
~~~math
 g(1)\frac{k_N}{N}\le J_N(x)\le
 \left(\sum_{j\ge0}g(j)\right)\frac{k_N}{N}.                               \tag{3}
~~~
The first $N$ positions already contribute the lower bound. For the upper bound, block concatenation gives $k_m\le\lceil m/N\rceil k_N$. A measure with mass $k_N$ at each $jN$, $j=0,1,\ldots$, dominates the cumulative counts of $b_m$ on every initial interval. Integrating the decreasing weight $g(m/N)$ gives (3). For integer $R\ge1$ the terms past $RN$ contribute at most $(k_N/N)\sum_{j\ge R}(j+1)e^{-j}=O((R+1)e^{-R}k_N/N)$ by the same block bound. These estimates also hold for the native envelope $W_m$, since testing one minimizing unit at $N$ gives the same block bound. With every factor present, the product of $1+q^m$ is $q^{-1/24}\eta(2z)/\eta(z)$, $q=e^{2\pi iz}$.

For a concrete all-prime application take $N=\lceil\log_2p\rceil$ and $\mathrm{ord}_p(x)\ge N$. A nonzero integer relation at $x$ of exponent span at most $32N$ and coefficient one-norm at most four gives $Y_N(x)>e^{N/55}$. In particular, a nontrivial equality of two unordered pair sums among $1,x,\ldots,x^{32N}$ suffices. At each such original multiplier (3) proves
~~~math
                  J_N(x)>\frac{\log(1+e^{-1})}{55\log2}.
~~~
For general eligible multipliers a uniform positive lower bound on $J_N(x)$ along all sufficiently large primes would be equivalent to exponential binary support at this width by (3) and $0\le k_N-\log_2Y_N(x)<1$. [Every-prime four-term relation bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

A direct elementary example gives a larger bound when a short power is rational modulo $p$. Fix coprime integers $a,b$ with $a\ne0$, $b>0$ and $R=\max(|a|,b)\ge2$. Suppose $p\nmid ab$ and $x^s=a/b\bmod p$ for a fixed $s\ge1$. If $s(L-1)<N$ and $L R^{L-1}<p$, all $2^L$ subset sums on positions $0,s,\ldots,(L-1)s$ are distinct. Indeed a nonzero signed-word difference cannot vanish at the rational number $a/b$ by the rational root test after canceling initial zero terms. Its value times $b^{L-1}$ is a nonzero integer of magnitude at most $L R^{L-1}$, so it survives modulo $p$. Taking $N=\lceil\log_2p\rceil$ and using (3) gives, at every such multiplier as $p\to\infty$,
~~~math
          J_N(x)\ge \log(1+e^{-1})
              \left(\min\left\{\frac1s,\frac{\log2}{\log R}\right\}-o(1)\right).
~~~
For instance, one can use $L=\min(\lceil N/s\rceil,\lfloor(\log p-2\log\log p)/\log R\rfloor)$ for sufficiently large $p$. This argument also covers negative $a$ and uses only the original binary positions.

## The cusp term from the conjugates on the unit circle

For a single Salem number $1<\beta<\theta$ below the plastic number, write $d=\deg\beta$, $h=\log_2\beta$ and $a=(d-2)/\ln2$. Let $U_\beta$ be the native product. Then
~~~math
 -\log U_\beta(e^{-t})
   =\frac{4\pi^2 h}{t}+12a\log^2(1/t)+O_\beta(\log(1/t))
           \qquad(t\downarrow0).                                        \tag{4}
~~~
The first term gives a strictly positive cusp mass. The second term measures the number of unit-circle conjugates. A modular form of any fixed weight, meromorphic at the cusp zero of a finite-index subgroup, has a radial log magnitude of the form $A/t+B\log(1/t)+O(1)$, by the local Fourier expansion after inversion. The quadratic logarithm in (4) therefore precludes this transformation law for the actual binary-count product even at the degree-ten benchmark. [Modular forms at the cusps, Milne, §4](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Indeed for this family $Y_m(\beta)\asymp_\beta \beta^m m^{d-2}$, hence $k_m=hm+a\ln m+O_\beta(1)$. In the integral in the proof of (1) use the retained count $k_m$ and omit the external factor $t$. Replacing $k_{\lfloor x\rfloor}$ by $hx$ gives $h\pi^2/(6t)$. On $1\le x\le1/t$ the kernel $t/(e^{tx}-1)$ is $1/x+O(t)$. The integral of $a\ln x/x$ gives the squared logarithm. The bounded count error there and the integral of the logarithmic correction over $x>1/t$ cost $O_\beta(\ln(1/t))$. The interval below one contributes bounded error. Multiplication by 24 and the leading monomial give (4). [Native count and its uniform prime reductions](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md)

For the unrestricted native envelope, $U$ also decays faster than every power of $t$ on this radius. Indeed every new nonzero site enlarges a finite support in a torsion-free additive group, so $W_m\ge m+1$ and infinitely many factors are retained. Any fixed number of these factors already gives an arbitrarily large power saving as $t\downarrow0$. Consequently meromorphic modularity at zero alone would force positive cusp order. If the character is trivial there and the cusp width is $s$, its leading exponential would give $h=j/s$ for an integer $j\ge1$ by (1). This is a sufficient condition for the unrestricted gap. Equation (4) illustrates why a strict estimate on the leading mass asks less of the data than a modular transformation law.

## Reading the Salem degree from three values at one prime

Keep this fixed Salem source $\beta$. At any prime where its minimal polynomial has a scalar root $x$, let $N=\lceil\log_2p\rceil$. Form the finite product $U_x$ directly from the ordinary cyclic subset sums. For $t=1,2$ write
~~~math
 J(t)=\frac{1}{24N}\log\frac{U_x(q^2)/q^2}{U_x(q)/q},
 \qquad q=e^{-t/N},\qquad f(v)=\ln(1+e^{-v}).
~~~
Uniformly over the reducing primes and their scalar roots as $p$ tends to infinity,
~~~math
 \begin{aligned}
 N J(t)&=N A_t(h)+a B_t(h)\ln N+O_\beta(1),\\
 A_t(h)&=h\int_0^{1/h}f(tu)\,du,\qquad
 B_t(h)=f(0)-f(t/h).
 \end{aligned}                                                           \tag{5}
~~~
The entire finite field enters through the upper integration limit $1/h$. In particular $J(1)$ has a strictly positive limit at every such sequence of roots.

To prove (5), the uniform prime-field count in the cited Salem estimate gives
~~~math
 k_{\lfloor z\rfloor}(x)=\min\{hz+a\ln(1+z),\log_2 p\}+O_\beta(1)
                  \qquad(z\ge0).
~~~
Integrate this count at $z=Nu$ against $-t f'(tu)\,du$ to obtain $NJ(t)$. Replacing $\log_2p$ by $N$ costs $O(1)$. The main term $N\min(hu,1)$ gives $NA_t(h)$ by integration by parts. The correction $a\ln(1+Nu)$ is present up to $u=1/h$ apart from an interval of length $O_\beta(\ln N/N)$ at that endpoint, costing $O_\beta((\ln N)^2/N)$. Its integral up to $1/h$ is $aB_t(h)\ln N+O_\beta(1)$ because $\ln(u+1/N)$ has uniformly bounded integral in absolute value there. This proves (5).

The degree can be read without knowing $h$. Solve $A_1(\widehat h)=J(1)$ using its strictly increasing positive-real branch, and put
~~~math
 D(v)=B_2(v)-A'_2(v)B_1(v)/A'_1(v).
~~~
For all sufficiently large reducing primes, $d-2$ is the nearest integer to
~~~math
              (\ln2)\frac{N[J(2)-A_2(\widehat h)]}{D(\widehat h)\ln N}.       \tag{6}
~~~
In fact $D(v)>0$ for all $v>0$. Writing $k(s)=-f'(s)=1/(e^s+1)$, the ratio $A'_t(v)/B_t(v)$ equals $1/v$ times the mean of $y\in[0,1]$ under the density proportional to $k(ty/v)$. This mean strictly decreases with $t$, since for $t_2>t_1$ the likelihood ratio $k(t_2y/v)/k(t_1y/v)$ strictly decreases with $y$. This follows by logarithmic differentiation. Thus $A'_1>0$ and $A'_2/B_2<A'_1/B_1$.

The solution exists for large $p$ by (5) and local invertibility. Taylor expansion gives $\widehat h=h+a B_1(h)\ln N/(N A'_1(h))+O_\beta(1/N)$. Substitution into the reading for $t=2$ shows that (6) equals $d-2+O_\beta(1/\ln N)$. The three product values at $e^{-1/N},e^{-2/N},e^{-4/N}$ suffice. After recovering $a$, subtracting $a B_1(\widehat h)\ln N/(N A'_1(\widehat h))$ from $\widehat h$ also gives $h$ to $O_\beta(1/N)$. The onset depends on the source. No uniform gap for Salem numbers of increasing degree follows from these fixed-source asymptotics.
