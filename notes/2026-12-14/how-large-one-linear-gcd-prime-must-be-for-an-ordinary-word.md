# How large one linear-gcd prime must be for an ordinary word

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$ and logarithmic Mahler measure $0<H\le0.01$. Fix any binary reference word $V$ of width $n$ and choose a word $U$ on the same sites with independent fair bits. Put $B=nH$ and $`R=|\mathop{\mathrm{Res}}(P,U-V)|`$. Call a prime $p>n^2$ eligible if it avoids the discriminant of $P$, has valuation exactly one in $R$, and the unique root of $\gcd(P,U-V\bmod p)=T-x$ has order greater than $\max(n,p^{19/40})$. The list is empty when $R=0$. Write $L$ for the largest $\ln p$ on the list, or zero for an empty list.

Assume $d\le\sqrt n/(\ln n)^5$. For every fixed $0<a<1/4$, uniformly over the units and reference words at each width,
```math
             \Pr(L\le aB)\le \frac{e}{0.99}\,a+o(1).                  \tag{1}
```
Consequently one eligible prime exceeds $\exp(anH)$ with probability greater than one half at all sufficiently large widths for any $a<0.99/(2e)$. This gives an individual prime exponential in $nH$ at widths polynomial in the degree, including throughout the small-height range. A lower bound $\ln p\ge cn$ with absolute $c>0$ is still open.

If $H\to0$ along such inputs, the median obeys the sharper bound
```math
             \liminf\frac{\mathop{\mathrm{median}}(L)}{nH}
                                  \ge e^{-1/2}.                         \tag{2}
```
This conclusion includes fields with a possible exceptional real zero. More precisely, take any subsequence on which $\tau=(1-\beta)B$ tends to a limit in $[0,\infty]$, setting $\tau=\infty$ in a field with no exceptional zero. Here $\beta$ is the possible zero in the uniform prime ideal theorem below. In formulas involving the limit, use the same letter $\tau$. For $1/2<u<1$,
```math
   \lim\Pr(L>uB)
      = A(\tau)+\int_u^1\frac{1-e^{-\tau v}}v\,dv,\qquad
          A(\tau)=\int_0^1 e^{-\tau v}\,dv .                           \tag{3}
```
At $\tau=0$ one prime has logarithm $(1+o_{\Pr}(1))B$. At $\tau=\infty$ the right side is $-\ln u$. The previous Poisson–Dirichlet result assumes $d\ln(2d)=o(\ln n)$ and disposes of the exceptional zero under that degree bound. [Earlier ranked-prime theorem](../2026-12-12/which-large-primes-divide-one-positive-binary-word.md)

## The weight of primes below an exponential cutoff

Let $D$ be the absolute field discriminant and let $K=\mathbb Q(\alpha)$. We use the field-uniform prime ideal bound
```math
            \sum_{N\mathfrak p\le e^T}\frac{\ln N\mathfrak p}{N\mathfrak p}
                    \le e\big(T+\tfrac12\ln D+O(d+1)\big)
                    \qquad(T\ge1).                                    \tag{4}
```
Set $\sigma=1+1/T$. Each term on the left is at most $e\ln N\mathfrak p/(N\mathfrak p)^\sigma$. In the explicit formula for $-\zeta'_K/\zeta_K(\sigma)$ the pole at one contributes $T$, the discriminant contributes $(\ln D)/2$, and the real gamma terms and the pole at zero contribute $O(d+1)$. Each nontrivial zero contributes $-\Re(1/(\sigma-\rho))\le0$. The Euler product includes all prime powers with nonnegative weights. This proves (4) without a zero-free hypothesis. Hadamard's inequality on the power-basis Vandermonde gives $\ln D\le d\ln d+(2d-2)H$. Dobrowolski's inequality gives $B\gg n/(\ln(2n))^3$ throughout the stated degree range. [Stark's explicit formula, as presented by Odlyzko](https://jtnb.centre-mersenne.org/item/JTNB_1990__2_1_119_0.pdf#page=3) · [Degree bound](https://doi.org/10.4064/aa-34-4-391-401)

Put $\ln Y_0=\sqrt n/(\ln n)^3$. For an eligible scalar multiplier mod $p$ with $n^2<p\le Y_0$, the probability of hitting the specified reference is at most $(1+n^{-2})/p$. Indeed the finite-field affine-walk mixing theorem with accuracy $p^{-1}n^{-2}$ in total variation costs $O((\ln p)^2(\ln\ln p)^5)=o(n)$ fair digits here. The order exceeds $p^{19/40}$, so the order hypothesis holds uniformly. We may sum this bound over every degree-one prime ideal with a high-order scalar root, also counting hits without the valuation condition. The zero difference may be included for this upper bound. [Konyagin–Bukh–Harper–Helfgott–Lindenstrauss mixing bound, Theorem 5](https://arxiv.org/pdf/1909.09053#page=7)

For $Y_0\le Y\le e^{aB}$ we need an average error estimate over the degree-one prime ideals in $[Y,2Y]$. Take two consecutive blocks of length $m=\lceil(7/4)\ln Y/H\rceil$. They fit since $a<1/4$. A single block law has squared mass at most $e^{-0.99mH}$ by the native Gaussian atom estimate, and its embedding box has volume parameter at most $m^d e^{mH}$. The rectangular large sieve on the additive lattice of the ring of integers bounds the sum of the squared Fourier coefficients over primitive characters of those ideals by
```math
                 C^d(m^d e^{mH}+DY^2)e^{-0.99mH}.
```
For these prime ideals the primitive characters are exactly the nontrivial characters. The unit multiplier between the two blocks permutes the characters at each ideal. Cauchy–Schwarz on their products, Fourier inversion, and the trivial bound one for subsequent digits give
```math
  \sum_{Y\lt N\mathfrak p\le2Y\atop f(\mathfrak p)=1}
     \max_t\left|\Pr(U(\alpha)=t\bmod\mathfrak p)
                         -\frac1{N\mathfrak p}\right|
       \le Y^{-1}C^d(m^d e^{mH}+DY^2)e^{-0.99mH}
       \le Y^{-1/2}.                                                    \tag{5}
```
Indeed $d\ln(2n)+\ln D=o(\ln Y_0)$ and $0.99(7/4)>1.7$. The bound applies to ideals away from the polynomial discriminant, as required, and one may restrict the sum accordingly. [Rectangular large sieve and two-block Fourier bound](../2026-12-12/which-large-primes-divide-one-positive-binary-word.md#a-large-sieve-over-products-of-secondary-primes) · [Native atom estimate](one-linear-gcd-carries-almost-all-of-an-ordinary-word-norm-at-small-measure.md#the-largest-binary-atom-at-small-measure)

The combined error from (5) after weighting by $\ln(2Y)$ and summing dyads tends uniformly to zero. Let $S_{\le a}$ be the total eligible log mass at primes $p\le e^{aB}$. Applying (4) at $T=aB$ to the comparison $1/N\mathfrak p$ gives
```math
                   \mathbb E S_{\le a}/B\le ea+o(1).                  \tag{6}
```
With probability tending to one, the total eligible log mass is at least $0.99B$ by the degree-uniform linear gcd theorem. On $L\le aB$ this entire mass is counted by $S_{\le a}$. Markov's inequality proves (1). As $H\to0$ the total eligible log mass divided by $B$ tends to one in probability and in mean, since it is always at most $1+d\ln(n)/B=1+o(1)$. This stronger form follows by applying that theorem with each fixed target fraction below one and the same prime and order cutoffs. [Total norm at valuation-one scalar primes](a-linear-gcd-prime-for-ordinary-words-at-a-width-uniform-in-the-degree.md)

## Keeping a possible exceptional zero

Assume $H\to0$. For $0<b<c<1$, the expected number of eligible primes with $e^{bB}<p\le e^{cB}$ differs by $o(1)$ from the reciprocal sum of degree-one prime ideals in the same range. We give the details since a discrepancy in this comparison could change the atom at one in (3).

At these larger moduli use the high Fourier moments on disjoint strips of ordinary sites. Choose dyadic $r$ with $(\ln2)/2\le rH\le\ln2$, and set $m=r/2$. The independent-strip construction gives $r$ disjoint strip laws $\lambda_i$ whose convolution is the law of the used bits. The $m$-fold convolution of each strip has squared mass $\le e^{-(1-o(1))B}$ and embedding volume parameter $\le e^{(1+o(1))B}$. In detail, one takes a multiple $N$ of a stride $k$ with $kH\le d\ln2$ and $0\le n-N<k$. The Gaussian moment estimate in that construction gives squared mass $\le\exp[-(1-O(e^{-c_0/H}))NH]$ and volume parameter $\le(mn)^d e^{NH}$. Our bounds make $d\ln(mn)=o(B)$ and $NH=B+o(B)$, uniformly along the sequence. These are exactly the degree losses used in the strip estimate. [Strip construction and collision moment](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Apply the same rectangular sieve to each convolution and divide by $Y$. On the weighted character list this bounds its $`r`$th Fourier moment for the underlying strip by
```math
            e^{o(B)}(Y^{-1}+Ye^{-B}).
```
Hölder's inequality with exponent $r$ for the $r$ strips gives the same bound for the sum of absolute Fourier errors of the whole word, with the $1/N\mathfrak p$ weight from inversion. The bound is exponentially small uniformly for $\ln Y/B$ in a compact subinterval of $(0,1)$, and the dyadic errors still tend to zero after summation. The same proof applies to any family of distinct integral ideal conductors in one such dyad if the sum includes only their primitive characters. [High-moment sieve on the full interior interval](../2026-12-12/which-large-primes-divide-one-positive-binary-word.md#a-large-sieve-over-products-of-secondary-primes)

For prime ideals one may first count all degree-one divisibilities of $w=(U-V)(\alpha)$ in this interval. Removing $w=0$ costs $o(1)$ since $\Pr(w=0)\le e^{-(1-o(1))B}$ and there are at most $O(d e^{cB})$ ideals under consideration. At $w\ne0$ the total norm logarithm left after subtracting all eligible prime logarithms is $o(B)$ in mean. Every counted ideal omitted from the eligible list uses at least $bB$ of that remaining budget, counting its rational prime with the correct ideal multiplicity. Hence retaining only the eligible list changes the expected count by $o(1)$.

The uniform prime ideal theorem for the identity extension $K/K$ retains the exceptional term with a minus sign. Here $\ln(Dd^d)=o(B)$. For $\ln x/B$ in any fixed compact interval in $(0,\infty)$ its counting main term is $`\mathop{\mathrm{Li}}(x)-\mathop{\mathrm{Li}}(x^\beta)`$, dropping the second term when no exceptional zero is present. The relative error tends uniformly to zero. The sign for the identity extension is positive in the exceptional character, as is also seen from the negative contribution of that zero to the prime ideal theorem for $K$. Prime ideals of residue degree at least two contribute $O(d\sqrt{x}\ln x)$ to the count. Partial summation now gives
```math
   \sum_{e^{bB}\lt N\mathfrak p\le e^{cB}\atop f(\mathfrak p)=1}
                     \frac1{N\mathfrak p}
                 \longrightarrow \int_b^c\frac{1-e^{-\tau v}}v\,dv .
```
In particular no lower bound on $1-\beta$ is needed. The relative PNT error also suffices as an absolute $o(1)$ in this formula because the reciprocal integral of the positive main term stays bounded on $[b,c]$. [Thorner and Zaman, Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/1803.02823#page=2)

The expected measure placing mass $v=(\ln p)/B$ at each eligible $v$ therefore has interior density $1-e^{-\tau v}$ in the limit. Its total mass tends to one, and (6) excludes an atom at zero. The upper norm bound confines it to $[0,1+o(1)]$. The remaining mass at one has to equal $A(\tau)$. For $u>1/2$ at most one prime satisfies $v>u$ at large $n$. Dividing this measure by $v$ on $(u,1+o(1)]$ evaluates the probability in (3).

For $1/2<u<1$, Jensen's inequality gives $A(\tau)\ge e^{-\tau/2}$, whereas $\int_u^1 e^{-\tau v}dv/v\le e^{-\tau/2}\ln2$. Thus (3) is at least $-\ln u$ for every $\tau$, including both limits. Taking $u<e^{-1/2}$ arbitrarily close to $e^{-1/2}$ gives (2) on every subsequence.

## The full list when the exceptional term persists

Under the assumptions of (3), arrange the eligible values $v=(\ln p)/B$ in decreasing order and pad by zeros. For $0<\tau<\infty$ the limit is a finite random partition of one. On the simplex with exactly $j$ parts its law, integrated against a symmetric test function, is
```math
     \frac1{\tau j!}\prod_{i=1}^j\frac{1-e^{-\tau v_i}}{v_i}
            \,dv_1\cdots dv_{j-1},\qquad
       v_j=1-\sum_{i\lt j}v_i>0 .                                         \tag{7}
```
The integral uses the entire positive simplex, with the parts sorted after the sample. At $j=1$ this gives the atom $A(\tau)$. The limit is the single part one when $\tau=0$, and the Poisson–Dirichlet law with parameter one when $\tau=\infty$.

Here is how the interior correlation estimates determine the boundary of every simplex. Write $\rho(v)=(1-e^{-\tau v})/v$. On each compact rectangle $v_i\in[b_i,c_i]\subset(0,1)$ with $\sum_i c_i<1$, the limiting factorial moment measure for ordered lists of $j$ different eligible primes has density $\prod_i\rho(v_i)$. In fact use the product of the corresponding distinct degree-one prime ideals. In Fourier inversion each nontrivial character is primitive at the product of a nonempty subset of the factors. The high-moment dyadic estimate above sums its absolute error over these conductors with weight the inverse norm. The omitted reciprocal factors have bounded total weight on their intervals by the prime ideal theorem. Each conductor corresponds to at most $j!$ orderings for each selected subset of positions. Thus all errors tend to zero even at repeated intervals, with repeated ideals omitted. Their omission from the main product costs $o(1)$ since each individual reciprocal tends to zero. The number of tuples is $O_j(d^j e^{B\sum c_i})$, so removing the zero difference still costs $o(1)$. At a nonzero difference the number of factors in all the chosen intervals is bounded in terms of $\min b_i$ by the norm budget. An ineligible counted prime ideal costs at least $B\min b_i$ out of the unused log mass, of mean $o(B)$. Consequently tuples lost in replacing the ideals by eligible rational primes contribute $o(1)$. This also removes repeated rational primes represented by different ideals. [Fourier inversion on products of prime ideals](../2026-12-12/which-large-primes-divide-one-positive-binary-word.md#prime-counts-for-a-prescribed-endpoint)

Bound (6) and the uniform bound on the total mass give tightness of the ranked lists in $\ell^1$. Indeed at most $(1+o(1))/a$ entries exceed a fixed $a$, and the expected sum of those at most $a$ tends uniformly to zero as $a\downarrow0$. Every subsequential limiting list sums to one almost surely. Its interior factorial measures are the preceding densities, by continuous testing on compact subsets with all coordinates positive and sum below one. For $\tau=\infty$ the densities are $\prod 1/v_i$, which identify the Poisson–Dirichlet law. [Arratia, Kochman and Miller, Lemma 2](https://arxiv.org/pdf/1401.1555)

For finite positive $\tau$, the limiting list almost surely has only finitely many positive parts, because $`\int_0^1\rho(v)\,dv`$ is finite and at most one part can equal one. Consider $k$ ordered distinct positive parts with sum $s<1$. The sum over all the unselected parts must be $u=1-s$. The contribution made by unselected parts $y<u$ is determined by the interior factorial measure of order $k+1$. Subtract this contribution from $u$ times the density for the selected tuple, then divide by $u$. This gives the density for a tuple whose **only** unselected part equals $u$:
```math
      \prod_{i=1}^k\rho(v_i)
        \left[1-\frac1u\int_0^u y\rho(y)\,dy\right]
           =\frac{\rho(u)}\tau\prod_{i=1}^k\rho(v_i).
```
This identity follows after integrating bounded tests of the selected tuple inside $s<1$, with monotone limits to include every $0<y<u$. For $k=0$ it is the atom at one already proved. For $k=j-1$ each list of $j$ positive parts occurs $j!$ times in the ordered count. This proves (7) and uniqueness of the subsequential limit.

One can sample the same law by conditioning a Poisson point process of finite intensity $`e^{-v}(1-e^{-\tau v})\,dv/v`$ on total mass one, using its conditional density there. Indeed the Laplace transform of its total mass at $z\ge0$ is $(1+z+\tau)/[(1+z)(1+\tau)]$, by integrating differences of exponentials divided by $v$. The positive part of its total mass has density $\tau e^{-x}/(1+\tau)$ on $x>0$. Conditioning the Poisson densities on their sum $x=1$ gives (7), also verifying its normalization.

When $\tau=\infty$, the Poisson–Dirichlet conclusion and equality in (2) extend to $d\le n^{1-\epsilon}$ for any fixed $\epsilon>0$, along sequences with $H\to0$. Indeed $d\ln(n/H)+\ln D=o(B)$ still holds by the degree bound, so the high-moment strip argument, prime ideal theorem and interior factorial measures apply unchanged. The companion theorem gives total normalized eligible mass tending to one. At $\tau=\infty$ the first interior **mass** density equals one on $(0,1)$ and already integrates to one. Thus no mass is available at zero or one, and the expected mass below $a$ has limiting upper bound $a$ by integrating the density on $(a,1)$. This supplies tightness without the small-prime pointwise mixing estimate. For finite $\tau$ at these larger degrees the argument still gives the interior factorial measures, but does not locate the remaining mass between the two ends.
