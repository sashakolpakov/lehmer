# An ordinary scalar with small overlap below square-root support

Let $n=\lfloor\log_2p\rfloor$, let $A$ be the set of ordinary binary sums of the first $n$ powers of $y\in\mathbb F_p^\times$, and put $D=A-A$. Fix $0<\epsilon<1/2$. On a density-one set of primes, the following holds uniformly for every $\operatorname{ord}_p(y)>2n^2$ with $|A|\le p^{1/2-\epsilon}$. There is a nontorsion unit $\alpha$ of degree $d\ge2$ reducing to $y$, and a nonzero $a\in A$ formed from the first $2d+1$ original powers, such that

$$
 \frac{|A\cap aA|}{|A|}\le (2/3)^d+o(1),\qquad
 \frac{|D\cap aD|}{|D|}\le (2/3)^d+o(1),\qquad
 |A+aA|\ge (1-o(1))\,2^d|A|.
$$

The error tends to zero as $p\to\infty$, with fixed $\epsilon$. In particular, if every nonzero scalar in $A$ preserves at least half of $A$ under multiplication, then $|A|>p^{1/2-\epsilon}$. The same conclusion follows if every such scalar preserves at least half of $D$. On sequences with $\ln|A|=o(n)$, the two overlap fractions for the selected scalar tend to zero.

## The characteristic-zero construction

Let $\alpha$ be an algebraic unit of degree $d$ with monic minimal polynomial $P$. Write $R=\mathbb Z[\alpha]$, with integral basis $1,\alpha,\ldots,\alpha^{d-1}$ as a free abelian group. Let $A_0$ and $D_0=A_0-A_0$ be the binary and signed supports at width $n\ge2d+1$ in this order. Lift the coefficients of $P\bmod2$ to $\{0,1\}$ to obtain a monic polynomial $f$ of degree $d$ with constant coefficient one. If $f(\alpha)\ne0$, take $\beta=f(\alpha)$. Otherwise take

$$
      \beta=[(1+T^d)f(T)-2T^d]_{T=\alpha}=-2\alpha^d .
$$

The two copies of $f$ overlap only at degree $d$, where both coefficients are one. Subtracting $2T^d$ makes every coefficient binary. In both cases $\beta$ is nonzero, lies in the first $2d+1$ binary sites and belongs to $2R$.

In power-basis coordinates $A_0$ is a union of translates of $\{0,1\}^d$, and $D_0$ a union of translates of $\{-1,0,1\}^d$. On a line parallel to a coordinate axis, each nonempty component is a consecutive run of at least two integers. A run of length $L\ge2$ contains at most $\lceil L/2\rceil\le2L/3$ even integers. After even parity has been imposed on some other coordinates, every line in the current direction is either retained in full or discarded. Iterating over all $d$ coordinates proves, for $S=A_0$ and $S=D_0$,

$$
     |S\cap\beta S|\le |S\cap2R|\le(2/3)^d|S|.
$$

Let $U$ consist of the $2^d$ binary sums of the power basis. They represent all residues of $R/2R$ exactly once. Hence addition is injective on $U\times\beta A_0$ and $|U+\beta A_0|=2^d|A_0|$.

These are native bounds for each fixed unit and width. At a fixed width they remain valid at every reduction outside the finitely many prime divisors of the relevant nonzero norms. The next argument treats the growing natural width and varying units simultaneously.

## Uniform transfer to the prime

On $X\le p<2X$ choose a fixed exponent $1/2-\epsilon<b<1/2$ and put $T=X^b$. For large $X$ the target range has $|A|\le T$. Use the sampled signed collision list and the relative bound on reduction of the native binary support. Outside $X^{2b+o(1)}$ primes, every mark in range has a label with $|A_0|\le2T$ reducing to it. The roots of these polynomials are units and $\operatorname{ord}_p(y)>2n^2$ excludes cyclotomic labels. There are at most two widths $n$ on the dyad. [Collision catalogue and relative count](when-an-extra-symmetry-of-the-ordinary-endpoint-graph-forces-exponential-growth.md#the-exponents-for-the-two-jump-sets)

We bound the number and degrees of the surviving labels before forming any overlap tests. In the catalogue $d\le n$, so $2^d\le |A_0|\le2T$. Thus $d/n\le b+o(1)<1/2$ and two disjoint consecutive $d$-site bases fit. With $q$ disjoint bases the native binary support has size at least $(q+1)^d$. Applying this first with two then with three gives $d/n\le b/\log_2 3+o(1)<1/3$ and then $d/n\le b/2+o(1)<1/4$. Four bases therefore fit and

$$
        d\le (b\ln X+O(1))/\ln5.
$$

In particular $2d+1\le n$ for large $X$. Write $H=\ln M(P)$. The native peak estimate gives $nI(H)\le\ln|A_0|$. For $h_0=\ln\sqrt3$, the first two positive terms of its series yield $I(h_0)\ge10/27>(\ln2)/2$. Since $I$ is increasing, $H<h_0$ for large $X$. The bounded-measure polynomial count of Dubickas and Konyagin now gives at most $T^{h_0/\ln5+o(1)}$ distinct labels. The disjoint-basis count and the peak estimate apply to each fixed label, including bounded degrees. [Native estimates](when-an-extra-symmetry-of-the-ordinary-endpoint-graph-forces-exponential-growth.md#the-exponents-for-the-two-jump-sets) · [Polynomial count, equation (3)](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=2)

Choose the single native $\beta$ specified above for each label. For $S=A_0,D_0$ let $M=|S|$. Test all nonzero differences of pairs in $S$ and all nonzero algebraic integers $\beta x-z$ with $x,z\in S$. Across dyadic primes the number of these ordered tests vanishing at some reducing root, counted with multiplicity in the tests, is $M^2X^{o(1)}$ per label. Indeed signed representatives and the polynomial for $\beta$ have degree $O(n)$ and coefficient sum $O(n)$. The products have coefficient sum $O(n^2)$, so log absolute norms are $O(d\ln(2n)+nH)$ by multiplication over the embeddings. A vanishing reduction requires the prime to divide that norm.

Take $\delta=1/\ln(2X)$. If reduction loses at least $\delta M$ points of $S$, it supplies at least $\delta M$ ordered distinct pair collisions at the chosen root. If at least $\delta M$ nonnative pairs satisfy $\beta x=z$ after reduction, the second list supplies that many tests. The combined exceptions cost $M X^{o(1)}/\delta$ per label. Also exclude prime divisors of the nonzero norm of $\beta$, ensuring $a=\beta(y)\ne0$, where $\beta(y)$ denotes evaluation of its chosen binary representative. At the other primes,

$$
  |\overline S|\ge(1-\delta)M,\qquad
  |\overline S\cap a\overline S|\le ((2/3)^d+\delta)M .
$$

Here $\overline S$ denotes the image in the prime field. Every point of its overlap is represented by at least one native pair, and multiplication by native $\beta\ne0$ is injective. The sharp cardinality comparison for binary digit alphabets gives $|D_0|\le |A_0|^{\log_2 3}$. Consequently

$$
        \log_2 3+h_0/\ln5<2
$$

bounds the combined exponent in $T$ of the two overlap sieves and the label count. The two summands are respectively below $8/5$ and $2/5$, by $3^5<2^8$ and $3^5<5^4$. [Comparison of digit alphabets](https://github.com/sashakolpakov/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

For the sumset, run the same relative pair-collision sieve on $U+\beta A_0$. Its cardinality is at most $T^{1+\ln2/\ln5+o(1)}$. After including the label count its exponent in $T$ is still below two. Thus a $1-\delta$ fraction of its cardinality survives, giving $|A+aA|\ge(1-\delta)2^d|A_0|\ge(1-\delta)2^d|A|$. All exclusions including the initial catalogue cost $X^{2b+o(1)}$ primes on the dyad, which gives density zero among the primes. A single density-one set for all fixed positive $\epsilon$ follows by enforcing a slowly increasing finite list of fixed cutoffs on successive dyads.

Finally the relative transfer for $A_0$ gives $|A_0|\le |A|/(1-\delta)$. On a slow sequence the peak estimate forces $H\to0$, and finiteness of bounded-degree bounded-measure polynomials forces $d\to\infty$ for these nontorsion units. The overlap bounds then give the last assertion. The argument leaves open whether the ordinary binary support has uniformly exponential size at every required multiplier.
