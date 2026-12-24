# Disjoint poles of the binary ratios on many subsets

## A test using reduced rational functions

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Fix numbers $`0<c_i<1`$ for $`1\le i<n`$ and put

~~~math
                 w_i(t)=t+c_i t^2(1-2t).
~~~

For $`A\subseteq\{1,\ldots,n-1\}`$, let $`Z_A(t)`$ and $`W_A(t)`$ count words $`a\in\{-1,0,1\}^A`$ with $`\sum_{i\in A}a_i x^i`$ equal to $0$ and $1$ respectively, with weight $`\prod_{a_i\ne0}w_i(t)`$. Form

~~~math
             Q_A(t)=W_A(t)/Z_A(t).
~~~

At $t=1/2$ this is exactly the number of ordered pairs of binary subsets differing in sum by one divided by the number with equal sum. Each zero digit has two realizations. The perturbation leaves this value unchanged and separates different polynomials away from it.

For an integer $B\ge2$ use the rectangle

~~~math
                 \mathcal R_B=
         \{t: 1/2\lt B\Re t<3/2,\quad |B\Im t|<1\}.
~~~

Count **distinct simple poles** of the reduced quotient in this rectangle.

**Theorem.** There is a single choice of the list at each sufficiently large $n$, independent of $p,x,A,B$, with each $`c_i`$ an integer divided by $2^{5n}$, for which the following holds.

* Under uniform exponential growth of ordinary binary sums, every $`Q_A`$ has $O(n/B^2)$ poles there at all sufficiently large $n,B$. This part holds for all lists with $`0<c_i<1`$.
* If growth fails, for every $\epsilon>0$ there are arbitrarily large **fixed** integers $B$ such that at every sufficiently large bit length a positive proportion of primes have a square multiplier of order greater than $\sqrt p$ with the following property. There are at least $2^{(1-\epsilon)n}$ different masks $A$ with $`\big||A|-n/2\big|\le\epsilon n`$. Their pole sets are pairwise disjoint, all poles are simple, and **each** has

~~~math
       \left(\frac1\pi+O(\epsilon)\right)\frac nB
                       \quad\text{poles in }\mathcal R_B,              \tag{1}
~~~

where the absolute error of the coefficient can be taken at most $\epsilon$. The proportion of primes can depend on $B,\epsilon$.

Thus a uniform bound $n/(4B)$ for even one mask from every such large family, for example at $\epsilon=1/100$ and all sufficiently large $B,n$ in that order, would suffice for growth. A more precise sufficient test is to rule out families of size $2^{0.99n}$ with pairwise disjoint poles, each member having more than $n/(4B)$ in the rectangle. This remains open. Any rational linear combination with nonzero coefficients of the selected quotients in the second case retains every one of their poles.

## Irreducibility before specialization

First give position $i$ its own variable $`z_i`$ and denote the polynomials by $`\mathcal Z_A,\mathcal W_A`$. A signed return is primitive if it is nonempty and has no nonempty proper zero subsum with the given signs. Join positions that occur together in a primitive return supported in $A$.

Then $`\mathcal Z_A`$ factors over the connected components, with every factor on at least two vertices irreducible over $\mathbb C$. Indeed each return splits into primitive returns by repeated removal, so each component carries a return and the product identity follows. Isolated vertices give factors one. Conversely, since each variable has degree at most one, a nontrivial polynomial factorization partitions the variables. Normalize each factor to have constant term one. Setting the other variables to zero shows that each factor must be the return polynomial restricted to its own sites. A crossing primitive return is impossible, since the product counts just those words returning separately on each part. Even if a different signing of its support returns separately, the crossing signing gives a strict excess in that coefficient.

In particular, when $A$ is connected and $`|A|\ge2`$, its polynomial depends on every variable in $A$. If $`\mathcal W_A\ne0`$, it cannot be divisible by $`\mathcal Z_A`$. The quotient would be constant by the degree in each variable, whereas $`\mathcal W_A`$ has zero constant term. Also two distinct such connected masks have nonassociate irreducible polynomials.

Substitute $`z_i=w_i(t)`$ with the $`c_i`$ still indeterminates. Inverting $t(1-2t)$ makes this an invertible affine change of the independent variables over the localized polynomial ring in $t$. Irreducibility of $`\mathcal Z_A`$ persists there since adjoining $t$ and localizing preserve its prime ideal. No factors $t,1-2t$ divide $`Z_A`$ by its values at $0,1/2$. Thus $`Z_A`$ is irreducible in $\mathbb C[\mathbf c,t]$, has positive $t$-degree, and stays irreducible over $\mathbb C(\mathbf c)$ by primitivity. Similarly it stays coprime to nonzero $`W_A`$ and to the polynomials of the other connected masks at that multiplier.

Exclude the vanishing of the leading coefficients, the resultants of $`Z_A`$ with its derivative and with nonzero $`W_A`$, and the pairwise resultants of the connected masks. All are nonzero polynomials in the parameters. Degrees in $t$ are at most $3n$ and the coefficients have degree at most $n$ in the parameters. Thus each exclusion costs degree $O(n^2)$ by the determinant formula for resultants. Across all $p,x$ and pairs of masks there are $O(2^{4n})$ exclusions. Their product has degree less than $2^{5n}-1$ for large $n$, so it does not vanish everywhere on the stated grid by successive univariate interpolation. Fix any passing list. All roots of these connected denominators are simple, disjoint across masks at the given input, and genuine poles whenever the target count is nonzero.

## Bounding the number under growth

Write $d$ for the greatest size of a set of positions in $[0,n)$ with distinct binary sums. Under uniform exponential growth $d\gg n$ by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). Let $`Z^0_A`$ denote the return polynomial with every occupied weight equal to $t$. Then uniformly for small $s>0$,

~~~math
                    \ln Z^0_{[0,n)}(s)\ll n s^2.                      \tag{2}
~~~

To see this take a set attaining $d$ and all $2n-1$ translates by integers of absolute value at most $n-1$, restricted to $[0,n)$. Each site occurs $d$ times and every translated set has distinct binary sums since $x$ is invertible. Use $`X_i=\cos(2\pi yx^i/p)`$ with $y$ uniform modulo $p$. Fourier inversion gives the return polynomial as the mean of the product of $`1+2sX_i`$. Apply Hölder to the translated products with exponent $2n-1$ after raising each product to power $1/d$. With $a=(2n-1)/d=O(1)$, each resulting factor satisfies

~~~math
               (1+2sX_i)^a\le \exp(O(a^2s^2))(1+2asX_i).
~~~

The mean of the product of the last linear factors over any translate is one by distinctness. This proves (2). On $`|t|\le4/B`$ the absolute weights are at most $5/B$ for large $B$, so $`|Z_A(t)|\le Z^0_{[0,n)}(5/B)`$. Jensen's formula at center zero bounds the number of roots through radius $2/B$ by $O(n/B^2)$, proving the first assertion.

## A connected row of density tending to zero

Under failure the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives nontorsion algebraic units $\alpha$ of arbitrarily small positive log Mahler measure $H$. We may suppose no quotient of distinct conjugates is a root of unity. Indeed group conjugates by this equivalence relation and replace the unit by the product of the conjugates in its class. For class size $e$ the new degree is at most the original degree divided by $e$ by Galois symmetry. The class products have no torsion quotients between distinct classes, and summing the positive log moduli gives at most the original log measure. The product remains nontorsion.

Write $`S_U(\alpha)`$ for the log number of binary sums on a set $U$ of powers. Put $D=\deg\alpha$. We use the [limiting pressure estimate](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) in the following form. With $H\to0$ and $D\ln(6n)=o(nH)$,

~~~math
  H|U|-o(nH)\le S_U(\alpha)\le S_{[0,n)}(\alpha)
      \le nH+D\ln(1+2n),\qquad U\subseteq[0,n).                    \tag{3}
~~~

The upper bound is [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction). For the lower bound observe that at $`0<t\le1/2`$,

~~~math
          Z^0_U(t)\ge (1+2t)^{|U|}\exp(-S_U(\alpha)).
~~~

Indeed normalize by the first factor to obtain a return probability for independent differences of biased bits with probability of each nonzero sign $t/(1+2t)$. Apply Cauchy–Schwarz on their binary support. At $t=H/2$ the full $`Z^0_{[0,n)}`$ has log at most $`nP_\alpha(H)=o(nH)`$ by the cited pressure estimate. It dominates every submask count. This proves (3), including the uniformity over $U$. In particular the limiting log support per site $s(\alpha)$, existing by subadditivity at each unit, is $(1+o(1))H$ as $H\to0$.

For every unit $\beta$ with the same exclusion of torsion quotients and sufficiently small $h=\ln M(\beta)>0$, the graph on the first $m$ powers at $\beta$ is connected for all sufficiently large $m$ depending on $\beta$. Here and in (3) use returns in the number field. To verify this, take the gcd $g$ of all positive distances within primitive returns over all widths. There is a return since $`s(\beta)<\ln 2`$. If $g\ge2$ then every signed return splits by residue modulo $g$, giving $s(\beta)=s(\beta^g)$ by the direct product on words of length a multiple of $g$.

We recall why $s(\beta^g)\to0$ forces $h'=\ln M(\beta^g)\to0$ even for varying $g$. On length $m$ each rank-$`j`$ sublattice of the integral relations has log covolume at least $jh'$. Triangularize an integral basis by distinct increasing leading degrees, then orthogonalize. Each residual polynomial is a real multiple of the minimal polynomial in the polynomial ring with nonzero integral leading coefficient. Jensen's inequality on the unit circle bounds its coefficient norm below by $e^{h'}$. The [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) consequently yields

~~~math
                   48s(\beta^g)\ge\min(h',\ln\sqrt2).
~~~

Since $h'=gh$ by the exclusion of torsion quotients, the relation $s(\beta)=s(\beta^g)$ along any such sequence with $h\to0$ now gives $h\sim gh$ by (3), impossible. Thus $g=1$ for all sufficiently small $h$.

Choose a finite collection of primitive returns witnessing gcd one. In the two-sided graph using their translates there is a finite path from zero to one by Bézout. Translating the path together with its supporting returns connects all consecutive interior sites of a sufficiently long interval, leaving only bounded end strips. A fixed return translated to start at each left-end site, or to finish at each right-end site, joins it by repeated inward steps to the interior. This proves connectivity.

Take $q=\lfloor H^{-1/2}\rfloor$. The unit $\alpha^q$ has log measure $qH$ and degree $D$ with the same torsion exclusion. At sufficiently large $n$ the row

~~~math
                 C=\{q,2q,\ldots,\lfloor(n-1)/q\rfloor q\}
~~~

is connected, as is $`C\cup\{0\}`$. Moreover $`S_C(\alpha)=(1+o(1))nH`$ by (3) at $\alpha^q$. Here and below first take each fixed unit, then any sufficiently large $n$ for it, requiring also $D\ln(6n)/(nH)\to0$ along the sequence.

For **every** $A$ containing $C$ and excluding zero, let $A'$ be the connected component containing $C$ in the graph on $A$. Write $U=A\setminus A'$. Every equality of binary words splits across components since the difference is a signed return. Hence

~~~math
       S_U(\alpha)+S_{A'}(\alpha)=S_A(\alpha),\qquad
       S_{A'}(\alpha)\ge S_C(\alpha).
~~~

It follows from (3) that $`S_U(\alpha)=o(nH)`$ and therefore $`|U|=o(n)`$ uniformly in $A$. A primitive return on $`C\cup\{0\}`$ meeting zero, with sign chosen there to be negative, witnesses $`\mathcal W_{A'}\ne0`$. This is why a single fixed target works for the entire family.

## Many different pole sets

Keep $C$ and choose each other site of $[1,n)$ independently with probability $1/2$. Then $`|A|=(1/2+o(1))n`$ with probability tending to one. Inserting one mandatory site at real activity $t>0$ increases the unweighted polynomial by at most a factor two relative to averaging over inclusion and exclusion of that site. We have the sharper bound

~~~math
         \mathbb E_A Z_A^0(H)
             \le (1+2H)^{|C|} Z_{[0,n)}^0(H/2)=\exp(o(nH)).          \tag{4}
~~~

Indeed averaging the free sites gives activity $H/2$. At the mandatory sites one may multiply the Fourier integrand for the free sites by at most $1+2H$ per site, since all factors are nonnegative. Adding the missing sites at activity $H/2$ to that free-site count can only increase it. Here $`|C|=o(n)`$.

By Markov's inequality, with probability tending to one $`\ln Z^0_{A'}(H)\le\ln Z^0_A(H)=o(nH)`$. For example add $\sqrt{nH}$ to the logarithm of (4) to set the upper threshold. Thus there are $2^{n-o(n)}$ choices with this bound and $`|A'|=(1/2+o(1))n`$. They yield $2^{n-o(n)}$ different connected masks $A'$, since attaching $o(n)$ further sites allows only $2^{o(n)}$ possibilities by the binomial bound.

We verify the pole count uniformly on these masks. For $z$ in compact subsets of $\Re z>0$ set $u=\Re z$. At a Fourier phase $\theta$,

~~~math
 \big|1+2w_i(Hz)\cos\theta\big|
        \le (1+2Hu\cos\theta)\exp(O(H^2)).
~~~

For real $z>0$ the reverse comparison also holds with $\exp(-O(H^2))$. The constants are uniform in $i$. For $`0<u\le1`$ use monotonicity of $`Z^0_{A'}(Hu)`$. For $u>1$, each Fourier factor is at most the corresponding factor at $H$ times $\exp(2H(u-1)+O(H^2))$. Consequently

~~~math
           \frac1{nH}\ln |Z_{A'}(Hz)|\le(\Re z-1)_++o(1).
~~~

There is equality up to $o(1)$ on the positive real axis. Indeed the ordinary count $`Z^0_{A'}(Hu)`$ includes the empty word, and the lower bound used in (3) gives log at least $`|A'|\ln(1+2Hu)-S_{A'}(\alpha)\ge nH(u-1)-o(nH)`$.

By the [local potential argument for signed returns](the-two-circles-for-balanced-signed-returns.md#from-the-potential-to-the-circles) the normalized logarithms converge in local $L^1$ on $\Re z>0$ to $`(\Re z-1)_+`$. To recall the argument, the difference from the affine bound on each side of $\Re z=1$, made nonnegative by a vanishing constant on compact sets, is superharmonic. Its value tends to zero at a positive real interior point. Applying the mean inequality along chains of disks gives local $L^1$ convergence on each side. On every disk centered at zero the normalized logarithms have bounded $L^2$ norms by the disk argument in that proof, since $`Z_{A'}(0)=1`$ and the triangle bound on the larger disk gives $`\ln|Z_{A'}(Hz)|=O(nH)`$ as an upper estimate. Thus strips of vanishing width have negligible integral.

Taking the distributional Laplacian divided by $2\pi$ gives zero measure, normalized by $nH$, converging to $dy/(2\pi)$ on $z=1+\mathrm i y$. Take $B=\lfloor1/H\rfloor$. The scaled rectangle has boundary of limiting mass zero, and the limiting mass inside is $1/\pi$. This gives (1) for denominator roots. The argument holds along every sequence of selected masks, hence uniformly.

## Realizing the counts at primes and at multiple exact orders

For each fixed unit and all large $n$, the [prime ideal count](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval) gives a positive proportion of the $n$-bit primes with a square reduction $x$ of order greater than $\sqrt p$. Each nonzero signed value of length $n$ at $\alpha$ has absolute norm at most $`n^D e^{nH}<p`$, so the entire signed return graph and both counts for every mask agree after reduction. The grid choice now proves the assertion about simple poles without any common roots. Choosing $H$ sufficiently small depending on $\epsilon$, then $n$ sufficiently large depending on that unit, proves all the quantifiers above. In detail, a fixed error persisting for arbitrarily small $H$ and unbounded $n$ at each such unit would allow a diagonal choice satisfying all the displayed vanishing errors and the connectivity thresholds, a contradiction.

The same family of rational functions can occur repeatedly in the [many exact orders construction](how-many-exact-orders-share-one-endpoint-ratio.md#the-row-used-at-every-order). To specify this variant, freeze one such unit, a sufficiently long row width $n$, its grid list and its selected masks. At new bit lengths $N$ take an exponent $l$ with $`N/(n+1)<l<N/n`$. Read each selected word at the sites $li$, retaining the old weight $`w_i`$ at site $li$, with target one. At each of the indicated generators satisfying $x^l=b$ for the same reduction $b$ of $\alpha$, these are literally the old quotients. For the frozen row, every nonzero signed norm is eventually below the new prime.

One can require the same ordinary endpoint ratio above $1/2$ at width $N$ at all those generators as well. Choose the frozen $n$ from the arbitrarily large widths at which the next-power ratio at $\alpha$ with activity $1/2$ exceeds $1/2$. Indeed otherwise the binary collision probabilities would eventually decrease by a factor at most $3/4$ at each step by [the last-bit identity](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-integer-test-at-the-next-power), contradicting the lower bound $e^{-nH}(1+2n)^{-D}$ for small $H$. Both row support rates at $n,n+1$ are below the required absolute cutoff by packing. The [square-root interval construction (2)](how-many-exact-orders-share-one-endpoint-ratio.md#orders-above-the-square-root) therefore applies with this row. For every large $N$ it supplies at least $2^N/N^{2+\theta}$ primes, each with at least $\exp(0.38\ln N/\ln\ln N)$ distinct orders in $(\sqrt p,(p-1)/2]$, and $\gg N$ generators at each order. The embedding exponent $l$ may vary with the generator. The old quotients and the pole sets do not.
