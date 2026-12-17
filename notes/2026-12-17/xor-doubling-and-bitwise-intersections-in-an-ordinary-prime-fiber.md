# XOR doubling and bitwise intersections in an ordinary prime fiber

Let $`p`$ be an odd prime, let $`x\in\mathbb F_p^\times`$, and let $`b`$ be the largest number of sites among $`0,\ldots,n-1`$ on which all the binary subset sums of the powers $`x^i`$ are distinct. For signs $`\sigma_i\in\{-1,1\}`$ define the weighted bitwise intersection of two binary words by

~~~math
       L(y,z)=\sum_{i=0}^{n-1}\sigma_i x^i y_i z_i \quad\text{in }\mathbb F_p.
~~~

Let $`Y,Z`$ be independent random words. Their min-entropy deficits relative to the uniform binary cube are $`r_Y=\ln(2^n\max_y\Pr(Y=y))`$ and $`r_Z=\ln(2^n\max_z\Pr(Z=z))`$. The bits within either word can have arbitrary dependence.

**Theorem.** There is an absolute $`C`$ such that, for $`0<\epsilon\le1/2`$, $`p>\lceil 8/\epsilon\rceil`$ and $`r_Y+r_Z\le n(\ln2-\epsilon)`$, every function $`a`$ from the binary cube to $`\mathbb F_p`$ satisfies

~~~math
            \Pr\{L(Y,Z)=a(Y)\}\le 2\exp\{-e^{-C/\epsilon^3}b\}.        \tag{1}
~~~

The entropy threshold is sharp for the two-source statement. At even $`n`$, take independent uniform words supported on the first and last halves respectively. Their total deficit is $`n\ln2`$, and the intersection always vanishes.

For the ordinary endpoint map $`T(v)=\sum_{i<n}v_ix^i`$, let $`F`$ be any full nonempty fiber, let $`r=\ln(2^n/|F|)`$ and put $`K=|F\oplus F|/|F|`$, where $`\oplus`$ denotes bitwise XOR. Then

~~~math
  2r\le n(\ln2-\epsilon)
       \quad\Longrightarrow\quad
       \ln(2K)\ge e^{-C/\epsilon^3} b.                                  \tag{2}
~~~

If $`F`$ is a largest fiber, the number of distinct ordinary subset sums is at least $`e^r`$. At every sufficiently large prime of bit width $`n=\lceil\log_2p\rceil`$ and every multiplier of order at least $`n`$, the proved dissociation bound gives $`b\gg n(\ln\ln n/\ln n)^3`$. Thus along any such sequence the condition $`\ln K=o(n(\ln\ln n/\ln n)^3)`$ forces

~~~math
     \liminf_{n\to\infty}\frac{\ln|\{T(v):v\in\{0,1\}^n\}|}{n}
                   \ge \liminf_{n\to\infty}\frac{r}{n}\ge\frac{\ln2}{2}.
~~~

For instance this holds whenever $`K`$ grows at most polynomially in $`n`$. Estimate (2) also gives $`r/n\ge(\ln2)/2-O_\delta((\ln n)^{-1/3})`$ if $`\ln(2K)\le b^{1-\delta}`$ for fixed $`0<\delta<1`$. Apply (2) with $`\epsilon=(2C/(\delta\ln b))^{1/3}`$ at all sufficiently large widths. A sequence with vanishing ordinary growth rate must therefore have For instance this holds whenever $`K`$ grows at most polynomially in $`n`$. Estimate (2) also gives $`r/n\ge(\ln2)/2-O_\delta((\ln n)^{-1/3})`$ if $`\ln(2K)\le b^{1-\delta}`$ for fixed $`0<\delta<1`$. Apply (2) with $`\epsilon=(2C/(\delta\ln b))^{1/3}`$ at all sufficiently large widths. \ln(2K)\gg b`$. [All-prime lower bound for the dissociated rank, equation (4)](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

## A spectral estimate from translated dissociated masks

Write $`S(h)=n^{-1}\sum_{i<n}\cos(2\pi h x^i/p)`$ for $`h\in\mathbb F_p`$. For $`h`$ uniform and $`v\in\mathbb R`$, the estimate we need is

~~~math
                  \mathbb E_h e^{v S(h)}
                     \le \exp\left(\frac{(2n-1)v^2}{2nb}\right).
                                                                         \tag{3}
~~~

Choose a dissociated mask of size $`b`$. Its $`2n-1`$ integer translates by $`1-n,\ldots,n-1`$, intersected with the word, contain each site exactly $`b`$ times. Each translate is still dissociated. On a translated mask $`J`$ the chord bound for the exponential on $`[-1,1]`$ gives $`\mathbb E_h \exp(t\sum_{i\in J}\cos(2\pi h x^i/p))\le(\cosh t)^{|J|}`$. Indeed every nonconstant term of the product of the chord bounds integrates to zero by dissociation. Applying Hölder over the translates with $`t=(2n-1)v/(nb)`$, then using $`\ln\cosh t\le t^2/2`$, proves (3). This argument applies at all word lengths and orders.

## A complete bipartite array of predictions

Put $`J(y,z)=\mathbf1_{L(y,z)=a(y)}`$ and $`\eta=\mathbb E J(Y,Z)`$. For any positive integer $`t`$ take $`t`$ independent copies $`Y_j`$ and $`t`$ independent copies $`Z_k`$, independently on the two sides. The probability that all $`t^2`$ predictions hold is at least $`\eta^{t^2}`$. Conditioning first on the $`Y_j`$ expresses the joint probability as the expectation over those rows of $`(\mathbb E_Z\prod_j J(Y_j,Z))^t`$. Jensen bounds this below by $`(\mathbb E_Z(\mathbb E_Y J(Y,Z))^t)^t\ge\eta^{t^2}`$.

Let $`e(v)=e^{2\pi i v}`$. Fourier inversion in $`\mathbb F_p^{t\times t}`$ gives the probability of the joint event by averaging its character correlations over a uniform frequency matrix $`\Lambda`$. For $`\Theta\in(\mathbb R/\mathbb Z)^{t\times t}`$ define the complex matrix on $`t`$-bit words

~~~math
       W(\Theta)_{u,v}=2^{-t}e(u^{\mathsf T}\Theta v),
       \qquad u,v\in\{0,1\}^t.
~~~

The operator is normalized for uniform counting on both sides. At each frequency, the absolute correlation is at most

~~~math
   \min\left(1,\ \exp\big(t(r_Y+r_Z)/2\big)
                \prod_{i\lt n}\|W(x^i\Lambda/p)\|_{\mathrm{op}}\right).     \tag{4}
~~~

Here division by $`p`$ embeds each entry of $`\mathbb F_p`$ in $`\mathbb R/\mathbb Z`$ as an additive group. To check (4), first use fair bits on the two arrays and take the tensor product of the one-site matrices. The target phases depend only on the left array, so their multiplication preserves its Euclidean norm. The product density for the $`t`$ left rows has squared norm relative to uniform measure at most $`\exp(tr_Y)`$, since each single density has mean one and maximum $`\exp(r_Y)`$. The right array costs $`\exp(tr_Z)`$ in squared norm. Cauchy–Schwarz and the tensor norm identity give the claim. A negative site sign conjugates the one-site matrix and preserves its norm.

## A trace polynomial and its constant coefficient

Take an integer $`l\ge2`$ and write $`\Phi(\Theta)=\mathop{\rm Tr}((W(\Theta)W(\Theta)^*)^l)`$. This is a nonnegative real trigonometric polynomial. Its Fourier coefficients are nonnegative and total one since $`W(0)`$ has a single singular value equal to one. Its integer Fourier indices have entries of magnitude at most $`l`$. The constant coefficient $`\mu`$ obeys

~~~math
                       \mu\le 2^{l^2+1-(l-1)t}.                         \tag{5}
~~~

Indeed, in the trace expansion sum over left words $`u^1,\ldots,u^l`$ and right words $`v^1,\ldots,v^l`$ with the normalization $`2^{-2lt}`$. The frequency vanishes precisely when $`\sum_{s=1}^l(u^s-u^{s+1})(v^s)^{\mathsf T}=0`$ for cyclic superscripts. For each left coordinate take its binary trajectory $`\alpha\in\{0,1\}^l`$ and write $`D\alpha`$ for its vector of cyclic differences. Let $`V`$ be the real span of the $`t`$ difference vectors and write $`j=\dim V`$. There are at most $`\sum_{j=0}^l(2^l)^j\le2^{l^2+1}`$ candidate spaces, since a basis can be selected among differences of binary trajectories. Given $`V`$, each left trajectory belongs to $`D^{-1}V`$, of dimension $`j+1`$ since $`V`$ lies in the image of $`D`$ and $`\dim\ker D=1`$. Every right trajectory belongs to $`V^\perp`$, of dimension $`l-j`$. A real subspace of dimension $`k`$ contains at most $`2^k`$ binary vectors by projection onto independent coordinates. Thus there are at most $`2^{(j+1)t+(l-j)t}=2^{(l+1)t}`$ arrays per space. Multiplying by the normalization proves (5).

For $`p>l`$ every nonzero Fourier index $`M`$ of $`\Phi`$ gives a nonzero linear functional $`\langle M,\Lambda\rangle`$ over the field, hence one uniform scalar frequency. As the coefficients of $`\Phi`$ are symmetric, the centered site average $`n^{-1}\sum_i\Phi(x^i\Lambda/p)-\mu`$ is a nonnegative weighted sum of $`S(\langle M,\Lambda\rangle)`$ with weights totaling $`1-\mu`$. Add weight $`\mu`$ at zero value. Jensen's inequality for the exponential and (3) therefore bound the upper tail at each $`s>0`$ by $`\exp(-b s^2/4)`$. Independence of these scalar readings is unnecessary.

Outside this exceptional set the product of norms in (4) is at most $`(\mu+s)^{n/(2l)}`$. This follows from $`\|W\|_{\mathrm{op}}^{2l}\le\Phi`$ and the arithmetic–geometric mean inequality over the sites. Set

~~~math
 l=\lceil 8/\epsilon\rceil,\qquad t=\lceil 32l/\epsilon\rceil,\qquad
 s=2^{l^2+1-(l-1)t}.
~~~

Then $`\mu+s\le2s`$, and $`((\ln2)/(2l))+(l^2+2)(\ln2)/(2lt)\le\epsilon/4`$. On the retained frequencies (4) is at most $`\exp(-\epsilon tn/4)`$ whenever $`r_Y+r_Z\le n(\ln2-\epsilon)`$. Consequently

~~~math
              \eta^{t^2}\le e^{-b s^2/4}+e^{-\epsilon tn/4}.
~~~

Here $`b\le n`$, $`t=O(\epsilon^{-2})`$ and $`s\ge\exp(-O(\epsilon^{-3}))`$. Taking the $`t^2`$th root proves (1) with an absolute $`C`$.

## From intersection prediction to XOR doubling

Fix a pivot $`u\in F`$. For independent uniform $`v,w\in F`$, the masks $`y=u\oplus v`$ and $`z=u\oplus w`$ each have deficit $`r`$. Put $`\sigma_i=(-1)^{u_i}`$. The linear sums $`\sum_i\sigma_i x^iy_i`$ and $`\sum_i\sigma_i x^iz_i`$ both vanish. Since binary XOR on two bits is $`y_i+z_i-2y_iz_i`$, we have $`T(u\oplus v\oplus w)-T(u)=-2L(y,z)`$. Thus the XOR of the three words belongs to $`F`$ exactly when $`L(y,z)=0`$.

Averaging over $`u`$ as well, this probability is $`E_\oplus(F)/|F|^3`$, where $`E_\oplus(F)`$ counts ordered quadruples with the two pairwise XORs equal. Cauchy–Schwarz on their representation counts gives $`E_\oplus(F)\ge |F|^4/|F\oplus F|`$. Applying (1) for every fixed pivot proves (2). The same upper bound for the normalized energy holds for a nonempty subset of a fiber, since membership of the three-word XOR in that subset still implies zero intersection endpoint.

## The degree-ten benchmark

There are actual prime fibers with exponential XOR doubling at a small log measure. For the degree-ten Lehmer polynomial $`P`$, its real Salem root $`\tau=1.17628\ldots`$ satisfies $`\tau^5>2`$ and $`\ln\tau<(\ln2)/2`$. At any sufficiently large prime with a scalar root $`x`$ of $`P`$, take $`n=\lceil\log_2p\rceil`$. All binary word equalities at $`x`$ lift to $`\tau`$. Indeed a signed word of width $`n`$ nonzero at $`\tau`$ has nonzero absolute resultant with $`P`$ of logarithm at most $`10\ln n+(n-1)\ln\tau<\ln p`$ eventually. It cannot vanish at $`x`$. Native equalities specialize, and the same norm argument on $`T^j-1`$ for $`1\le j<n`$ ensures order at least $`n`$. Given any finite set of primes, take a sufficiently large positive integer divisible by all of them. The polynomial value is greater than one and congruent to one at each listed prime, so it has a prime divisor outside the list. [The degree-ten Salem polynomial, Hironaka](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3)

Every fifth site is dissociated at $`\tau`$ by domination of the highest power in a signed sum. Hence $`b\ge\lceil n/5\rceil`$ at $`x`$. The native endpoints are order-lattice points with conjugate moduli bounded by $`n\max(1,|\alpha|)^{n-1}`$ at each conjugate $`\alpha`$ of $`\tau`$. Enlarging this box by a fixed bounded fundamental cell gives at most $`\exp(n\ln\tau+O(\ln(2n)))`$ endpoints. Thus any largest fiber has $`r\le n\ln\tau+O(\ln(2n))`$. Equation (2) yields $`K\ge\exp(c_0n)`$ at every sufficiently large such prime with an absolute $`c_0>0`$. In particular a polynomial bound for $`K`$ across a small-measure range containing this benchmark would already fail. [Fixed-unit lattice count, Lemma 16](https://arxiv.org/pdf/1510.04043#page=18)

For fixed units of sufficiently small positive log measure, prescribing all four vertices of one binary square gives a more precise estimate of the doubling exponent at their prime reductions. [Pinned cube estimate](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md)

## A restricted case sufficient for the full growth bound

Set $`n=\lceil\log_2p\rceil`$, $`Y=|\{T(v):v\in\{0,1\}^n\}|`$ and $`g=\ln Y/n`$. Choose any largest fiber $`F`$, with $`r`$ and $`K`$ as above. The elementary inequalities $`K\le e^r\le Y`$ hold at every multiplier. Put $`\varepsilon(g)=\exp(-1/\sqrt g)`$. The following assertions are equivalent.

1. There is $`c>0`$ such that $`g\ge c`$ at every sufficiently large prime and every multiplier of order at least $`n`$.
2. There are $`c>0`$ and a density-one set of primes such that $`g\ge c`$ at every sufficiently large prime of that set and every multiplier satisfying

~~~math
       \sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2,\qquad
                        K\ge Y^{\,1-\varepsilon(g)}.                     \tag{6}
~~~

There are two nonnegative losses between $`K`$ and $`Y`$,

~~~math
 \ln(Y/K)=(\ln Y-r)+\ln(2^n/|F\oplus F|).
~~~

Thus the last condition in (6) simultaneously controls the excess of the largest fiber over the mean fiber and the loss of XOR sums from the full word space. In particular the binary affine span of $`F`$ has codimension at most $`\varepsilon(g)\ln Y/\ln2`$, since $`F\oplus F`$ lies in its translation space.

In (6) one may also impose the following finite condition. Take $`k=\max\{2,\lfloor\log_2(1/g)/3\rfloor\}`$, $`q=2^k`$, and draw a uniform affine map from $`\mathbb F_2^k`$ to the word space, using independent directions. Read the ordinary endpoints at all its vertices to obtain a random $`q`$-tuple. Require its largest atom to be at most $`Y^{-q(1-\varepsilon(g))}`$. The strengthened restricted assertion still suffices. The equivalence concerns the existence of a positive exponent. The two exponents need not be identified by this argument.

The forward implication follows by restriction. If the first assertion fails, there are primes tending to infinity and eligible multipliers with $`g\to0`$. Their largest atoms have negative log at most $`ng`$. The all-prime inverse theorem therefore supplies nontorsion algebraic units with arbitrarily small positive log measure $`H`$. Fix one of them before varying the reducing prime. [Inverse theorem at the natural width](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

At every sufficiently large prime with a scalar reduction of this fixed unit, the entire natural-width partition agrees with the native partition by the signed-word resultant bound. Let $`o_\alpha(1)`$ denote an error tending to zero with the width for this fixed unit. The native lattice count and the pinned four-vertex estimate give, uniformly over reductions and the choice of largest fiber,

~~~math
 g\le H+o_\alpha(1),\qquad
 \frac{\ln K}{n}\ge H(1-Ce^{-c_1/H})-o_\alpha(1).
~~~

Consequently $`g\ge H/2`$ eventually for small fixed $`H`$, and $`\ln(Y/K)/n\le CH e^{-c_1/H}+o_\alpha(1)`$. Since $`g\varepsilon(g)\ge(H/2)e^{-\sqrt{2/H}}`$, the inequality for $`K`$ follows at all sufficiently large widths. [Pinned XOR rate and transfer](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md)

For the additional condition, $`H/2\le g\le2H`$ implies $`qH\le C H^{2/3}`$ for sufficiently small $`H`$. The pinned bound applies to each prescribed tuple of native endpoints, with probability at most $`\exp[-qnH(1-Ce^{-c_2/(qH)})]`$. Since $`\exp(-c_2/(CH^{2/3}))=o(\exp(-\sqrt{2/H}))`$ as $`H\downarrow0`$, we have $`H(1-Ce^{-c_2/(qH)})\ge g(1-\varepsilon(g))`$ for all sufficiently large widths for this unit. This proves the required upper bound on the largest tuple atom. [Bound for each prescribed tuple, equation (4)](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md#pinning-the-vertices)

For every fixed unit of sufficiently small $`H`$, a positive lower proportion of primes admits a scalar reduction in the order interval of (6). The proof counts degree-one primes after adjoining a square root of the unit and uses norms to bound the contribution of small orders. Such primes meet every density-one set at arbitrarily large widths. Given the constant in assertion 2, choose $`H`$ sufficiently small with $`2H<c`$. All the finite conditions hold on these large reductions, whereas $`g\le2H<c`$. This proves the converse, including the additional condition. A uniform lower bound for $`g`$ on the restricted class (6) remains open. [Positive-proportion order interval, equation (3)](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)
