# The collision probability for two rows at a rational offset

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of binary subset sums on the first $`n`$ powers. Choose positive integers $`w,b,j`$ with $`b(w-1)+j<n`$ such that the two progressions below are disjoint. Translating both by the same starting exponent scales all sums by the same unit. Take the two sets of sites $`bi`$ and $`j+bi`$ for $`0\le i<w`$. Denote by $`S_1,S_2`$ the support sizes on the first row and on the union, respectively. Write $`C_1,C_2`$ for the probabilities that two independent fair binary words have equal endpoints on those same sets of sites.

**Theorem.** Put $`\epsilon=10^{-7}`$ and $`B=b/\gcd(b,j)`$. Write $`\theta_0`$ for the real root greater than one of $`t^3-t-1`$, set $`z_0=\sqrt{1-\theta_0^{-2}}`$, and define

~~~math
 I_0=\tfrac12\big((1+z_0)\ln(1+z_0)+(1-z_0)\ln(1-z_0)\big),\qquad
 \mu_{\rm rec}=(1+2e^{-I_0})/8<0.323 .
~~~

Suppose that either $`w\le663`$ or

~~~math
 B\ \ge\ \tfrac12\ln(2w^2)\,\ln^3(6w).
~~~

If $`Y_n(x)\le e^{n/55}`$, then

~~~math
 S_2\ \ge\ e^{-2\epsilon w}\min\{S_1^2,(2+\sqrt2)^w\},
 \qquad C_2\ \le\ e^{2\epsilon w}\max\{C_1^2,\mu_{\rm rec}^w\}.
~~~

At $`w\le663`$ the exponential error factors can be removed, $`S_1=2^w`$, and $`C_1=2^{-w}`$. In particular seeing fewer than $`(2+\sqrt2)^w`$ two-row sums, or collision probability greater than $`\mu_{\rm rec}^w`$, forces $`Y_n(x)>e^{n/55}`$ at every eligible prime. The test uses just one offset, including one at which the two row values have mixed collisions. Previous offset bounds controlled how many choices of $`j`$ could admit a mixed collision. [Four exceptional offsets](../2026-12-14/four-exceptional-offsets-for-two-rows-of-binary-powers.md)

## When equality of sums has a single rational slope

Suppose $`Y_n(x)\le e^{n/55}`$. There is one marked nontorsion unit $`\alpha`$ such that, on any selection of $`m`$ original positions, each modular value comes from at most $`e^{\epsilon m}`$ different values at $`\alpha`$. Moreover $`\deg(\alpha^b)\ge1326`$ for every $`b`$. The degree bound follows from the relative norm to the powered field and the height estimate at degree 1325. [All-mask transfer, relative norm and degree bound](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md)

Work at $`\beta=\alpha^b`$. If different pairs of row values always give different totals, the native two-row support is the square of the native one-row support. Independence likewise squares the one-row collision probability. Otherwise two distinct row-value pairs yield a relation $`\alpha^j=P(\beta)/Q(\beta)`$, where $`P,Q`$ are nonzero signed polynomials of degree below $`w`$ with $`P(\beta)Q(\beta)\ne0`$. Here and below signed polynomials have coefficients in $`\{-1,0,1\}`$. If either row has an internal binary collision at $`\beta`$, its degree is less than $`w`$ and $`\ln M(\beta)\le\ln w`$. If two different rational functions represent slopes of mixed collisions, clearing the cross product gives a nonzero polynomial vanishing at $`\beta`$ of degree at most $`2w-2`$ and coefficient one-norm at most $`2w^2`$. Thus in this case $`\ln M(\beta)\le\ln(2w^2)`$, by divisibility of integral polynomials and the one-norm bound for Mahler measure. When $`w\le663`$, both alternatives violate the lower bound on the degree.

For the stride-dependent criterion, put $`g=\gcd(b,j)`$. By Bézout, $`\gamma=\alpha^g`$ is a product of integer powers of $`\alpha^j`$ and $`\beta`$, hence belongs to $`\mathbb Q(\beta)`$. Since $`\beta=\gamma^B`$ the two fields are equal and $`\ln M(\beta)=B\ln M(\gamma)`$. The internal-collision and multiple-slope alternatives each give $`2\le\deg\gamma\le2w`$. Voutier's lower bound $`\ln M(\gamma)>2/\ln^3(3\deg\gamma)`$ excludes both at the stated $`B`$. His other bound also suffices once $`B>C\ln^4(2w)/(\ln\ln(4w))^3`$ for a large absolute $`C`$. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

In the remaining mixed case the rows are individually dissociated and there is exactly one rational function $`R=P/Q`$ for all mixed collisions. A signed monomial slope would give $`\alpha^{j-bt}=\pm1`$, forcing $`j=bt`$ with positive sign by nontorsion. Disjointness would then give $`t\ge w`$, whereas a quotient of two nonzero polynomials of degrees below $`w`$ has order at zero at most $`w-1`$. A monomial slope from signed polynomials has scalar coefficient $`\pm1`$ by their lowest nonzero coefficients. The partition of pairs of binary polynomials by the value of their sum at $`\alpha`$ now agrees exactly with the partition by their formal sum $`A(T)+R(T)D(T)`$. Indeed, any nonidentical equal pair must give the same formal ratio of signed differences, and any formal equality specializes at $`\beta`$. It remains to count the formal sums.

## The support of two formally aligned binary rows

Let $`A,D`$ range over binary polynomials of degree below $`w`$. After interchanging the two rows and complementing one if necessary, write $`R=T^v U/V`$ with $`v\ge0`$, $`U(0)=V(0)=1`$, and $`U,V`$ coprime in $`\mathbb Z[T]`$. The normalization follows by cancellation from signed numerator and denominator. Complementation translates the support. Define $`d=\max(v+\deg U,\deg V)`$. An equality between two inputs has differences of the form

~~~math
          (\Delta A,\Delta D)=(-T^v U H,V H),\qquad \deg H\lt w-d .
~~~

In particular if $`d\ge w`$ the addition is injective. Otherwise write $`h=w-d`$. The coefficients $`D_0,\ldots,D_{h-1}`$ of one input distinguish it from all other inputs with the same formal sum: if these coefficients of the difference vanish then $`T^h\mid H`$, forcing $`H=0`$.

Let $`s\ge1`$ be the first nonconstant index in the Taylor expansion $`U/V=1+aT^s+\cdots`$, so $`a`$ is a nonzero integer and $`s\le d`$ by $`U\ne V`$. At aligned site $`i`$ let $`Z_i=A_{v+i}+D_i`$. The output coefficient at degree $`v+i`$ is $`Z_i`$ plus a known linear combination of $`D_0,\ldots,D_{i-s}`$, with last coefficient $`a`$ when $`i\ge s`$. On the $`h`$ aligned sites, follow each chain of positions of the same residue modulo $`s`$. At an aligned site the current sum $`Z_i`$ can be 0, 1 or 2. At a middle value 1 the choice of $`D_i`$ can be deferred, since either 0 or 1 gives that same sum. Call the site ambiguous in this case. The next site on its chain is the first coefficient affected separately by this bit.

If the preceding site on the chain was determined, the current output has two choices leaving $`D_i`$ determined and one leaving it ambiguous. If the preceding site was ambiguous, the new coefficient, apart from known terms, belongs to $`\{0,1,2\}\cup(a+\{0,1,2\})`$. This union contains the two distinct middle values $`1,1+a`$ and at least two other values. For each middle value choose the corresponding previous bit and leave the current bit ambiguous. For two other values choose one realization each, determining both bits. Thus the transition counts, in order determined then ambiguous, are at least

~~~math
                  T=\begin{pmatrix}2&1\\2&2\end{pmatrix}.
~~~

This choice is decodable in coefficient order, including when several chains interlace. In computing the coefficient at $`v+i`$, every bit strictly before $`i-s`$ has already been recovered at its next chain site, and digits strictly between $`i-s`$ and $`i`$ have no effect on that coefficient. The code fixes one realization of the *previous* bit for each distinct output even when the output leaves the current bit ambiguous. At a chain's final site fix a canonical value for any remaining ambiguity. Each chain starts in the determined state.

A chain of length $`r`$ gives at least $`(1,0)T^r(1,1)^{\mathsf T}`$ output choices. This is $`a_0\lambda^r+(1-a_0)(2-\sqrt2)^r`$, where $`\lambda=2+\sqrt2`$ and $`a_0=\lambda/4`$, by the eigenvalues and the counts one and three at lengths zero and one. The lower bound multiplies over the chains since at every prefix the available transition counts depend only on the state of the current chain. The $`v`$ initial $`A`$ bits are read directly. The output prefix through degree $`v+h-1`$ determines them and all chain choices, including the first $`h`$ bits of $`D`$. For each such choice the $`2d-v`$ remaining bits can vary freely without collisions by the difference-polynomial argument above. There are $`m=\min(h,s)\le d`$ chains. The resulting support is at least $`4^d a_0^m\lambda^{w-d}\ge\lambda^w`$.

## A collision bound for the fair distribution

For the equality of two independent fair pairs the input differences are independent, with probabilities $`(1/4,1/2,1/4)`$ at $`-1,0,1`$. The initial and trailing forced digits outside the $`h`$ aligned pairs together cost at most $`4^{-d}`$: the first $`v`$ differences in $`A`$ must be zero, and for any consistent prefix the remaining $`2d-v`$ differences are uniquely determined since $`\deg H<h`$. At each aligned position the next pair must satisfy $`\Delta A_{v+i}+\Delta D_i=c_i`$, where $`c_i`$ depends on $`\Delta D_\ell`$ only for $`\ell\le i-s`$. Let $`p(c)`$ be the probability that two independent difference digits sum to $`c`$. At $`c=0`$ it is $`3/8`$, and conditional on this sum either digit has largest probability $`2/3`$. At $`c=\pm1`$ it is $`1/4`$ and the conditional digit has two equiprobable values. At $`c=\pm2`$ it is $`1/16`$.

Generate the prefixes using the transition probabilities for $`\Delta D_i`$ conditional on the required sum $`c_i`$, chosen arbitrarily if $`p(c_i)=0`$. The success probability of the prefix is the expectation of $`\prod_{i<h}p(c_i)`$ under these transitions. Set $`\phi=(1+\sqrt5)/2`$, $`F(0)=\phi`$ and $`F(c)=1`$ for $`c\ne0`$. At a nonterminal site $`c_{i+s}`$ is an affine function of $`\Delta D_i`$ with nonzero slope when digits before $`i`$ are fixed. It follows that

~~~math
 \mathbb E[p(c_i)F(c_{i+s})\mid \Delta D_0,\ldots,\Delta D_{i-1}]
              \le \mu F(c_i),\qquad \mu=(3+\sqrt5)/16 .
~~~

Indeed, when $`c_i=0`$ the bound on the left is $`\phi/4+1/8`$. When $`|c_i|=1`$ it is $`(\phi+1)/8`$. For $`|c_i|=2`$ the bound $`\phi/16`$ is even smaller. The positive vector $`(\phi,1)^{\mathsf T}`$ is an eigenvector of the matrix with rows $`(1/4,1/8)`$ and $`(1/8,1/8)`$, of eigenvalue $`\mu`$.

On a terminal site $`p(c_i)/F(c_i)\le1/4`$. Telescope the factors $`F`$ along each chain, retaining $`p(c_i)F(c_{i+s})/F(c_i)`$ at internal sites, $`p(c_i)/F(c_i)`$ at terminals and one initial factor $`F(0)=\phi`$ per chain. Each internal factor is measurable after choosing digit $`i`$. Bound the terminal factors, then apply the conditional inequality in reverse order of the internal sites. The collision probability is at most

~~~math
   4^{-d}\mu^{h-m}(\phi/4)^m \ \le\ \mu^w .
~~~

For the last inequality use $`m\le d`$, $`4\mu>1`$, and $`\phi<16\mu^2`$.

**Sharpness over the rationals.** For the formal slope $`R=1+T`$, the exact $`w`$th-root limits of support and collision probability are $`\lambda`$ and $`\mu`$. For support, the only unread bit affecting the next coefficient is the preceding $`D`$ bit. If that bit is fixed the transition counts are exactly $`(2,1)`$. If it is ambiguous the four outputs have exactly two determined and two ambiguous successor states. The last output coefficient, the last $`D`$ bit, offers one or two terminal choices. For collision probability, the required sum at the next site is precisely the negative of the preceding difference digit. The only states are zero and absolute value one, and their exact transition masses are the two rows of the matrix above. The initial and required terminal states are both zero. Diagonalization, or the positive-matrix theorem, gives the asserted limits. This example establishes sharp constants for the formal comparison.

## The sharper collision bound from reciprocity

The marked unit $`\alpha`$ has $`\ln M(\alpha)<3/160`$. Thus it is reciprocal by Smyth's bound, and conjugation from $`\alpha`$ to $`\alpha^{-1}`$ takes $`\beta`$ to $`\beta^{-1}`$. In the mixed case this gives $`R(\beta)R(\beta^{-1})=1`$. In fact $`R(T)R(T^{-1})=1`$ as rational functions. Otherwise clearing the original signed numerator and denominator against their reversals of common width $`w`$ gives a nonzero integral polynomial vanishing at $`\beta`$ of degree at most $`2w-2`$ and one-norm at most $`2w^2`$. The same two alternatives on $`w,B`$ that excluded distinct slopes exclude this polynomial.

Thus $`|R(e^{it})|=1`$ almost everywhere. The nonconstant part $`U/V`$ has the same property. In particular $`U(T)U(T^{-1})=V(T)V(T^{-1})`$. Since $`U,V`$ are coprime and have nonzero constant terms, they have the same degree, and each irreducible factor of $`V`$ has its reciprocal in $`U`$ with the same multiplicity. This follows either by comparing the roots on the two sides or by factoring Laurent polynomials. The degree is positive since the slope is nonmonomial. Each such factor has unit outer coefficients, by divisibility of the original signed denominator after removing its initial monomial. None is self-reciprocal. Therefore some root $`\xi`$ of $`V`$ is a nonreciprocal, nontorsion algebraic unit of Mahler measure at least $`\theta_0`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For a formal collision, Parseval applied to $`\Delta A=-R\Delta D`$ gives equality of the squared coefficient norms, hence equality of the numbers of nonzero difference digits. Write this number as $`l`$. The probability of that particular signed difference pair is $`4^{-w}4^{-l}`$. Sum over $`\Delta D`$, since $`\Delta A`$ is uniquely determined. Dropping the requirement that the latter has signed digits leaves the bound

~~~math
 C_{\mathrm{native}}\ \le\ (3/8)^w\,\mathbb P[D_*(\xi)=0],
~~~

where $`D_*`$ has independent digits with probabilities $`(1/6,2/3,1/6)`$ at $`-1,0,1`$. Indeed the weights $`4^{-l}`$ sum to $`(3/2)^w`$ over all ternary words, and in every collision $`V\mid \Delta D`$.

Produce each tilted digit by retaining an independent fair-bit difference with probability $`2/3`$, otherwise setting it to zero. Conditional on the retained sites, the event $`D_*(\xi)=0`$ is a collision between two independent fair words on that mask. Its probability is at most the largest atom, bounded by $`e^{-m I_0}`$ for $`m`$ sites by the native all-mask estimate and the increase of the rate with $`\ln M(\xi)`$. Averaging the binomial mask size gives $`C_{\mathrm{native}}\le[(1+2e^{-I_0})/8]^w`$. This improves the unrestricted sharp formal constant $`\mu=(3+\sqrt5)/16>0.327`$. For example $`\theta_0>1.3247`$ by substitution in its cubic, and direct evaluation with this lower value in the increasing rate gives $`\mu_{\mathrm{rec}}<0.323`$. [Native estimate for an arbitrary mask](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)

At a modular value whose fiber contains at most $`L`$ native values, support drops by at most a factor $`L`$, and the squared mass of the merged atom is at most $`L`$ times the sum of squared native masses by Cauchy–Schwarz. Native one-row support is at least $`S_1`$ and native collision probability at most $`C_1`$. Using $`L=e^{2\epsilon w}`$ proves the two inequalities in the theorem, including its injective row-pair branch. For $`w\le663`$ we have $`L<2`$ so the partition transfers exactly.

The unrestricted positive exponent still requires control of collisions involving growing numbers of rows. These estimates bound how much a single relative shift can identify two rows.
