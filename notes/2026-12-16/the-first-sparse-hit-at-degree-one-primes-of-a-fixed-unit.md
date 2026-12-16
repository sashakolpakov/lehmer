# The first sparse hit at degree-one primes of a fixed unit

Let $\alpha$ be a nontorsion algebraic unit, $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, and $H=\ln M(\alpha)$. At a degree-one prime ideal $\mathfrak p$ with residue field $\mathbb F_p$, put $x=\alpha\bmod\mathfrak p$. For two nonzero integer polynomials $w,v$ allow

~~~math
 \|w\|_1,\|v\|_1\le4,\qquad
 \max\operatorname{supp}w<\min\operatorname{supp}v,\qquad
 5w(x)=4v(x)\ne0 .
~~~

Call $R(\mathfrak p)$ the least total exponent span $\deg v-\min\operatorname{supp}w$ of such a pair, with value $+\infty$ if none exists. Let $\pi_1(X)$ count degree-one prime ideals of $K$ with norm at most $X$. For each fixed $t>0$,

~~~math
 \limsup_{X\to\infty}
 \frac{\#\{\mathfrak p:N\mathfrak p=p\le X,\ R(\mathfrak p)\le t p^{1/8}\}}
      {\pi_1(X)}
 \ \le\ \frac{t^8 H}{45}.                                      \tag{1}
~~~

If $\alpha$ is reciprocal, meaning its inverse is a conjugate, then $R(\mathfrak p)\le(4+o(1))p^{1/4}$ on a set of degree-one prime ideals of natural density one. In particular, $p^{1/8}/f(p)<R(\mathfrak p)\le(4+o(1))p^{1/4}$ there for any prescribed $f(p)\to\infty$, after another density-zero exclusion. Equation (1) bounds the frequency at the lower end of this interval. Whether a fixed multiple of $p^{1/8}$ captures a positive frequency remains open.

All prime limits here first fix $\alpha$. A rational prime with several degree-one places contributes once for each place. The prime ideal theorem gives $\pi_1(X)\sim X/\ln X$, since ideals of residue degree at least two above rational primes of size at most $\sqrt X$ contribute at most $d\sqrt X$ prime ideals of norm at most $X$. Imposing $\operatorname{ord}_p(x)\ge n=\lceil\log_2p\rceil$ preserves both assertions. Indeed discarded places with $p\le X$ divide some $\alpha^j-1$ for $j\le\lceil\log_2 X\rceil$. The sum of their logarithmic norms is $O_\alpha((\ln X)^2)$, since $\ln|N(\alpha^j-1)|\le d\ln2+jH$. [Prime ideal theorem, Section 3](https://people.tamu.edu/~rojas/y.pdf)

## Counting sparse witnesses at the critical span

A common monomial factor is invertible at $x$. Remove it so that the first exponent of $w$ is zero. Identify $(w,v)$ with $(-w,-v)$.
If the algebraic integer $\beta=5w(\alpha)-4v(\alpha)$ vanishes, then both evaluations vanish. To see this, suppose both are nonzero. Coprimality makes $z=w(\alpha)/4=v(\alpha)/5$ an algebraic integer. Write $u=\deg w$, $l=\min\operatorname{supp}v$. At an expanding conjugate $a$ use $|w(a)|/4\le |a|^u$, and at all remaining conjugates use $|v(a)|/5\le |a|^l$. Their product is at most $e^{(u-l)H}<1$, contrary to $|N(z)|\ge1$. Thus templates with $\beta=0$ cannot give a nonzero modular hit. Every hit from a remaining template of span $s$ is at a prime ideal dividing $\beta$, and

~~~math
            \ln|N(\beta)|\le d\ln36+sH .
~~~

This follows by bounding $|5w(a)-4v(a)|\le36\max(1,|a|)^s$ at each embedding. [Separation for sparse sums](near-full-ordinary-binary-growth-from-separated-sparse-sums.md#why-the-equality-separates-every-integral-unit)

If exactly eight exponents occur, each block has four coefficients of modulus one. At span $s$ the end sites are $0,s$ and the six remaining sites can be any six of $1,\ldots,s-1$. Their order assigns the first four sites to $w$. There are $2^7$ sign choices up to simultaneous negation. Templates with at most seven occupied sites have $O(D^6)$ possibilities in total through span $D$, since zero is fixed and all coefficient and block assignments have bounded size. Therefore the sum of the log norm bounds over all normalized templates through span $D$ is at most

~~~math
  2^7 H\sum_{s=7}^D s\binom{s-1}{6}+O_\alpha(D^7)
     =2^7\cdot7H\binom{D+1}{8}+O_\alpha(D^7)
     =\frac{H}{45}D^8+O_\alpha(D^7).
~~~

Set $D=\lfloor t X^{1/8}\rfloor$. The total $\ln p$ weight of places counted in (1) is bounded by this sum, since $\sum_{\mathfrak p\mid\beta}\ln N\mathfrak p\le\ln|N(\beta)|$ for every nonzero $\beta$. It is therefore at most $t^8HX/45+o_{\alpha,t}(X)$. Partial summation gives (1). The same proof bounds the upper mean number of normalized witness pairs at this span by $t^8H/45$. Taking successively smaller fixed $t$ gives the assertion for $f(p)\to\infty$.

## Forcing a hit at a reciprocal unit

Distinct unordered pairs of powers of $\alpha$ have distinct sums. Indeed, an equality $a+b=c+e$ between two pairs yields $a^{-1}+b^{-1}=c^{-1}+e^{-1}$ by reciprocity. The common sum is nonzero since $\alpha$ is nontorsion. Dividing these two identities gives $ab=ce$, so the two pairs have the same sum and product and are identical. Distinct exponents give distinct powers.

On a dyad $X<p\le2X$ put $m=\lceil2X^{1/4}\rceil$. Choose uniformly an unordered pair of distinct exponents from $0,\ldots,m-1$ and let $U$ be its power sum. The native probability that two independent choices agree is exactly $1/\binom m2$. Each pair of different choices contributes a nonzero algebraic integer difference $F(\alpha)$, with $\ln|N F(\alpha)|\le d\ln4+(m-1)H$. Summing the log norms of its prime ideal divisors, then averaging over both choices, proves

~~~math
 \sum_{X<N\mathfrak p=p\le2X}
    \left(\Pr(U=U'\bmod\mathfrak p)-\binom m2^{-1}\right)\ln p
       \le d\ln4+(m-1)H .
~~~

The mean excess on the dyad is $O_\alpha(X^{-3/4})$. Except on relative proportion $O_\alpha(X^{-1/8})$ it is at most $X^{-5/8}$. The modular collision probability there is $(1/2+o(1))X^{-1/2}$, so the support $C$ of the pair sums has more than $\sqrt{2X}\ge\sqrt p$ elements by Cauchy–Schwarz.

Two distinct pairs in $C^2$ must therefore have the same value under $(a,b)\mapsto5a-4x^m b$. For $p>5$ both coordinate differences are nonzero. Express the first as the difference of two pair sums in the first block and the second, multiplied by $x^m$, in the next block. This gives $5w(x)=4v(x)\ne0$ with the required coefficient budgets and total span at most $2m-1$. Summing the exceptional counts over binary dyads gives the asserted upper span on a density-one set of places.

## Consequence for ordinary binary subset sums

For $0<H<\ln2$, put $Y_n(x)=|\{\sum_{i<n} e_i x^i:e_i\in\{0,1\}\}|$ at $n=\lceil\log_2p\rceil$. For every sufficiently large residue characteristic, binary words that differ at $\alpha$ still differ at $x$. Their nonzero difference has absolute norm at most $n^d e^{(n-1)H}<p$. Thus the ordinary binary growth rate at all these places is the native rate $b(\alpha)=\lim_m m^{-1}\ln Y_m(\alpha)$, which exists by subadditivity. The native largest-atom estimate gives $b(\alpha)\ge I(H)\ge (1-e^{-2H})/2$. Here $I(H)=((1+y)\ln(1+y)+(1-y)\ln(1-y))/2$ with $y=\sqrt{1-e^{-2H}}$. [Binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Consequently, if a fixed fraction $\delta>0$ of the degree-one places, in the sense of upper natural density, have $R(\mathfrak p)\le t p^{1/8}$, then $H\ge45\delta/t^8$. When $H<\ln2$ the original binary sums have limiting rate at least $I(45\delta/t^8)$. Uniform positive $\delta,t$ in this statement would give a positive gap for the class of units where that frequency is proved. The upper bound at $p^{1/4}$ leaves that frequency at $p^{1/8}$ undetermined.
