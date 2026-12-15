# A short relation test for exponential subset growth at every prime

Let $p$ be prime, put $n=\lceil\log_2 p\rceil$, and take $x\in\mathbb F_p^\times$ of multiplicative order at least $n$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$, and $g=(\log Y_n(x))/n$. The following bound holds at **every** such prime, with no upper cutoff on $n$. Suppose that for some odd prime $\ell$ with $5\le\ell<n$,

~~~math
                    x^\ell-2x^{\ell-1}+2x-1=0\quad\bmod p.
~~~

Then $Y_n(x)>\exp(n/55)$. The same bound holds whenever the integer gcd of a nonempty collection of nonzero relations $W(x)=0\bmod p$ of degree below $n$ and Euclidean coefficient norm at most $e^{12}$ has only cyclotomic factors, or whenever every nontorsion unit factor of that gcd marked at $x$ passes the angular sector test below. Here a factor is marked if it vanishes at $x$ modulo $p$.

More generally, if $g\le1/55$, there is a monic irreducible nontorsion unit polynomial $P$ marked at $x$ that divides **every** such relation. At any complex root $\alpha$ of $P$,

~~~math
 \frac{\log Y_n(\alpha)}n\le g+10^{-7},\qquad
 g\ge \frac{1-e^{-2H}}2-10^{-7},\qquad H=\log M(P).                 \tag{1}
~~~

Thus a known lower bound $H\ge h$ for every possible marked factor gives the same inequality with $h$ in place of $H$ whenever $g\le1/55$. For $n\le255$, adding a nonzero two-point set gains at least one residue until saturation. Hence $Y_n(x)\ge n+1$ and $g\ge\log(256)/255>1/55$. Assume $n\ge256$ throughout the proof.

## The relation lattice at a fixed scale

Let $L_t$ be the lattice of integer coefficient vectors of polynomials of degree below $t$ vanishing at $x$ modulo $p$. Its covolume is $p$. Among its primitive sublattices minimize $`\log\det M-12\,\mathrm{rank}(M)`$, choosing a minimizer of largest rank in a tie. Write $V_t$ for its real span and $\Gamma_t$ for the orthogonal projection of $L_t$ off $V_t$. The minimum exists because the squared covolumes are positive integers and the possible ranks are finite.

Comparison with primitive kernels shows that every rank-$`j`$ quotient of $M$ by a primitive kernel, with its orthogonal quotient metric, has covolume at most $e^{12j}$. Comparison with saturated inverse images shows that every nonzero rank-$`j`$ sublattice of $\Gamma_t$ has covolume strictly greater than $e^{12j}$. Because $\det M\ge1$ and $\det M\det\Gamma_t=p$, the codimension of $V_t$ is at most $k=\lfloor\log(p)/12\rfloor$. Padding at either end carries $V_t$ into $V_{t+1}$. Otherwise projection of the padded $M$ onto the latter high space would contract a positive-rank quotient of $M$ to a sublattice whose covolume exceeds the quotient bound. [Lattice construction and plateau argument](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Suppose $V_t$ has full dimension at some $n\le t\le n+k+1$. Then $M=L_t$, and the quotient bounds mean that every sublattice of the dual of $e^{-12}L_t$ has covolume at least one. The covering theorem of Letwin, Reis and Rothvoss gives Euclidean covering radius at most $e^{12}\sqrt{2e/\pi}\sqrt t$. Apply it to integer representatives of the $p$ residue classes to get representatives with one-norm at most $R=2e^{12}t$. [Letwin, Reis and Rothvoss, October 2026 preprint, Theorem 1.2](https://arxiv.org/pdf/2610.29238v2#page=4)

Use independent uniform digits from zero through $Q-1$ with $Q=2^{29}$, and let $h_j$ be the Shannon entropy of the resulting sum at width $j$. The $p$ translates of a largest fiber by these representatives lie in distinct residue classes. Their disjoint unit cells fit in the $Q$-cube enlarged by the one-norm ball of radius $R$. The ratio of its volume to $Q^t$ is

~~~math
 \sum_{i=0}^t\binom ti\frac{(2R/Q)^i}{i!}
 \le \exp(2\sqrt{2tR/Q}).
~~~

Indeed choose the coordinates outside the cube, then integrate the simplex of their outward distances. The upper bound follows from $\binom ti\le t^i/i!$ and the exponential series. Thus $h_t\ge\log p-2\sqrt{2tR/Q}>\log p-t/12$. The last comparison uses $16\cdot144\cdot(11/4)^{12}<2^{29}$ and $e<11/4$.

The increment $h_{j+1}-h_j$ is the mutual information between the first digit and the width-$`(j+1)`$ sum, since the remaining sum is an invertible dilate of a width-$`j`$ sum. Adding a further independent digit decreases this mutual information by data processing. Consequently $h_t/t\le h_n/n$. Decomposing the $Q$-digit word into 29 binary digit planes gives $h_n\le29\log Y_n(x)$. Now $t\le17n/16$ and $\log p>2n/3$, using $n\ge256$ and $0.69<\log2<0.70$. Full dimension would imply

~~~math
       \frac23-\frac{17}{192}<\frac{h_t}{n}
              \le\frac{17}{16}\frac{29}{55},
~~~

which contradicts direct rational comparison.

## A common integer factor for short modular relations

All these codimensions therefore lie between one and $k$. Since $V_t\ne0$, its sum with $TV_t$ gains at least one dimension by the top degree, so the codimensions cannot increase. At two consecutive widths they agree. At the first such width $t$, $\dim(V_t+TV_t)=\dim V_t+1$. Writing $v=\dim V_t$, this forces $V_t$ to have basis $D,TD,\ldots,T^{v-1}D$ for one primitive integer polynomial $D$. For dimension one use a generator. Otherwise $`\{f\in V_t:Tf\in V_t\}`$ has codimension one in $V_t$ and, together with its shift, spans $V_t$. Induct on dimension in these rational spaces. In particular $\deg D\le k$. All integer vectors in $V_t$ already vanish at $x$. Otherwise $M=V_t\cap L_t$ has index $p$ in $V_t\cap\mathbb Z^t$, giving $\det M\ge p$ in conflict with $\det\Gamma_t>1$. It follows that $D(x)=0\bmod p$. Any modular relation of degree below $n$ and norm at most $e^{12}$ has zero projection, by the rank-one bound on $\Gamma_t$. Hence $D$ divides it over the integers.

Within any width-$`n`$ modular binary fiber, the projections of its padded words belong to a translate of $\Gamma_t$. After centering the padded binary cube, they lie in a ball of radius $\sqrt n/2$. Put $s^2=2^{24}$. Counting with the Gaussian weight $`e^{-\pi\|v\|^2/s^2}`$ costs at most the factor $e^{\pi n/(4s^2)}$. Poisson summation bounds the Gaussian mass on a translate by the centered mass. Apply the weakly stable lattice estimate to $e^{-12}\Gamma_t$. Writing $N$ for the number of distinct projections in the fiber gives

~~~math
 \frac{\log N}{n}\le\frac{\pi}{4s^2}
    -\frac{k}{n}\log\!\left(1-\exp[-e^{24}/(2e s^2)]\right)<10^{-7}.
~~~

Here $k<n$, $\pi<4$ and $e^{24}/(2e s^2)=(e/2)^{23}/4>(4/3)^{23}/4>100$. Use $-\log(1-u)\le2u$ for $0\le u\le1/2$. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238v2#page=20)

There are $2^n$ binary words and at most $Y_n(x)e^{10^{-7}n}<2^n$ fiber–projection pairs. Thus $D$ divides a nonzero signed binary difference. Its first and last nonzero coefficients have magnitude one. Every irreducible factor of $D$ marked at $x\ne0$ is consequently a monic unit polynomial after normalization. Choose any such $P$. An equal projection means equal evaluation at $\alpha$, so $Y_n(\alpha)\le Y_n(x)e^{10^{-7}n}$. If $P=\Phi_q$, the reduced order divides $q$. The first $n$ powers of $\alpha$ are distinct roots of unity and their subset sums have log support at least $n/5$, contradicting the upper bound. For a nontorsion unit the native finite-width largest-atom inequality gives $\log Y_n(\alpha)\ge n(1-e^{-2H})/2$. This proves (1). [Subset sums of distinct roots of unity, with an exact numerical certificate](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Native atom estimate](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

## Applying the height bound

The sector test requires a reciprocal irreducible polynomial of degree $d\ge4$ whose roots can be assigned one per closed sector between the consecutive roots of $T^d-\epsilon$ for one $`\epsilon\in\{1,-1\}`$. Its proof bounds the height itself by $256H>\log(2^{16}/(56\pi^2))$. This gives $(1-e^{-2H})/2>1/55+10^{-7}$, using $\pi<22/7$ and the exact rational comparison

~~~math
       \left(1-\frac{2}{55}-\frac{2}{10^7}\right)^{128}
                       2^{16}\cdot49>56\cdot22^2 .
~~~

For the displayed prime family the integer host factors as $(T-1)P_d$ with $d=\ell-1$ and $P_d=T^d+1-\sum_{j=1}^{d-1}T^j$. Its coefficient norm is $\sqrt{10}$. The factor $P_d$ is irreducible and passes the sector test at every indicated degree, while $T-1$ cannot be marked. This proves the prime bound. The same argument works if the product within each torsion-quotient class of conjugates passes the test, since this operation preserves $H$. [Sector inequality and irreducible family](a-degree-tail-test-from-angular-moments-and-close-conjugates.md#one-conjugate-per-sector-gives-an-unconditional-cutoff) · [Class-product reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

There is a criterion in terms of the powers themselves. **A nonzero modular relation of degree below $n$ and sum of absolute coefficients at most four implies $Y_n(x)>\exp(n/55)$.** This includes any nontrivial equality of two pair sums of powers, allowing repeated summands. At $g\le1/55$, (1) would force $M(P)<1.3$, so Smyth's theorem makes $P$ reciprocal. It divides the short relation. A single monomial cannot vanish at $\alpha$. A binomial would give a rational power value of an algebraic unit, hence $1$ or $-1$. For a signed trinomial, separate a binomial from the remaining monomial and evaluate at both $\alpha$ and $\alpha^{-1}$. Multiplying the two equalities gives $2\pm(\alpha^a+\alpha^{-a})=1$ for the positive exponent gap $a$ of the binomial. This makes $\alpha^a$ a root of unity. With coefficient magnitudes $1,1,2$, dividing by the doubled signed monomial instead gives signed powers $u,v$ satisfying $u+v=u^{-1}+v^{-1}=2$. Then $uv=1$ and $u=v=1$, again contradicting nontorsion.

For four sites split the ordered terms into two binomials, of positive gaps $a,b$. Multiplication of the two equalities gives $\alpha^a+\alpha^{-a}=\delta(\alpha^b+\alpha^{-b})$, where $\delta$ is the product of the four signs. The quadratic with that trace implies $\alpha^a=\delta\alpha^b$ or $\alpha^a=\delta\alpha^{-b}$. A nontorsion root therefore requires $a=b$ and $\delta=1$. The two sign pairs are then equal up to a common sign, making the host a product of two signed binomials up to a monomial. This again gives only torsion roots. At coefficient cost five the factor estimate in the linked proof gives $M(P)\ge1+31/840000$. Substituting in (1) gives $g>1/27200$ at every eligible prime, since $(1-(840000/840031)^2)/2-10^{-7}>1/27200$. [Smyth's nonreciprocal lower bound, equation (15)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7) · [Earlier positive estimate for relations of cost at most five](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md)

For very small $h$, the fixed additive error in (1) can exceed the native lower bound. A varying-scale lift gives a marked unit with $H\le g+O(e^{-c/g})$ as $g\to0$ at sufficiently large primes, and captures all modular relations of any fixed bounded Euclidean norm along such a sequence. Thus a uniform height gap $h>0$ on all possible marked factors rules out $g\to0$ even in this range. Bounding $g$ away from zero for unrestricted multipliers remains open. [Varying-scale bound and control of short relations](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)
