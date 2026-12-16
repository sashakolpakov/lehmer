# When an ordinary binary word first reaches one half after a short collision

For a sufficiently large odd prime $p$ and $x\in\mathbb F_p^\times$, let $S_j(x)$ consist of the subset sums of $1,x,\ldots,x^{j-1}$, and let $\mu_{j,x}$ be the law obtained from independent fair bits on these sites. Put

~~~math
 n=\lceil\log_2p\rceil,\qquad m=\lfloor\ln n\rfloor,\qquad
 v=m^2,\qquad g=\frac{\ln|S_v(x)|}{v}.
~~~

Consider every $x$ of order at least $n$ for which $|S_m(x)|<2^m$. The latter condition asks for a single equality between distinct binary words. Let $T$ be the first width at which $1/2\bmod p$ occurs, $C$ the first width giving all residues, and $U$ the first width with $\max_y|p\mu_{j,x}(y)-1|\le 1/\ln p$.

Outside a set of primes of relative density zero, simultaneously for all these multipliers, there are absolute constants $c_1,c_2>0$ such that

~~~math
 c_1\frac{\ln p}{g}\ \le\ T\ \le\ C\ \le\ U\
                 \le c_2\frac{\ln p}{g}.                               \tag{1}
~~~

Along any sequence of these inputs with $g\to0$, each of $T,C,U$ is asymptotic to $(\ln p)/g$. The exceptional set costs $O(X/(\ln X)^{3/2})$ primes in each sufficiently large binary dyad $(X,2X]$, so its primes also have a convergent sum of reciprocals.

In particular, a positive uniform Mahler gap is **equivalent** to the following question about ordinary binary words at one multiplier. Is there a constant $B<\infty$ such that $1/2\in S_{\lceil B\ln p\rceil}(x)$ for all the indicated multipliers on a density-one set of primes? The boundedness of $T/\ln p$ on the whole class remains open.

## The unit detected by a short equality

Work on $X=2^{n-1}<p\le2X$, and write $Q=\ln X$. A nonzero difference word on the first $m$ sites yields, after stripping the initial monomial and normalizing the sign, a monic polynomial with constant term $\pm1$. Some irreducible factor $P$ marks $x$, meaning $P(x)=0\bmod p$. Over the dyad there are at most $m3^m=Q^{\ln3+o(1)}$ possible factors. Write $\alpha$ for a root, $d=\deg P\le m$ and $H=\ln M(\alpha)$. Jensen's inequality and the coefficient two-norm of the signed polynomial give $H\le\tfrac12\ln m$. A cyclotomic factor of degree $d$ has conductor at most $2d^2<n$, and a reduction root has order at most that conductor. Thus the marked factor is nontorsion. The effective degree bound for log Mahler measure gives $1/H\ll(\ln(2m))^3$, with bounded degrees included by finiteness. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

At width $v$ the entire binary partition lifts to $\alpha$. Indeed a difference nonzero there has nonzero integral norm with logarithm at most $vH+d\ln(2v)<Q$. It cannot vanish at $x$. Native equalities reduce automatically. The native binary support bound and the elementary conjugate box estimate now give

~~~math
 \frac{1-e^{-2H}}2\le g\le
       \min\left(\ln2,H+\frac{d\ln(6v)}{v}\right).
 \tag{2}
~~~

For the upper estimate partition the real and imaginary coordinates of the word values into intervals of length $1/3$. Values in the same cell have difference with absolute norm less than one, and hence coincide. The error term in (2) is $o(\min(1,H))$ uniformly by the degree bound. In particular $g\asymp\min(1,H)$, and $g/H\to1$ whenever $g\to0$. [Finite native lower bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## A binary law for estimating Fourier coefficients

Fix $k=8$, $s=32$ and bias $\theta=1/64$. At any nontorsion algebraic unit $\beta$ of log measure $u$, the probability that two independent biased words of length $t$ agree is at most $e^{-t b(u)}$, where one can choose a positive function with

~~~math
 b(u)\asymp\min(1,u),\qquad b(u)/u\longrightarrow1\quad(u\downarrow0).
 \tag{3}
~~~

For the first lower bound on $b$ use a subset of at least $c t\min(1,u)$ dissociated positions, meaning every choice of their bits has a distinct sum. Its largest atom is at most $(1-\theta)^{ct\min(1,u)}$, and adding independent bits does not increase that peak. For the small-$u$ improvement, the squared Fourier modulus of one biased bit is $1-4\theta(1-\theta)\sin^2(\pi z)$. This is exactly the averaged fair collision factor for a position retained with probability $4\theta(1-\theta)$. The uniform retained-site estimate gives exponent $u(1-O(e^{-c_\theta/u}))$ at every width for small $u$. Taking the larger of these lower bounds where applicable gives (3). [Dissociated positions at every width](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Retained-site collision bound](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

Choose a power of two $se$ so that $[\mathbb Q(\alpha):\mathbb Q(\alpha^{se})]=e$. Such a power exists because the exponent divided by this index starts at one, stays the same or doubles at each squaring, and tends to infinity. Then $e\le d$, and $\beta=\alpha^{se}$ has log measure $sH$ by the height power law. Take $t=\lceil Q/(e b(sH))\rceil$. Let $\nu$ be the biased word law on the positions $se i+r$ with $0\le i<t$, $0\le r< e$. The $e$ rows use independent bits, and $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$. Thus the native collision probability of $\nu$ is at most $e^{-et b(sH)}\le X^{-1}$.

For each marked $x$ write $\nu_x$ for its reduction. The total, over all pairs $(p,x)$ in the dyad marking this $P$, of the increase in collision probability is $O(1+\ln m)$, with an absolute implied constant. To see this, take two independent native samples. If their difference $D$ is nonzero, every additional modular coincidence contributes a separate factor $p$ to its absolute norm. Distinct residues $x$ give distinct degree-one maximal ideals of $\mathbb Z[\alpha]$, and the quotient by $D$ surjects onto their product by the Chinese remainder theorem. Its index is $|N(D)|$. The logarithm of this norm is at most $s\,e\,tH+d\ln(2et)$. Dividing by $Q$ gives $O(1+\ln m)$ by (3), the degree bound, and $H\le\tfrac12\ln m$. Taking expectations proves the claim.

Use the Fourier transform with the probability normalization on $\mathbb F_p$. Parseval, the native diagonal bound, and the number of labels show that, except at $O(XQ^{\ln3-3+o(1)})$ primes, every such mark has

~~~math
 \sum_{\xi\in\mathbb F_p}|\widehat\nu_x(\xi)|^2
      =p\sum_y\nu_x(y)^2\le Q^3 .                                    \tag{4}
~~~

Indeed an exceptional marked root costs at least $(Q^3-2)/(2X)$ in extra collision probability. This estimate permits the entire short-relation list, including factors whose measures grow.

## Turning the energy estimate into pointwise mixing of fair bits

We need many distinct multipliers $z$ for which the $k$ terms in a representation $z=\sum_{j=1}^k x^{e u_j}$ can use disjoint blocks of binary positions. Insist on $u_j\equiv2j\bmod s$ and $e u_j\le Q$. Let $R$ be the largest conjugate modulus of $\alpha$, so $\ln R\ge H/d$. Pick a positive integer $b\equiv2\bmod s$ with $R^{eb}\ge3$ and $b\ll 1+d/(eH)$. For each $j$ take $u_j=b(j+16a_j)$ with $a_j\ge0$ and $e u_j\le Q$. All exponents are multiples of $eb$. Their binary sums are distinct at a conjugate of modulus $R$ by domination of the highest different power. The distinct residue classes for the individual terms recover the tuple. The same domination excludes zero. Since $eb\ll d+d/H=Q^{o(1)}$, there are $Q^{8-o(1)}$ distinct native sums.

They remain distinct and nonzero at every mark after excluding polynomially many primes in $Q$. For each source, each nonzero sum or pair difference has norm with log magnitude at most $d\ln(2k)+QH$. The number of labels and tuples, and hence of tuple pairs, is polynomial in $Q$. Denote the resulting set of nonzero field multipliers by $\mathcal E_x$. Averaging over it gives some $z\in\mathcal E_x$ with

~~~math
 \sum_{\xi\ne0}|\widehat\nu_x(\xi)\widehat\nu_x(z\xi)|^2
 \le \frac{Q^6}{|\mathcal E_x|}=Q^{-2+o(1)}.                          \tag{5}
~~~

For each $\xi\ne0$, multiplication by $\xi$ is injective on $\mathcal E_x$, so (4) bounds the inner sum over $z$. Another use of (4) gives (5).

The comparison with **independent fair bits at every site** is pointwise in frequency. For the biased factor $\phi(w)=1-\theta+\theta e^{2\pi iw}$, one has

~~~math
 -\ln|\phi(w)|\le-\ln(1-2\theta)\sin^2(\pi w)
                        \le (2k)^{-1}\sin^2(\pi w).
~~~

The first inequality is the chord bound for $-\ln(1-u)$ applied to $|\phi(w)|^2$. Since $\sin^2(\sum a_j)\le k\sum_j\sin^2(a_j)$ and $|\cos a|\le e^{-\sin^2(a)/2}$, the product of $k$ independent fair factors at $w_1,\ldots,w_k$ is at most $|\phi(\sum w_j)|$ in absolute value. The same inequality holds with just one fair factor.

Use the original position set of $\nu$, its translate by $e$, its translates by the $e u_j$, and its translates by the $e(u_j+1)$. All these blocks are disjoint because their intervals of $e$ consecutive residue classes modulo $se$ are disjoint. The Fourier modulus of the fair word on their union is therefore at most

~~~math
 |\widehat\nu_x(\xi)\widehat\nu_x(z\xi)
          \widehat\nu_x(x^e\xi)\widehat\nu_x(zx^e\xi)|.
~~~

Cauchy–Schwarz and the permutation $\xi\mapsto x^e\xi$ bound the sum over nonzero frequencies by (5). Any other fair sites only decrease the moduli. Fourier inversion gives relative pointwise error $Q^{-2+o(1)}$ by width

~~~math
 s\,e\,t+\lceil Q\rceil+2e
 \le \frac{sQ}{b(sH)}+O(Q+sd)
 \ll \frac{Q}{\min(1,H)} .                                            \tag{6}
~~~

If $g\to0$, the upper bound before the last inequality is $(1+o(1))Q/H$ by (2) and (3).

## The first occurrence of the prescribed residue

A width-$j$ binary hit gives a nonzero algebraic integer $2F(\alpha)-1$ with norm divisible by $p$. The element is nonzero since $F(\alpha)$ is integral. Consequently $\ln p\le(j-1)H+d\ln(1+2j)$. At $j=T$ the second term is $o(Q)$ uniformly by (6) and the degree bound, so $T\ge(1-o(1))Q/H$.

There is also a source-independent lower scale for large $H$. Take $j_0=\lfloor\log_2 X-6\log_2 Q\rfloor$. Each source and each of the $2^{j_0}$ words involves only $O(1+\ln m)$ dyadic primes by the same norm bound. Multiplying by the source count shows that, outside $O(XQ^{-4+o(1)})$ more primes, no such mark hits $1/2$ through width $j_0$. Hence $T\ge(1-o(1))Q/\ln2$ as well. Combining the two lower bounds with (2) and (6) proves (1), including the common leading constant along $g\to0$.

A positive log-measure gap makes $\min(1,H)$ uniformly positive in (6), giving the proposed logarithmic hitting bound. Conversely, given any $B>0$, a nontorsion unit with $0<H<\min(\ln2,1/B)$ eventually has a binary collision at a fixed width, by the conjugate box upper bound. At all sufficiently large completely split primes its reductions have the short collision, while $1/2$ is absent through $\lceil B\ln p\rceil$ by the norm inequality at this fixed source. The order is at least $n$ there because, for $1\le i<n$, the nonzero norm of $\alpha^i-1$ is at most $2^d e^{iH}<p$ eventually. Completely split primes have positive relative density by Chebotarev. Such a unit therefore defeats the proposed bound on every density-one set. This proves the equivalence and gives the quantitative bound $H\ge\min(\ln2,1/B)$ if the hitting condition holds. In particular, a half hit through $j\lceil\log_2p\rceil$ throughout the indicated class forces $M\ge2^{1/j}$ for every nontorsion unit, for any fixed integer $j\ge1$. The same strict norm inequality absorbs rounding at this width. [Finite-field formulation of the gap, Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
