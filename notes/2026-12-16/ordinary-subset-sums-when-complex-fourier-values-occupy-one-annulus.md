# Ordinary subset sums when complex Fourier values occupy one annulus

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order $r\ge n$. Write $M_z$ for the number of subsets of $1,x,\ldots,x^{n-1}$ with sum $z$ and $Y$ for the number of occupied residues. For $e_p(t)=\exp(2\pi i t/p)$, the magnitude of the unnormalized Fourier transform is

~~~math
 R(a)=\left|\sum_z M_z e_p(az)\right|
     =\prod_{j=0}^{n-1}|1+e_p(ax^j)|>0 .
~~~

**One annulus.** Fix $L<\infty$ and $\eta>0$. Suppose at least $\eta(p-1)$ nonzero frequencies satisfy $u\le\log R(a)\le u+L$, where the center can vary freely with the prime and multiplier. At every sufficiently large prime, if $r>3n$ there is an integer $j$ with

~~~math
                         x^j=\pm2,\qquad 0<|j|\le C(L,\eta).
~~~

Every residue then has at most $O_{L,\eta}(1)$ representations, and $Y\gg_{L,\eta}p$. At all eligible orders the annulus hypothesis gives $Y\ge e^{c_{L,\eta}n}$. The theorem allows a band with arbitrarily large **fixed** ratio between its radii.

**Several dilations.** Fix also $h\ge1$. Choose any $v_1,\ldots,v_h\in\mathbb F_p^\times$ and weights $w_i\ge0$ summing to one. Replace $\log R(a)$ in the hypothesis by $\sum_i w_i\log R(av_i)$. The following alternatives hold for some $C=C(h,L,\eta)$:

~~~math
 \begin{array}{ll}
 x^{en}=\pm x^j & (1\le e\le h,\quad |j|\le C),\\
 x^j=\pm2^e & (1\le e\le h,\quad 0<|j|\le C).
 \end{array}                                                        \tag{1}
~~~

The first alternative implies $r\le 2hn+2C$. At $r>(2h+1)n$ the second gives $Y\gg_{h,L,\eta}p^{1/h}$ at every sufficiently large prime. Conversely, a relation in the second line supplies an annulus test with $e$ dilations and bounded width on at least half the nonzero frequencies. Its constants depend only on $e,|j|$.

**Arbitrarily many dilations.** More generally use any probability weights on $\mathbb F_p^\times/\{\pm1\}$. If a single sign class carries weight at least $\delta>0$, the same conclusions (1) hold with $h=\lfloor1/\delta\rfloor$ and $C=C(\delta,L,\eta)$, independently of the total number of dilations. In particular, if one class carries strictly more than one half by a fixed margin, the original word has bounded multiplicities whenever $r>3n$.

## A test using the actual representation counts

For $v\ne0$ put $\Delta_v M(z)=M_z-M_{z-v}$. Suppose that for some $1\le k\le K$ and some nonzero strides the array $B=\Delta_{v_1}\cdots\Delta_{v_k}M$ satisfies

~~~math
                \max_z |B_z|\ \ge\ \delta
                      \left(\sum_z |B_z|^2\right)^{1/2},              \tag{2}
~~~

where $K,\delta>0$ are fixed. Then the one-annulus conclusions hold. In particular, one large jump in the counts, in the sense of (2) with $k=1$, forces bounded multiplicities at high order. Conversely, a bounded power $x^j=\pm2$ produces a difference of order $|j|$ supported on at most $2^{|j|}$ sites. Thus at order above $3n$, the existence of a difference satisfying (2) with uniform parameters also characterizes the bounded signed roots of two. For $x=2$ the original counts equal two on the first $2^n-p$ residues and one on the rest. The first difference has two jumps of magnitude one.

For the forward direction use the unnormalized transform $F(a)=\sum_z B_z e_p(az)$, which is nonzero off zero. Fourier inversion and Parseval give $\mathbb E_a |F(a)|\ge\|B\|_\infty$ and $\mathbb E_a |F(a)|^2=\|B\|_2^2$. Cauchy–Schwarz and Markov's inequality put $|F(a)|$ between $\delta\|B\|_2/2$ and $4\|B\|_2/\delta$ on at least $3\delta^2p/16$ frequencies. Also $|F(a)|=R(a)\prod_i|1-e_p(av_i)|$. Each factor is at most two and smaller than $\epsilon$ on $O(\epsilon p+1)$ frequencies, uniformly in its stride. Choosing $\epsilon$ small in terms of $K,\delta$ gives an annulus for $R$ with positive fixed frequency proportion. The converse follows from the telescoping formula below, before taking absolute values. Replacing a site $b$ by $-b$ only introduces a monomial in its binary factor.

## Finite windows and a characteristic-zero limit

Suppose (1) fails for every uniform $C$. Choose larger and larger primes violating both alternatives for $|j|$ up to a bound tending to infinity. Pass to a subsequence on which every Laurent polynomial over $\mathbb Z$ in $x,y=x^n,v_1,\ldots,v_h$ either vanishes eventually modulo $p$ or is eventually nonzero. The ideal of eventual identities is prime and contains no nonzero integer. Its quotient has a characteristic-zero fraction field $E$. Denote the images of $x,y,v_i$ by $\alpha,\beta,b_i$. They are nonzero, and $\alpha$ has infinite multiplicative order since $r\ge n$. Pass also to limits for the weights $w_i$.

Let $\chi$ be a Haar random character from the discrete additive group of $E$ to $\mathbb R/\mathbb Z$. At each fixed finite collection of exponent labels used below, the law under a uniform frequency $a$ of the corresponding phases $a\,v_i x^j/p$ and $a\,v_i y x^j/p$ converges jointly to that of $\chi(b_i\alpha^j)$ and $\chi(b_i\beta\alpha^j)$. Indeed every integer linear combination has limiting character average one or zero according as its label is zero or nonzero in $E$. Conditioning on $a\ne0$ preserves these limits. Individual nonzero labels have uniform circle phase because the additive group is torsion free.

Put $\ell(t)=\log|1+\exp(2\pi i t)|$. Under the automorphism multiplying labels by $\alpha$, consider the stationary increments

~~~math
 f_j=\sum_{i=1}^h w_i
       \bigl(\ell(\chi(b_i\beta\alpha^j))-\ell(\chi(b_i\alpha^j))\bigr),
 \qquad S_k=\sum_{j=0}^{k-1} f_j.
~~~

For fixed $k$, $S_k$ is the limit in distribution of the difference of the observed log magnitudes at $a x^k$ and $a$. Shifting the original product cancels its middle factors exactly. The finitely many log singularities have zero measure in the limit.

In a window of $m$ successive shifts, the expected number of visits to the given interval is at least $m\eta$. Its expected square is at least $m^2\eta^2$. Two visits at separation $k$ have a difference of magnitude at most $L$. Using the closed interval $[-L,L]$ at every fixed lag gives

~~~math
 \eta^2\ \le\ \frac1m+\frac2m\sum_{k=1}^{m-1}
            (1-k/m)\Pr(|S_k|\le L).                                    \tag{3}
~~~

This observation removes the unknown center of the annulus, even if it diverges along the primes.

## A central limit theorem for the increments

If the limiting variance $\sigma^2=\lim_{k\to\infty}\mathbb E S_k^2/k$ is positive, $S_k/\sqrt k$ converges in distribution to a centered normal of variance $\sigma^2$. Here are details for this particular system.

First truncate each circle observable to finitely many nonzero Fourier harmonics. For any fixed integer $s$, a minimal vanishing sum of at most $s$ terms $c_i\alpha^{j_i}$ from a fixed finite alphabet of nonzero coefficients in $E$ has bounded diameter in its time indices. Minimal means that no proper nonempty subsum vanishes. Choose an absolute value on $\mathbb Q(\alpha)$ with $|\alpha|>1$. For transcendental $\alpha$ one can use the degree valuation at infinity. For algebraic $\alpha$ the product formula and Kronecker's theorem give such a place. Use a basis for the span of the coefficient alphabet over $\mathbb Q(\alpha)$ and its maximum coordinate norm. If the diameters were unbounded, pass to a sequence in which the successive time gaps are fixed or tend to infinity. The highest block of fixed gaps is a proper subsum. When divided by its highest power of $\alpha$ it is a fixed nonzero vector, whereas every lower block tends to zero. This contradicts vanishing.

Consequently joint cumulants of $s$ truncated observables vanish if their ordered times have a gap larger than the maximum diameter bound for up to $s$ terms. Indeed every Fourier zero-sum contributing to a joint moment decomposes into minimal zero-sums on the separate sides of the gap. This factorizes every submoment across the same split, which makes the mixed cumulant zero. Thus cumulants of each fixed order are $O_s(k)$ for the sum of $k$ shifts, with constants allowed to depend on the truncation and the system. Covariances vanish outside a finite range, giving a variance limit. The moment-cumulant formula for the normalized sum yields Gaussian moments, which determine its limiting distribution, also allowing variance zero.

For removing the truncation it suffices to treat a single nonzero label. The absolute Fourier coefficients of $\ell$ at $l\ne0$ equal $1/(2|l|)$. Distinct shifts of a single label have zero covariance unless $\alpha^j\in\mathbb Q^\times$. If such positive $j$ exist, write $m_0$ for their least value and $|\alpha^{m_0}|=A/B$ in lowest terms (ordinary real absolute value of this rational). Then $AB>1$. At lag $m_0u$ the sum of absolute products of matching Fourier coefficients is $O((AB)^{-|u|})$, by matching integers in the ratio $A^{|u|}/B^{|u|}$ and summing inverse squares of their common factor. At each fixed lag the contribution from the omitted harmonics tends to zero. Summation over lags and the triangle inequality over the finitely many observables give an $o(1)$ error in the $L^2$ norm of the normalized sum, uniformly in $k$. This proves the asserted limit theorem once the variance is identified.

## When the variance vanishes

Let $\Gamma=E^\times/(\{\pm1\}\langle\alpha\rangle)$, and write $[v]$ for the elementary mass at the class of $v$. Multiplication of classes acts by convolution. Set

~~~math
 D=\sum_{l\ge1}\frac{[l]}l,\qquad
 W=\sum_i w_i[b_i],\qquad
 B_0=([2]-[1])([\beta]-[1])W .
~~~

As a vector on $\Gamma$, $D$ is square summable. Indeed matching two positive integers on the same class requires their ratio to be a signed power of $\alpha$. The sum of products of their reciprocal weights is $\zeta(2)$ when there is no rational power, and otherwise is $\zeta(2)\sum_{u\in\mathbb Z}(AB)^{-|u|}$. The same calculation gives convergence of finite truncations in this norm.

Fourier orthogonality gives

~~~math
                        \sigma^2=\tfrac12\,\|D*B_0\|_2^2 .             \tag{4}
~~~

For a finite Fourier polynomial the long-run variance is the sum of the squared coefficient sums along multiplicative $\alpha$-orbits of its nonzero frequency labels. This follows by counting pairs of shifts at each fixed lag. The orbits for $v$ and $-v$ are distinct and have identical real coefficients. To evaluate the orbit sums write $\ell(t)=\lambda(2t)-\lambda(t)$, where $\lambda(t)=\log|1-\exp(2\pi i t)|$ has coefficient $-1/(2|l|)$ at $l\ne0$ and has mean zero. Truncating $\lambda$ and passing to the limit by the same tail estimate gives (4), including the factor from pairing signs.

Convolution by $D$ is injective on $\ell^1(\Gamma)$. For finite $K$ let $D_K=\prod_{q\le K}(1-[q]/q)^{-1}$ and $M_K=\prod_{q\le K}(1-[q]/q)$, with products over primes. These belong to $\ell^1$, and their convolution is the identity mass. The nonnegative vectors $D_K$ increase coordinatewise to $D$ and hence converge in $\ell^2$. Moreover $|M_K|\le D$ coordinatewise by expanding the finite product. If $D*B=0$ and $B\in\ell^1$, then $\|D_K*B\|_2\to0$. Convolving again gives $\|B\|_\infty\le\|M_K\|_2\|D_K*B\|_2\to0$.

If $\sigma^2>0$, the normal limit gives $\Pr(|S_k|\le L)\to0$ for every finite $L$, contradicting (3). Thus $B_0=0$. The signed vector $([\beta]-[1])W$ is invariant under $[2]$. If it is nonzero, one of its entries is positive because its total is zero. The full $[2]$-orbit of that entry is positive and lies in the support of $[\beta]W$, of size at most $h$. If the signed vector is zero, $W$ itself is invariant under $[\beta]$ and has nonempty support of size at most $h$. Hence either $[2]$ or $[\beta]$ has order at most $h$ in $\Gamma$. Some $1\le e\le h$ and some fixed $j$ satisfy $2^e=\pm\alpha^j$ or $\beta^e=\pm\alpha^j$. The former has $j\ne0$. Each equality specializes to the original primes eventually, a contradiction. This proves the uniform, non-effective bound in (1).

There is a useful signed test involving no auxiliary choices. For every fixed $k\ge1$, the one-annulus conclusion also follows if the $k$th difference of $\log R(a)$ under $a\mapsto 2a$ lies in an interval of fixed length on a positive fixed proportion of frequencies. For $k=1$ this measures the log ratio $R(2a)/R(a)$. The finite-sum limit theorem and (4) allow signed coefficients, and this choice inserts an extra factor $([2]-[1])^k$ into $B_0$ for the single original reading. For translation $U$ by $[2]$, the kernels of $(U-I)^m$ and $U-I$ on $\ell^2(\Gamma)$ agree for every $m\ge1$ by the spectral theorem for the unitary $U$. Removing the extra powers gives the same original alternative.

## Allowing an unbounded number of dilations

Arrange the sign classes in nonincreasing order of weight and choose one representative from each. The log magnitude is even, so the choice of signs has no effect. Along the sequence of primes, pass diagonally to limiting weights $w_i$ and a limiting field for all countably many labels. For each fixed index its representative exists eventually, padding the finite lists with unused classes of weight zero. The resulting weights sum to at most one and the first is at least $\delta$.

For any fixed shift, the part after the first $H$ indices contributes vanishing $L^2$ norm as first $p\to\infty$ in limsup and then $H\to\infty$. To prove this, approximate $\ell$ by its mean-zero Fourier truncation of degree $K$. For every individual nonzero harmonic $l$ the residue labels $lv_i$ are distinct when $p>K$. Parseval gives norm at most $(\sum_{i>H}w_{p,i}^2)^{1/2}\le H^{-1/2}$ for this harmonic summed with its weights. Restricting to nonzero frequencies costs at most $\sqrt{p/(p-1)}$. The sum of the absolute truncated Fourier coefficients is $O(\log(2K))$. The remainder has the same single-label norm at every nonzero dilation. For fixed $K$ that discrete norm tends to the circle $L^2$ norm of the remainder. In fact the grid points within $\epsilon$ of $1/2$ contribute $O(\epsilon(1+|\log\epsilon|^2)+(\log p)^2/p)$ to the mean square of $\ell$, by summing the logarithms at distances at least $1/(2p)$; on the complement use ordinary Riemann sums. First choose $K$ to make the harmonic tail small, then choose $H$ large. This proves the assertion for each fixed finite increment and passes (3) to the countable limit.

On the limiting system, the normalized $L^2$ norm of $k$ successive shifts of $\ell$ at one label is bounded uniformly in $k$ and in the label by the autocorrelation estimate above. Thus the normalized error from discarding all limiting indices after $H$ is $O_\alpha(\sum_{i>H}w_i)$. This tends to zero, so the central limit theorem and (4) hold with $W=\sum_i w_i[b_i]\in\ell^1(\Gamma)$. Even if several classes merge in $\Gamma$, $W$ has an entry at least $\delta$.

It remains to translate the zero variance to an order bound. Write $U,V$ for translations by $[2],[\beta]$ in $\Gamma$. We know $(1-U)(1-V)W=0$. If $U$ has infinite order the only $U$-invariant $\ell^1$ vector is zero. Therefore $(1-V)W=0$ and the $V$-orbit of an entry of size $\delta$ has length at most $1/\delta$. The same argument applies with $U,V$ exchanged.

When both have finite order, restrict to a coset of the finite group $J$ they generate. Let $P_U,P_V,P_J$ denote averaging over the corresponding orbits. Then

~~~math
                         W=P_UW+P_VW-P_JW .
~~~

Indeed $1-P_U$ factors through $1-U$, likewise for $V$, and $P_UP_V=P_J$. On each $J$-coset every $U$-orbit intersects every $V$-orbit, since $J=\langle U\rangle\langle V\rangle$. Thus the minima of the $U$- and $V$-invariant summands can be attained at the same site. Subtract the minimum from the first summand and add it to the second, incorporating the constant $-P_JW$ in the second. Nonnegativity of $W$ makes both new summands nonnegative. Doing this on each coset expresses $W$ as the sum of two nonnegative invariant vectors, whose total masses sum to at most one. Consequently $\|W\|_\infty\le1/\min(\operatorname{ord}U,\operatorname{ord}V)$. This gives $e\le\lfloor1/\delta\rfloor$ in (1), as claimed.

The same exponent bound holds if total weight $\delta$ is distributed among any fixed number of adjacent multiplicative shifts $\{\pm v x^i:|i|\le J_0\}$. Divide all frequency dilations by $v$, which preserves the uniform distribution of $a$. Track these finitely many shifts first and rank the remaining labels as above. The tracked shifts all give the identity class in $\Gamma$, so one entry of $W$ is still at least $\delta$. The bound on $|j|$ may also depend on $J_0$.

## Signed filters at small integer dilations

Fix $Q\ge1$ and a nonempty $A\subset\{1,\ldots,Q\}$. Allow real coefficients of either sign with $\sum_{a\in A}|w_a|=1$. If $\sum_{a\in A}w_a\log R(ua)$ lies in a common interval of length $L$ at a proportion $\eta$ of the nonzero frequencies $u$, then at $r>(2|A|+1)n$ some bounded nonzero power of $x$ is a signed rational with distinct positive numerator and denominator both at most $2Q$. Hence

~~~math
                   Y\gg_{Q,L,\eta}p^{\ln 2/\ln(2Q)} .
~~~

In the limiting proof let $W=\sum_{a\in A}w_a[a]$. The vector $([2]-[1])W$ is invariant under $[\beta]$ and has at most $|A|$ positive entries, since each summand contributes at most one positive entry. If this vector is nonzero, its total mass zero ensures there is a positive entry, giving the excluded near-period alternative. Thus $W$ is invariant under $[2]$. If two members of $A$ have the same class, their ratio already supplies the rational relation. Otherwise $W\ne0$, since the limiting weights have sum of absolute values one. Translation by $[2]$ then permutes its occupied classes. For at least one transition from $a$ to $a'$ the rational number $2a/a'$ differs from one, since a finite set of positive rationals cannot be stable under ordinary doubling. This again gives the rational relation, with bounded exponent by the same subsequence contradiction. For a reduced rational $u/v$ of different numerator and denominator, the prefix resultant bound below applies with $\max(u,v)$ in place of $2^e$. Reverse the exponent if necessary to take $u>v$; the factor $v^{l-1}$ from the leading coefficient combines with the geometric bound on the roots of modulus $(u/v)^{1/m}$.

## Returning to ordinary words

The all-prime inverse bound gives a positive original growth exponent whenever $n\le r\le C_0n$ for a fixed $C_0$. For instance, if $g=\ln Y/n$ tended to zero it would supply a marked nontorsion unit $\gamma$ with $\deg\gamma=o(n)$ and $\ln M(\gamma)=O(g)$. Then $p\le|N(\gamma^r-1)|\le 2^{\deg\gamma}M(\gamma)^r$ is impossible. This handles the first line of (1). [All-prime inverse bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

In the second line reverse the word if $j<0$, and set $m=|j|$. For a signed difference of length $l$ the resultant with $T^m\mp2^e$ is nonzero. After trimming zero end coefficients the signed difference is monic up to sign and has unit constant, so none of its roots has a power equal to a nonunit rational integer. Evaluating at the $m$ roots of modulus $2^{e/m}>1$ bounds the absolute resultant by $C_{m,e}2^{e(l-1)}$ using a geometric series. For $l=\lfloor n/e\rfloor-O_{m,e}(1)$ this is less than $p$, giving distinct sums through that length. At $e=1$, fixing the last $n-l$ bits therefore gives the asserted uniform fiber bound. [Binary expansions at roots of signed two](../../research/lehmer-mahler-measure/binary-sum-growth-when-a-power-hits-a-small-rational.md#binary-expansions-in-several-coordinates)

Conversely choose the $e$ dilations $2^l$, $0\le l<e$. Their binary factors at each word position multiply to $1+T+\cdots+T^{2^e-1}=(1-T^{2^e})/(1-T)$ at the corresponding phase. If $x^m=\pm2^e$, multiplying over positions cancels all but at most $m$ factors at each end in magnitude. The surviving factors have the form $|1-e_p(au)|$ with $u\ne0$. Outside an arbitrarily small fixed proportion of frequencies they all lie between a positive constant and two. This gives the announced annulus for their geometric mean. For $e=1$ the same cancellation is an identity up to a signed monomial before taking magnitudes. Clearing the $m$ denominators gives a product of $m$ binomials up to a signed translate and proves the converse to (2). Both sides vanish at the trivial character, so the asserted coefficient identity holds throughout the cyclic group ring.

The dependence on the number of dilations is genuine. For a fixed integer $d\ge2$, take $x=2^d\bmod p$. All but a relative density-zero set of primes have $r/n\to\infty$ in the sense that one can retain a density-one set on which this limit holds. On $2^{n-1}<p\le2^n$, the primes with $r\le n^2$ divide $\prod_{l\le n^2}(2^{dl}-1)$, whose logarithm is $O_d(n^4)$. Only $O_d(n^3)$ such primes can lie in the dyad. For $h<d$ and any fixed $L,\eta$, (1) precludes the annulus at all sufficiently large retained primes. No fixed $j$ and $0<e<d$ give $2^{dj}=\pm2^e$ over the rationals. With $d$ dilations the preceding telescoping gives the annulus at all primes under consideration.

## Which prime-field witnesses remain

In the published binary counting criterion, let $\log$ be base two. A prime is $\epsilon$-bad if some $x$ of order at least $(\log p)^{\log\log\log p}$ has $|S_d(x)|\le p^\epsilon$ for every integer $d\le\log p$, where $S_d(x)$ uses the sites $0$ through $d$. The supports are nested. At an odd prime the largest of them is exactly the set of size $Y$ here, since $\lfloor\log_2 p\rfloor=n-1$. The equivalent assertion in Theorem 4(c) is that for every $\kappa>0$ there is an $\epsilon>0$ for which the number of $\epsilon$-bad primes up to $X$ is $O_\kappa(X^\kappa)$. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

In fact any sequence with $r>3n$ and $Y=o(p)$ must satisfy both

~~~math
 \sup_u\frac{\#\{a\ne0:u\le\log R(a)\le u+L\}}{p-1}\longrightarrow0,
 \qquad
 \sup_{\substack{1\le k\le K\\v_i\ne0}}
        \frac{\|\Delta_{v_1}\cdots\Delta_{v_k}M\|_\infty}
             {\|\Delta_{v_1}\cdots\Delta_{v_k}M\|_2}\longrightarrow0
~~~

for each fixed $L,K$. Both follow by contraposition of the one-annulus theorem and (2). In particular every witness to an $\epsilon$-bad prime, for any fixed $0<\epsilon<1$, obeys these limits along any unbounded sequence of such primes. For a weighted test with an atom of size $\delta$, annulus concentration similarly vanishes when $r>(2\lfloor1/\delta\rfloor+1)n$ and $Y=o(p^{1/\lfloor1/\delta\rfloor})$.

The unresolved count can be confined to a band near the top of the spectrum. For $L>0$ let $A_J$ be the largest number of nonzero frequencies in any of the bins

~~~math
 kL\le\log(2^n/R(a))<(k+1)L,\qquad 0\le k\le J .
~~~

At every prime Cauchy–Schwarz followed by Parseval and a geometric sum gives

~~~math
 \frac1Y\ \le\ \sum_z(M_z/2^n)^2
     =\frac1p\sum_a (R(a)/2^n)^2
     \ \le\ \frac1p+\frac{A_J}{p(1-e^{-2L})}+e^{-2(J+1)L}.
~~~

Thus if $Y\le p/4$, already for $J=\lceil\ln(4Y)/(2L)\rceil$ at least one of those bins contains $(1-e^{-2L})p/(2Y)$ nonzero frequencies or more. There is no loss proportional to the number of bins. At a hypothetical sequence with $Y=p^{o(1)}$ and $r>3n$, this bin would contain $p^{1-o(1)}$ frequencies, yet their proportion would tend to zero by the annulus theorem. A uniform bound $A_{\lceil\lambda n\rceil}\le p^{1-\gamma}$ for any fixed $\lambda,\gamma,L>0$ on the remaining multipliers would give exponential subset-sum growth there by the displayed inequality. Obtaining a power saving for these near-maximal bins remains open.
