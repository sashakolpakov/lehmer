# Additive collision doubling after independent noise

Let $n=\lceil\log_2 p\rceil$, take $x\in\mathbb F_p^\times$ of order at least $n$, and write $Z=\sum_{i<n} e_i x^i$ for independent fair bits indexed from zero. For a probability $\nu$ on the prime cycle write
~~~math
 N(\nu)=\|\nu\|_2^{-2},\qquad R(\nu)=\frac{\|\nu*\nu\|_2}{\|\nu\|_2},
 \qquad \|\nu\|_2^2=\sum_{a\in\mathbb F_p}\nu(a)^2 .
~~~
Thus $1/N(\nu)$ is the probability of equality of two independent samples. The ratio $R(\nu)^2$ divides the probability of equality of two independent pair sums by the probability of equality of two independent samples. Take $\nu$ to be the law of $f(Z)+Y$, where $f$ is a polynomial of exact degree $D\ge1$ and $Y$ is any independent noise on the cycle.

Fix $K\ge2$ and define $b_D(K)$ to be the supremum of the $0<\epsilon<1$ for which infinitely many primes admit some such $x,f,Y$ with $N(\nu)\le p^{1-\epsilon}$ and $R(\nu)>1/K$. The supremum of the empty set here is zero. Let
~~~math
 E_D=\sup_P\frac{(1-D\log_2 M(P))_+}{\deg P},
~~~
where $P$ runs over the minimal polynomials of nontorsion algebraic units and $M$ denotes multiplicative Mahler measure. There is an absolute constant $C$ such that
~~~math
        E_D\ \le\ b_D(K)\ \le\ C\log(2K) E_D .                     \tag{1}
~~~
The lower bound already holds with $f(T)=T^D$ and $Y$ uniform on one arithmetic progression. It still holds if eligibility is strengthened to the published cutoff $T_p=(\log_2 p)(\log_2\log_2\log_2 p)$, on a positive relative density of primes for every fixed $\epsilon<E_D$.

Consequently the following is a stand-alone finite-group test. Seek one fixed positive integer $D$ such that, for every $0<\epsilon<1$, at every sufficiently large prime and every eligible $x$, a noisy monomial with $N(\nu)\le p^{1-\epsilon}$ satisfies
~~~math
             \Pr(V_1+V_2=V_3+V_4)\le\tfrac14\Pr(V_1=V_2),             \tag{2}
~~~
where the $V_i$ are independent with the common law of $Z^D+Y$ and $Y$ is uniform on an arbitrary arithmetic progression. At each fixed $D$, (2) at all these caps is equivalent to $M(P)\ge 2^{1/D}$ for every nontorsion unit. It is also equivalent to the same test with arbitrary independent noise and every degree-$D$ polynomial. Thus existence of such a $D$ is equivalent to a uniform positive measure gap.

For ordinary words there is a sharper set-theoretic result. If a fixed positive fraction of the fair words lies in a set $A$ with $|A+A|\le J|A|$ for any fixed $2^{10}\le J<2^{47}$, then $|A|\ge p^{\log_2 M_{10}-o(1)}$ at every eligible prime tending to infinity. Here $M_{10}=1.1762808\ldots$ is the degree-ten benchmark. The exponent is sharp even for sets containing all words. Formula (7) below gives the exact exponent for every fixed rank and polynomial degree.

There is an unconditional range for (2). For all sufficiently large fixed $D$, it holds even for arbitrary independent noise and arbitrary $f$ of degree $D$ whenever
~~~math
        N(\nu)\le p^{\,1-\exp[-cD^{1/3}\log D]}                       \tag{3}
~~~
with an absolute $c>0$, at all sufficiently large primes depending on $D$. Indeed if $D\log M(P)<\log2$, the degree bound $\log M(P)\gg(\log\log(3+d)/\log(3+d))^3$ implies $\log d\gg D^{1/3}\log D$. To invert the inequality, it first gives $\log d\gg D^{1/3}$, then $\log\log d\gg\log D$. Thus $E_D\le\exp(-c_0D^{1/3}\log D)$, and (1) with $K=2$ gives (3) on decreasing $c$. The interval of exponents still uncovered shrinks with $D$. The existence of one $D$ covering every exponent strictly below one remains open. [Dobrowolski's degree bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## From one collision ratio to a finite list of multipliers

Put $\tilde\nu(a)=\nu(-a)$ and $\rho=\nu*\tilde\nu$. On the character group take $u=|\widehat\nu|^2$, with averages uniform over characters. Parseval gives $R(\nu)^2=\mathbb E u^2/\mathbb E u$ and $R(\rho)^2=\mathbb E u^4/\mathbb E u^2$. Consecutive positive moment ratios increase by Cauchy–Schwarz. Thus $R(\nu)>1/K$ implies $R(\rho)>K^{-2}$ and $N(\rho)<K^2 N(\nu)$. The weighted Balog–Szemerédi–Gowers lemma for the symmetric $\rho$ now produces a symmetric approximate subgroup $A$ with $|A|\le C K^{C}N(\nu)$, with $A+A$ covered by at most $C K^C$ translates of $A$, and $\rho(a+A)\ge c K^{-C}$ for some $a$. The constants here are absolute. [Weighted Balog–Szemerédi–Gowers lemma](https://terrytao.wordpress.com/2012/01/13/254b-notes-4-the-bourgain-gamburd-expansion-machine/)

Write $J=|A+A|/|A|\le C K^C$. First use Green–Ruzsa to put the whole $A$ in one proper coset progression of rank bounded in $K$ and size at most $C_K |A|$. For sufficiently large $p$ the coset subgroup is trivial since this size is smaller than $p$. The parameter volume is at most $p^{1-\epsilon/2}$. Simultaneous approximation of its generators dilates the progression into an interval of length $p^{1-\delta'}$ for some $\delta'>0$ depending on $K,\epsilon$. Lift that interval to the integers. It has length less than $p/2$ eventually, so two sums of elements of the lift $A'$ agree modulo $p$ exactly when they agree as integers. In particular $|A'+A'|/|A'|=J$. [Green–Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) · [Simultaneous compression of a progression](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md)

The Freiman–Bilu theorem in the form of Green–Tao now covers $A'$ by at most $C_K$ translates of one progression of rank at most $\lfloor\log_2 J+1\rfloor\le C\log(2K)$ and parameter volume at most $C_K|A'|$. Their proper version suffices, and sets of at most two elements can be covered by singletons. Reduce this cover modulo $p$ and undo the first affine change of coordinates. The resulting boxes cover the entire $A$, each with the sharper rank bound and parameter volume at most $p^{1-\epsilon/2}$ for all sufficiently large primes. The presentation bounds volume even if properness is lost in reduction. [Green–Tao, Theorem 1.7 and Remark 1.10](https://arxiv.org/pdf/math/0511069#page=3)

One of the translated boxes has $\rho$-mass at least $c'_K>0$. The variable with law $\rho$ is a sum of $f(Z)$ and independent noise, since one reflected full sample can be placed wholly in the noise. Conditioning gives a translate of the box of $f(Z)$-mass at least $c'_K$. Simultaneous pigeonhole approximation of the box generators puts this box, after dilation, in an interval of length at most $p^{1-\delta}$ with $\delta=c\epsilon/\log(2K)$ for an absolute $c>0$. The positive-mass interval theorem now puts *all* the monomial values $v Z^D$ in a centered interval of radius $O_{D,K,\epsilon}(n^D p^{1-\delta})$ for one $v\ne0$. In particular $1-|\mathbb E\exp(2\pi i vZ^D/p)|\le p^{-\delta}$ for sufficiently large $p$. [Compression of the box and the positive-mass interval theorem](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#a-positive-fraction-in-an-interval-controls-every-monomial-value)

The inverse theorem for such a Fourier deficit puts $x$ on a fixed finite list of scalar reductions of nontorsion units. On that list it gives $e_P=(1-D\log_2 M(P))/\deg P\ge\delta/2$ for at least one marked polynomial, and every ordinary binary equality holds over its root exactly when it holds at $x$. The inverse uses only an unbounded multiplicative order to exclude the finite torsion list. Its per-source Fourier estimate holds at every reducing prime. In particular $\deg P\le2/\delta$, and the native support lower bound gives $n^{-1}\log|\operatorname{supp}Z|\ge0.44\log M(P)$. These conclusions are uniform over the choice of noise and its number of summands. Since $E_D\ge\delta/2$, this proves the upper bound in (1). [Small Fourier deficit and full partition recovery](fourier-bias-of-a-power-of-one-ordinary-subset-sum.md)

## A matching witness with uniform interval noise

Choose $0<\epsilon<a<e_P$ for one of the units in the definition of $E_D$. On a positive proportion of primes there is an eligible scalar reduction with the monomial, after dilation, contained in an interval of length $M=p^{1-e_P+o(1)}$ or smaller. This follows from the fixed-source monomial Fourier estimate and mixed differences, including the two ends of the exponent window via the fixed unit recurrence. [Entire monomial image at a fixed source](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#the-exact-exponent-for-fixed-positive-mass)

Work in those dilated coordinates and add independent uniform noise $U$ on $[0,L)$ with $L=\lfloor p^{1-a}\rfloor$. Translate the resulting law to put its monomial summand in $[0,M)$. Translation preserves both norms in the ratio. Each translate of $U$ by a possible summand differs from $U$ by at most $(2M/L^2)^{1/2}$ in counting $\ell^2$. The same holds for their mixture $\nu$. Hence $\|\nu-U\|_2=o(\|U\|_2)$, and $\|\nu*\nu-U*U\|_2\le2\|\nu-U\|_2$ by Young's inequality. For $2L<p$ the triangular convolution gives exactly
~~~math
 \frac{\|U*U\|_2^2}{\|U\|_2^2}
   =\frac{L^2+2\sum_{j=1}^{L-1}j^2}{L^3}
   =\frac23+\frac1{3L^2}.
~~~
Thus $N(\nu)=(1+o(1))L\le p^{1-\epsilon}$ and $R(\nu)\to\sqrt{2/3}>1/K$. Undoing the dilation gives uniform arithmetic progression noise for the original monomial. Taking the supremum over the chosen $P,\epsilon$ proves the lower bound in (1).

## Every additive convolution time

Along any sequence of eligible multipliers with $n^{-1}\log|\operatorname{supp}Z|\to0$, fix $D$ and $0<\epsilon<1$. The ratio $R(\nu)$ tends to zero uniformly over all the preceding $f,Y$ with $N(\nu)\le p^{1-\epsilon}$: a ratio bounded away from zero would put $x$ on a fixed finite list with a positive lower bound for the ordinary support exponent. In particular take $\mu$ to be the law of $f(Z)$, and $C_j=\|\mu^{*j}\|_2^2$ for every integer $j\ge1$. For every fixed $A>0$, ultimately
~~~math
 C_{2^k}\le \max\big\{p^{-1+\epsilon},\;2^{-Ak}C_1\big\}
                  \qquad(k\ge0).
~~~
Indeed $C_{2j}/C_j=R(\mu^{*j})^2$ and $\mu^{*j}$ contains one independent $f(Z)$ summand. Until the threshold is crossed the ratio is at most $2^{-A}$, and afterwards $C_j$ is nonincreasing. This controls all additive times with one estimate on the original polynomial image.

## Several coordinates of noise in the same prime cycle

For every positive integer $r$ with $(151/210)^{r/2}>1/K$ there is the stronger lower bound
~~~math
          b_D(K)\ \ge\ \sup_P \min(r,\deg P)
                  \frac{(1-D\log_2 M(P))_+}{\deg P}.                  \tag{4}
~~~
For example $r=4$ works at the fixed threshold $K=2$, since $2\cdot151^2>210^2$. Taking the real root of $T^3-T-1$ at $D=1$ gives $b_1(2)\ge1-\log_2(1.324718)>0.594$. The other two conjugates form a nonreal conjugate pair, both of modulus less than one, by the negative discriminant and the unit constant term. The stated decimal is an upper bound for the real root by direct substitution. Formula (4) concerns the allowed arbitrary noise on the prime cycle.

Fix a unit $\alpha$ of degree $d$ and $e=(1-D\log_2M(\alpha))/d>0$. At a reducing prime choose $x$ as above. The order $O=\mathbb Z[\alpha]$ maps onto $\mathbb F_p$ with kernel ideal $I$ of index $p$. Use all real embeddings and the real and imaginary coordinates of one embedding from each nonreal pair, obtaining a real vector space of dimension $d$. Divide each coordinate belonging to $\sigma$ by
~~~math
              b_\sigma=n^{D+1}\max(1,|\sigma\alpha|)^{D(n-1)} .
~~~
Let $V$ be the product of these $d$ scalings, counted twice for a complex pair. Then $V=p^{1-de+o(1)}$. Every scaled embedding coordinate of a native monomial word $(\sum_i e_i\alpha^i)^D$ has absolute value at most $1/n$. The scaled lattices $\Gamma$ and $\Lambda$ of $O$ and $I$ have covolumes $c_P/V$ and $c_P p/V$ respectively.

Set $T=(p/V)^{1/d}=p^{e+o(1)}$. The shortest nonzero vector of $\Lambda$ has length $\gg_P T$. Indeed for $0\ne w\in I$ the integer $|N(w)|=[O:wO]$ is a multiple of $p$, and the product of its embedding absolute values is at most a fixed factor times $V$ times the $d$th power of its scaled length. Minkowski's second theorem gives $d$ independent vectors of $\Lambda$ of length $O_P(T)$ because the determinant is $c_P T^d$. Their sublattice has bounded index by Hadamard's inequality. To pass to a basis of $\Lambda$, in their coordinates every superlattice of bounded index $j$ lies between $\mathbb Z^d$ and $j^{-1}\mathbb Z^d$. Only finitely many occur at fixed $P$, giving basis vectors of length $O_P(T)$. The inverse of this basis matrix has norm $O_P(1/T)$, by its determinant and cofactors.

In the basis coordinates $\Lambda=\mathbb Z^d$, so the subgroup $G=\Gamma/\Lambda$ is the original additive prime cycle inside $\mathbb T^d$. The image of its monomial word is within $p^{-e+o(1)}$ of zero in every torus coordinate. Moreover $G$ has a tiling by equal Haar-volume cells around its $p$ points, each of diameter at most $\Delta=p^{-e+o(1)}$. Use a fundamental parallelepiped of $\Gamma$ from any fixed basis of $O$: the scalings have reciprocal at most $n^{-D-1}$ before applying the basis change of norm $O_P(1/T)$. Translates by $G$ of this same cell tile the torus up to their boundaries.

Replace $r$ by $\min(r,d)$. Choose $0<a<e$ and set $l=p^{-a}$, so $\Delta=o(l)$. Let $Q=[0,l)^r\times\mathbb T^{d-r}$, and write $U$ for the uniform probability on $G\cap Q$. Its size is $(1+o(1))p l^r$ by the cell tiling, sandwiching $Q$ between its coordinatewise contractions and expansions by $\Delta$. For each fixed integer $j\ge1$,
~~~math
     \|U^{*j}\|_2^2=\frac{c_j^r+o(1)}{p l^r},\qquad
     c_j=\int_{\mathbb R}(\mathbf1_{[0,1]}^{*j}(y))^2\,dy.             \tag{5}
~~~
For the count, choose $2j-1$ uniform group elements and derive the last by the signed sum imposing equality between the two $j$-term sums. The desired probability that all elements lie in $Q$ is $(c_j^r+o(1))l^{(2j-1)r}$. To verify it, sample a uniform point of each chosen element's cell. These $2j-1$ points are independent Haar variables, and the derived last point differs from the derived group element by at most $(2j-1)\Delta$ in every coordinate. The group probability is sandwiched between the two corresponding Haar probabilities for the box contracted and expanded by $(2j-1)\Delta$. In either case the box is a translated product with first $r$ side lengths $l+O_j(\Delta)$. Translation preserves the equality. At fixed $j$ and sufficiently small $l$, the one-coordinate Haar integral equals $c_j(l+O_j(\Delta))^{2j-1}$ by scaling, since both sums on this interval have range shorter than one. The remaining coordinates are unrestricted. Multiply by $p^{2j-1}$ and divide by $|G\cap Q|^{2j}$ to obtain (5).

The fraction of points in the symmetric difference of $G\cap Q$ with any translate by a monomial word is $o(1)$ relative to $|G\cap Q|$, by the same box sandwich. Thus for the monomial law $\mu$, $\|\mu*U-U\|_2=o(\|U\|_2)$. The law $\nu=\mu*U*U$ uses independent noise. Young's inequality and (5) show that $N(\nu)\asymp p l^r$ and $R(\nu)^2\to(c_4/c_2)^r$. To evaluate the constants, $c_j$ is the density at $j$ for the sum of $2j$ independent uniforms on $[0,1]$, by reflection. Integrating the simplex by inclusion-exclusion gives
~~~math
 c_j=\frac{1}{(2j-1)!}\sum_{s=0}^j(-1)^s\binom{2j}s(j-s)^{2j-1},
 \qquad c_2=\frac23,\quad c_4=\frac{151}{315}.
~~~
It follows that $R(\nu)>1/K$ eventually, while $N(\nu)\le p^{1-\epsilon}$ for every $\epsilon<ra$. Eligible reductions have positive relative density as above. Letting $a$ increase to $e$ proves (4).

## Keeping the parameter volume through coefficient extraction

There is a second constraint on the same marked $P$. Pass to any subsequence with the failure above on which the finite-list polynomial is fixed, and write $d=\deg P$, $H=\log M(P)$. Then
~~~math
                    \epsilon\le 1-DH/\log 2=d e_P.                    \tag{6}
~~~
To see this, keep the original box from the Freiman–Bilu cover before its second compression. Write it as $a+B$, with $0\in B$ and parameter volume at most $C_K|A|\le C'_K p^{1-\epsilon}$. For the event $f(Z)\in a+B$ the interval theorem's coefficient extraction can be performed in $B$ itself.

On each block of $L$ consecutive sites one can fix the outside bits so that at least the same fraction $\eta=c'_K$ of the local words remain in the event. For each block there are $O_{D,\eta}(1)$ exceptional bits. For every set of $D$ other distinct bits, their degree-$D$ coefficient in the multilinear polynomial of the block, multiplied by one common nonzero integer $U$, is an integral combination of the retained evaluations with coefficient one-norm $O_{D,L}(1)$. This is the rational evaluation-matrix identity from the positive-mass interval theorem. Apply it to $f(Z)-a$ so all these evaluations belong to $B$. Consequently $v x^j$ belongs to $C(B-B)$ for $v=UD!\operatorname{lc}(f)$ and $j$ the sum of such a $D$-set of sites. For a positive integer $C$, $C(B-B)$ denotes its ordinary $C$-fold sum. The same $v$ works for every block, and $C$ depends only on $D,L$. [Coefficient extraction on a dense cube section](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#a-positive-fraction-in-an-interval-controls-every-monomial-value)

As in that proof, omitting one bit in strings of $D+1$ gives, on each complete block of $DL$ consecutive exponents, all but $O_{D,\eta}(1)$ readings of $v x^j$. Choose fixed $L$ sufficiently large that each such block contains a run of $d$ known exponents. Forward and backward propagation with the fixed monic unit relation $P(x)=0$ expresses each remaining reading in the block as a bounded integer combination of known readings. It also handles the two end blocks, each of length $O_D(L)$. Thus for some fixed $C'$ every $v x^j$ with $0\le j<N=D(n-1)+1$ belongs to $C'(B-B)$. A fixed digit cap $k$ now puts all dilated width-$N$ sums with digits $0,\dots,k$ in $kNC'(B-B)$. Its cardinality is at most $(2kNC'+1)^r$ times the original parameter volume, where $r$ is the fixed rank. This is $p^{1-\epsilon+o(1)}$.

On the other hand, for sufficiently large fixed $k=k(P)$ the width-$N$ digit sums over the native root number at least $c_P e^{NH}$. One elementary proof uses the power-basis matrix $T$ of multiplication by the unit. For $j=N-d$, the body $[-1,1]^d+T^j[-1,1]^d$ has volume $\gg_P e^{jH}$. In real embedding coordinates use the first box on the contracting and neutral coordinates and the powered box on the expanding ones, shrinking each original cube by a fixed factor and using disks in the complex planes. Rounding points to nearest lattice points puts at least this many different integer points in $[-2,2]^d+T^j[-1,1]^d$, since a unit cube has volume one. Write such a point as $u+T^j z$ with $u,z$ in the respective cubes. Round $z,Tz,\dots,T^{j-1}z$ coordinatewise, using the integer target as the final state. Subtract $T$ times each rounded state from the next. The differences are integer vectors bounded in terms of $T$ alone, including the final error $u$. The initial state is bounded as well. Unrolling this recurrence expresses the target by bounded signed scalar digits on the positions through $j+d-1=N-1$, since each bounded integer vector is a bounded combination of the first $d$ basis powers and at most $d$ shifted blocks overlap at any one position. Shifting the entire digit alphabet to $0,\dots,k$ preserves the count. [Native digit counts including neutral coordinates](../2026-12-09/where-radicals-of-one-unit-first-hit-the-prescribed-half.md#native-values-and-the-primes-below-the-transition)

All these distinct sums survive reduction. A nonzero signed digit difference at the native root has nonzero integer norm of magnitude at most $(kN)^d e^{(N-1)H}<p$ eventually, because the positive-deficit mark already satisfies $DH<\log2$. Vanishing at $x$ would make this norm divisible by $p$. Comparing the two counts gives (6).

## The limiting profile recovers the size of the gap

Let $e_P=(1-D\log_2 M(P))_+/\deg P$ and $h=\inf_P\log M(P)$. Uniformly in $D\ge1$ and $K\ge2$, there are absolute comparison constants in
~~~math
 b_D(K)\ \asymp\ \sup_P\min(\deg P,\log(2K))\,e_P .
~~~
The upper bound follows from the two estimates for the same marked $P$, namely $\epsilon\le C\log(2K)e_P$ and (6). For the lower bound choose $r$ comparable to $\log(2K)$ with $(151/210)^{r/2}>1/K$ and apply (4). The exact coefficient of the dimension contribution in (6) also gives
~~~math
             \lim_{K\to\infty} b_D(K)=(1-Dh/\log 2)_+ .
~~~
Indeed (6) bounds every term by the right side. Given any fixed unit, choose $K$ large enough for $r=\deg P$ in (4). Monotonicity in $K$ then gives the converse after taking the supremum over units. For $D=1$ the numerical infimum $h$ equals $(1-\lim_K b_1(K))\log2$ since the cubic example gives $h<\log2$. A strict upper bound below one for this limiting collision exponent is the remaining positive-gap question in this formulation.

## The exact exponent for small-doubling sets

There is a version with no noise and an exact answer at every integer rank. Fix $r,D\ge1$ and $0<\eta\le1$. Let $\beta_D(r)$ be the supremum of the $0<\epsilon<1$ for which, at infinitely many eligible primes, some $x$, some degree-$D$ polynomial $f$, and some nonempty $A\subseteq\mathbb F_p$ satisfy
~~~math
 |A|\le p^{1-\epsilon},\qquad |A+A|\le 2^r|A|,
 \qquad \Pr(f(Z)\in A)\ge\eta .
~~~
As before the empty supremum is zero. Then
~~~math
       \boxed{\displaystyle \beta_D(r)=\sup_P \min(r,\deg P)\,e_P}.   \tag{7}
~~~
This value is the same if one requires $f(T)=T^D$ and $A$ to contain every monomial word. One may use any fixed doubling bound $2^r\le J<2^{r+1}$ in place of $2^r$. Thus the optimal exponent is constant on each half-open dyadic interval of doubling constants. Either order cutoff above gives the same answer.

For the upper bound apply full-set rectification and the Freiman–Bilu cover directly to $A$. Its integer lift has doubling at most $J<2^{r+1}$. Taking the positive slack in the Freiman–Bilu dimension bound smaller than $r+1-\log_2 J$ gives rank at most $r$. Some translated box of parameter volume at most $C_J|A|$ carries a positive mass depending only on $J,\eta$. For every fixed $0<\gamma<\epsilon/r$ this box dilates into an interval of length at most $p^{1-\gamma}$ for large $p$. Indeed choose $\gamma<\gamma'<\epsilon/r$ and partition the circle for its $j$th generator into $\lceil L_j p^{\gamma'}\rceil$ equal parts, where the side length is $L_j$. The number of product cells is $O_r(|A|p^{r\gamma'})<p$. A collision gives a nonzero dilate of the entire box in a translated interval of length $O_r(p^{1-\gamma'})$. The interval and monomial Fourier theorems put $x$ on a fixed finite list, with $e_P\ge\gamma-o(1)$ for the fixed source along a subsequence. The original box gives $d e_P\ge\epsilon$ by (6). Thus $\sup_P\min(r,d)e_P\ge r\gamma$, and letting $\gamma$ increase gives the upper bound.

For the lower bound take $e_P>0$, set $r'=\min(r,d)$ and use the box $Q=[-l,l]^{r'}\times\mathbb T^{d-r'}$ in the torus model above, with $l=p^{-a}$ and $0<a<e_P$. A translation argument attains the exact doubling bound $2^{r'}$. For $z$ Haar-uniform in the torus, let $A_z=G\cap(z+Q)$ and $B_z=G\cap(2z+2Q)$. Haar invariance and its preservation under doubling give $\mathbb E|B_z|=2^{r'}\mathbb E|A_z|$ for $4l<1$. Some center thus has $|B_z|\le 2^{r'}|A_z|$. The cell count gives $|A_z|=(1+o(1))p(2l)^{r'}$ uniformly in the center, so this set is nonempty. Choose $h\in G$ within one cell diameter of $z$. Then $A=A_z-h$ contains every monomial word, since both the new center displacement and every monomial coordinate have size $p^{-e+o(1)}=o(l)$. Also $|A+A|\le|B_z|\le2^{r'}|A|$, because $A_z+A_z\subset B_z$. Hence $\beta_D(r)\ge r'e_P$ after letting $a$ increase. This proves the positive-density lower bound at the stronger order cutoff as well.

### The ordinary profile through rank 46

Write $a_j=1-\log_2 M_j$ for the plastic cubic ($j=3$), the least degree-eight measure ($j=8$) and the degree-ten benchmark ($j=10$). The complete list of values through rank 46 is
~~~math
 \beta_1(r)=
 \begin{cases}
   r a_3/3 & 1\le r\le 3,\\
   a_3     & 4\le r\le 7,\\
   a_8     & r=8,\\
   9a_{10}/10 & r=9,\\
   a_{10}  & 10\le r\le 46.
 \end{cases}
~~~
In particular at every rank from 10 through 46, capturing any fixed positive fraction of the fair ordinary words with such a small-doubling set requires $|A|\ge p^{\log_2 M_{10}-o(1)}$. Sets containing every ordinary word attain this exponent along eligible scalar reductions of the benchmark.

Here is the comparison. Even-degree minima through 54 are known. Among degrees three through nine only degree eight has a minimum below the plastic number. The quadratic minimum is the golden ratio. All nontorsion odd-degree units are nonreciprocal and have measure at least the plastic number. Hence every degree from ten through 55 is dominated in (7) by the degree-ten benchmark. A quadratic contributes less than the cubic since $1.6180<M_2<1.6181$ and $1.3247<M_3<1.3248$. The remaining comparison uses $1.2806<M_8<1.281$ and $1.17628<M_{10}<1.17629$. Substituting the three resulting $a_j$ into (7) gives the displayed values whenever larger degrees cannot improve them. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For $r\le10$ the bound $r/56$ from all $d\ge56$ is already smaller than $ra_{10}/10$. For $10\le r\le46$, it suffices to check the upper endpoint against $a_{10}$. Every $d\ge61$ contributes at most $46/61<a_{10}$, and the odd degrees obey Smyth's bound. At $d=56,58,60$ exceeding $a_{10}$ would require $M(P)<2^{1-da_{10}/46}$, whose respective upper bounds are $1.049,1.025,1.001$. The degree-56 weighted determinant gives $M(P)>1.0605$. In even degrees 58 through 64 the bound is $M(P)>21/20$ for stable units. A unit of smaller measure in one of these degrees would have to be stable, since otherwise class-product descent gives a unit of equal measure and at most half the degree, excluded by the census. This accounts for every degree. Whether this plateau persists at all larger ranks is exactly whether the degree-ten benchmark has minimum measure. [Degree-56 weighted determinant](../2026-12-15/a-degree-56-measure-bound-from-weighted-confluent-rows.md) · [Uniform bound in degrees 58 through 64](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

More generally, if a unit of measure below $M_{10}$ exists, the first integer $r\ge10$ where the plateau ends is exactly
~~~math
     1+\left\lfloor\min_{P:\,1<M(P)<M_{10}}
          \frac{(\deg P)a_{10}}{1-\log_2 M(P)}\right\rfloor .
~~~
The minimum exists since the expression is at least $(\deg P)a_{10}$ and bounded degree and measure give a finite list. This is a different index from the first dyadic score drop. In particular $\beta_1(47)>a_{10}$ holds exactly if there is a degree-56 unit polynomial with $M(P)^{47}<M_{10}^{56}/2^9$, a threshold $M(P)<1.062599$ after rounding up. Indeed $47/62<a_{10}$, the odd degrees obey Smyth's bound, and at degrees 58 and 60 the required upper bounds are $1.039$ and $1.016$, both below $21/20$. Such a degree-56 unit would already be restricted to the two trace signatures and endpoint conditions available below $1.0635$. Its existence remains open here. [The degree-56 trace and resultant restrictions](../2026-12-15/the-two-trace-signatures-and-endpoint-resultants-below-1-0635.md)

### Inverse-polynomial capture probabilities

Fix $C>0$. Equation (7), including its matching full-support lower bound, is unchanged if the required capture probability is $n^{-C}$. Under the Freiman–Bilu cover, one box before compression carries at least $c_J n^{-C}\ge n^{-C-1}$ at all sufficiently large primes. The inverse-polynomial interval theorem applied after compression still supplies a fixed unit source and a monomial interval with only a $p^{o(1)}$ enlargement. Thus $e_P\ge\gamma-o(1)$ as in the proof of (7). For the second upper bound one needs the original box. In the sparse-window argument choose the successful corners in that box itself, fixing each corner's parameter vector. Their alternating sum cancels the translation. The same scalar adjugates, denominator clearing and recurrence propagation apply in every parameter coordinate. They give representatives for every $v x^j$ through $D(n-1)$ in a box on the original generators whose parameter lengths have expanded by only $p^{o(1)}$, with a common $v$ across coordinates and windows. Consequently the bounded-digit sums of width $D(n-1)+1$ used in (6) have size at most $p^{1-\epsilon+o(1)}$ even at this mass. Their native lower bound yields $d e_P\ge\epsilon$ as before. [Inverse-polynomial mass in short progressions of polynomial word values](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md)

In particular fix $J<2^{47}$, $\delta>0$, and $C>0$. If $|A+A|\le J|A|$ and $|A|\le p^{\log_2 M_{10}-\delta}$, then $\Pr(Z\in A)<n^{-C}$ for every eligible multiplier at every sufficiently large prime depending on $J,\delta,C$. Indeed the rank-46 test includes every such $A$ (allowing a larger fixed $J<2^{47}$ when needed), and a subsequence with mass at least $n^{-C}$ would exceed its optimal deficit by $\delta$. This holds separately for every fixed inverse power of $\log p$.
