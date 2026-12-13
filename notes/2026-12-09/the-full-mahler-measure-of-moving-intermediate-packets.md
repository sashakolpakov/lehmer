# The full Mahler measure of moving intermediate coefficient packets

Let $L(T,Y)$ be a nonzero integral polynomial of bidegree $(a,q)$ with $a,q\ge1$. Write $m$ for logarithmic Mahler measure on the torus of the indicated dimension. Let $D>a$ be an integer, and suppose $F(T)=L(T,T^D)$ is monic up to sign with unit constant coefficient. Write $d=\deg F$, so $qD\le d<(q+1)D$. There is an absolute $C$ such that

$$
-C[1+m(L)]\sqrt{\frac{qa\ln(2d)}D}
\ \le\ m(F)-m(L)\ \le\ \frac{a\ln2}{D}. \tag{1}
$$

Both the bivariate polynomial and its specialization may factor with multiplicity. The number of intermediate packets and their coefficients may grow. If $qa\ln(2d)=o(D)$ and either log measure stays bounded, the difference tends to zero. Along sequences where $m(L)$ tends to infinity under the same degree condition, their ratio tends to one. The comparison concerns the whole specialization.

Boyd–Lawton convergence for a fixed polynomial under monomial substitutions and effective estimates in terms of support diameter and number of monomials are discussed by Brunault, Guilloux, Mehrabdollahei and Pengo, Theorems 1.1 and 4.1. Here integer coefficient lattices give (1) for moving integral polynomials on the indicated sections. [Primary paper](https://doi.org/10.5802/aif.3611)

## Averaging over the roots of a circle point

For almost every $y$ on the circle, factor $L(T,y)$ into its leading coefficient and linear factors $T-\lambda$. Under the map $T\mapsto T^D=y$ the mean contribution of each linear factor over the $D$ preimages is $D^{-1}\ln|y-\lambda^D|$. It is at most $\ln^+|\lambda|+D^{-1}\ln2$. Jensen's formula in $T$, followed by integration in $y$, gives the upper bound in (1). The leading coefficient is the same in the two averages. The exceptional values where the degree drops or the section vanishes contribute zero to the integrals, since the specialization is nonzero. This side also holds for complex coefficients.

## The exact lattice on a rectangle of original exponents

First let $G$ be an irreducible integral factor of $L$ of positive degree in both variables. Write $b=\deg_T G$, $p=\deg_Y G$, $s=m(G)$, $f(T)=G(T,T^D)$, and $d_f=\deg f$. Signs can be chosen so that $f$ is monic with unit constant coefficient, since the leading and constant coefficients of its integral cofactor multiply those of $f$ to units. In particular $G$ is primitive. Let $f_0$ be the monic product of the distinct irreducible factors of $f$.

Put $\mathcal D=T\partial_T+D Y\partial_Y$. The two partial degrees of $\mathcal DG$ do not increase. If $G$ divided it, then $\mathcal DG=cG$ for a constant $c$. The weights $i+Dj$ on the monomials $T^iY^j$ of $G$ are all distinct since $b<D$, which excludes this equality for a polynomial having two or more terms. Primitivity over $\mathbb Q[T]$ and Gauss's lemma thus give a nonzero $Y$-resultant of $G$ and $\mathcal DG$. Its $T$-degree is at most $2bp$, by the Sylvester matrix. The polynomial Bézout identity for this resultant, specialized at $Y=T^D$, shows that $\gcd(f,Tf')$ divides it in $\mathbb Q[T]$. Thus

$$
\deg f_0\ge d_f-2bp\ge pD-2bp. \tag{2}
$$

Take integers $k\ge p$, $w=D-(k-p)b-2bp\ge1$. In the coefficient rectangle $0\le i<w$, $0\le j<k$, send $W(T,Y)$ to $W(T,T^D)\bmod f_0$. The integral kernel consists exactly of the multiples of $G$ lying in the rectangle. Indeed, pseudodivision in $Y$ after multiplication by the $(k-p)$-th power of the leading $Y$-coefficient of $G$ gives a remainder of $Y$-degree less than $p$ and $T$-degree at most $w-1+(k-p)b=D-1-2bp$. Each eliminated row raises the coefficient degree by at most $b$. If $W(T,T^D)$ vanishes modulo $f_0$, so does the specialized remainder. Its degree is strictly below $pD-2bp$, and its distinct rows have disjoint exponent intervals. By (2) every coefficient vanishes. It follows that $G\mid W$ in $\mathbb Q(T)[Y]$. Since $G$ is primitive in $\mathbb Z[T][Y]$, Gauss's lemma gives $W\in G\mathbb Z[T,Y]$. Conversely every such multiple gives a return. Partial degrees add under nonzero multiplication, so a basis of the kernel consists of the translates $T^iY^jG$ with $0\le i<w-b$, $0\le j<k-p$. Empty ranges give rank zero. The sites in this rectangle have distinct physical exponents $i+Dj<kD$. [Pseudodivision for intermediate packets](reading-consecutive-blocks-with-intermediate-coefficient-packets.md)

## Gram–Schmidt lengths and a finite alphabet

Use the Euclidean norm of the coefficient vector in this rectangle. Order the basis by $j$ first and then by $i$, both increasing. Each Gram–Schmidt residual has the form $GV$ where $V$ has coefficient one on its largest monomial in this order. Jensen's formula first in $Y$ and then in $T$ gives $m(V)\ge0$, including when the other coefficients of $V$ are real. Parseval and Jensen give $\|GV\|_2\ge\exp m(GV)\ge e^s$. For the kernel $\Lambda$, Euclidean Gaussian summation in one basis coefficient at a time now gives

$$
\sum_{v\in\Lambda}e^{-\|v\|^2/(2\sigma^2)}
\le \theta(\sigma e^{-s})^{\mathrm{rank}\Lambda},\qquad
\theta(u)=\sum_{h\in\mathbb Z}e^{-h^2/(2u^2)}. \tag{3}
$$

Indeed condition first on all later basis coefficients. The orthogonal coordinate of the first basis vector runs over a translate of its Gram–Schmidt length times the integers. The one-dimensional shifted Gaussian sum is bounded by its centered value by Poisson summation. Eliminate that coefficient and continue in the orthogonal quotient. The convention for rank zero gives one.

On the $N=wk$ rectangle sites put independent $\mathrm{Bin}(r,1/2)$ digits with integer $r\ge1$. The difference of two digits has mass $p_r(h)=4^{-r}\binom{2r}{r+h}$. With $\sigma^2=(r+1/2)/2$,

$$p_r(h)\le p_r(0)e^{-h^2/(2\sigma^2)}.$$

For $0<h\le r$ sum $2\operatorname{arctanh}((j-1/2)/(r+1/2))\ge 2(j-1/2)/(r+1/2)$ over $1\le j\le h$ in the logarithm of the binomial ratio. The negative and out-of-range cases follow by symmetry and vanishing. The collision probability modulo $f_0$ is at most $[p_r(0)\theta(\sigma e^{-s})]^N$ by (3), as $\mathrm{rank}\Lambda\le N$ and $\theta\ge1$. Given $0<\epsilon\le1/2$, take $r=\lceil C_0e^{2s}/\epsilon^2\rceil$ for an absolute $C_0$. Stirling gives $p_r(0)\sqrt{2\pi}\sigma\le1+C_1/r$. Poisson summation gives $\theta(u)=\sqrt{2\pi}u[1+2\sum_{h\ge1}e^{-2\pi^2u^2h^2}]$. Since $s\ge0$ for an integral polynomial, these formulas give $p_r(0)\theta(\sigma e^{-s})\le e^{-s+\epsilon}$ and $\ln(r+1)\le 2s+C\ln(2/\epsilon)$. The support of the residue modulo $f_0$ therefore has logarithm at least $wk(s-\epsilon)$ by Cauchy–Schwarz.

For an upper bound evaluate every word at the distinct roots of $f_0$, taking one embedding from each complex conjugate pair. Its coordinate at a root $\lambda$ has modulus at most $r kD\max(1,|\lambda|)^{kD}$. Cover real coordinates, and real and imaginary parts of complex coordinates, by intervals of length $1/4$. Two words in the same product box must have the same residue: otherwise their difference gives a nonzero algebraic integer on some irreducible factor, with modulus strictly less than one at every conjugate on that factor. This contradicts its nonzero integral norm. Counting boxes yields a logarithmic upper bound $kD\,m(f_0)+\deg(f_0)\ln[C(r+1)kD]$. Every irreducible monic integral factor has nonnegative log measure. Consequently

$$
m(f)\ge \frac wD(s-\epsilon)
-\frac {d_f}{kD}\,[2s+C\ln(2/\epsilon)+\ln(CkD)]. \tag{4}
$$

## Summing the factors

Write $L=\pm\prod_i G_i^{e_i}$ over $\mathbb Z[T,Y]$. Its integer content is one since $F$ is monic up to sign. Factors depending only on $T$ or only on $Y$ have exactly the same log measure after specialization. For the remaining factors write $s_i=m(G_i)$, $p_i=\deg_YG_i$, $b_i=\deg_TG_i$, and $d_i=\deg G_i(T,T^D)$. Then $\sum e_i\le q$, $\sum e_i d_i\le d$, $\sum e_i s_i\le m(L)$, and $\sum e_i d_i s_i\le d\,m(L)$. These inequalities hold even when different specializations share a univariate factor.

Set $v=\sqrt{qa\ln(2d)/D}$. If $v$ exceeds a positive absolute constant, the desired lower bound follows from $m(F)\ge0$. Otherwise choose

$$k=\left\lfloor\sqrt{qD\ln(2d)/a}\right\rfloor,\qquad \epsilon=v/(2q).$$

For sufficiently small absolute $v$, $q\le k\le D$, $(k+2q)a/D\le C v$, and $q\ln(2d)/k\le C v$. Each rectangle has $w_i/D\ge1-Cv$ and $w_i\le D$. Also $\ln(2/\epsilon)+\ln(CkD)\le C\ln(2d)$, since $D\le d$ and $v\ge D^{-1/2}$. Sum (4) with multiplicities and add the pure factors. The error from the rectangle widths is at most $Cv\,m(L)$, the alphabet approximation costs at most $q\epsilon$, and the last term costs at most $(d/(kD))[2m(L)+C\ln(2d)]\le Cv[1+m(L)]$. This proves (1) with one absolute constant for all the stated polynomials.
