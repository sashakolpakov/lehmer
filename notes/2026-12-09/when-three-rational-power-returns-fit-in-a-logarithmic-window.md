# When three rational power returns fit in a logarithmic window

Let $p$ be prime, $n=\lfloor\log_2 p\rfloor$, and $y\in\mathbb F_p^\times$. Consider the fair binary sum $\sum_{j=0}^{n-1}\xi_j y^j$, its support $S_n$, and its largest atom $e^{-E_n}$. Three power returns to pairwise coprime integers give an explicit finite lower bound for $E_n$. For fixed targets there is also a restriction on when the bound can apply. The primitive vector of return exponents must grow faster than $n^2$ as the prime grows.

## A finite count with explicit costs

Take pairwise coprime integers $r_1,r_2,r_3>1$ prime to $p$, and signed integers $a_i$ with $y^{a_i}=r_i\pmod p$. Set $A=\sum_i |a_i|$. Choose an integer $m\ge1$ such that

$$
n(r_1r_2r_3)^m <p .
$$

For $i\in\{1,2,3\}$ and its complementary indices $j,k$, define

$$
K_i=\max_{b\in\mathbb Z}
\#\{(s,t)\in\{0,\ldots,m\}^2:\ b\le a_js+a_kt<b+n\},
\qquad B=1+\lfloor mA/n\rfloor .
$$

Then

$$
\log|S_n|\ \ge E_n\ \ge (\log 2)
\left\lceil\frac{(m+1)^3}{B\min_i K_i}\right\rceil.                 \tag{1}
$$

For $u\in\{0,\ldots,m\}^3$, the products $R(u)=\prod_i r_i^{u_i}$ are distinct positive integers smaller than $p$. Thus their exponents $a\cdot u$ are distinct even modulo the multiplicative order of $y$. These integer exponents occupy an interval of length $mA$ measured between its endpoints, so $B$ consecutive disjoint windows of $n$ integers cover it. One window contains at least $(m+1)^3/B$ points. Fix $i$ attaining the least $K_i$. At a fixed value of $u_i$ at most $K_i$ points can occur in this window. Take one point for each attained $u_i$.

For a prime $\ell\mid r_i$, these selected products have distinct $\ell$-adic valuations. In a nonempty signed sum with coefficients $\pm1$, the single term of least valuation survives modulo the next power of $\ell$. Thus all binary sums of the products differ in the integers. At most $n$ products were selected, so every binary sum belongs to $[0,p)$ and the sums still differ modulo $p$. Multiplication by the inverse of $y$ to the left endpoint of the window puts all the chosen powers among $1,y,\ldots,y^{n-1}$. Condition on the remaining independent fair bits to obtain (1).

For fixed targets one can take $m\asymp n$. For $A\le Cn^2 f$, $f\ge1$, (1) gives $E_n\gg_{C,r_i} n/(f\min_i K_i)$. In particular it retains an extra logarithmic-width factor over the order of magnitude $n^2/A$ obtained by inserting a single fixed-target hit of comparable exponent into the existing bound. This comparison requires bounded slice multiplicity and a range of actual primes and marks realizing the hits. No such infinite family is asserted here. [Single rational return estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

A direct sufficient test for $K_i\le 1+1/c$ is $|a_js+a_kt|\ge cn$ for all nonzero $(s,t)\in[-m,m]^2\cap\mathbb Z^2$. The values counted in the window are then separated by at least $cn$. Equation (1) also allows moving targets and uses only integer counts and comparisons.

## Fixed targets exclude the critical scale

More generally fix multiplicatively independent positive rationals $r_1,\ldots,r_d$, where $d\ge 2$, and exclude their prime divisors and denominators. Define the modular relation lattice

$$
\Lambda_p=\{v\in\mathbb Z^d:\ r^v=\prod_i r_i^{v_i}=1\pmod p\}.
$$

Its first two Euclidean successive minima satisfy

$$
\lambda_1(\Lambda_p)\gg_r \log p,
\qquad \frac{\lambda_2(\Lambda_p)}{\log p}\longrightarrow\infty.       \tag{2}
$$

Indeed, for $v\ne0$ write $r^v=u/w$ in lowest positive terms. Independence gives $u\ne w$. If $v\in\Lambda_p$ then $p\mid u-w$ and $\log p\le h(r^v)\le\sum_i|v_i|h(r_i)$, where $h(u/w)=\log\max(u,w)$. For the second assertion, suppose infinitely many primes have independent $v,z\in\Lambda_p$ of lengths at most $C\log p$. Then $U=r^v$ and $V=r^z$ are multiplicatively independent members of one fixed group of rational $S$-units, with $\max(h(U),h(V))\le C_rC\log p$. Both reduce to one at $p$. This prime contributes at least $\log p$ to the logarithmic gcd of $U-1,V-1$. For every $\epsilon>0$ Corvaja and Zannier bound that gcd by $\epsilon\max(h(U),h(V))$ outside finitely many independent pairs. Each exceptional pair allows only finitely many primes. Taking $\epsilon<1/(C_r C)$ proves (2). The same gcd argument was used in the archive for the order of two generators. [Corvaja and Zannier, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7) [Earlier modular subgroup order argument](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md)

Now let $d\ge3$ and choose *any* signed exponents $a_i$ with $y^{a_i}=r_i\pmod p$. Write $a_0=a/\gcd(a_1,\ldots,a_d)$, for primes where $a\ne0$. The exact lattice $L=a^\perp\cap\mathbb Z^d$ is contained in $\Lambda_p$ and has rank $d-1$. Its Euclidean covolume is $\|a_0\|_2$. To see this, extend a basis for $L$ by an integer vector $z$ with $a_0\cdot z=1$. The resulting basis of $\mathbb Z^d$ has volume one and its last vector has distance $1/\|a_0\|_2$ from the hyperplane. Minkowski's second theorem in that hyperplane and (2) give

$$
\frac{\|a_0\|_2}{(\log p)^{d-1}}
\gg_d \frac{\lambda_1(\Lambda_p)}{\log p}
       \left(\frac{\lambda_2(\Lambda_p)}{\log p}\right)^{d-2}
\longrightarrow\infty .                                             \tag{3}
$$

Thus the fixed three-target configuration $A=O(n^2)$ occurs at only finitely many primes, independently of the slice multiplicities. The divergence here has no explicit rate. With fixed targets the finite estimate (1) can still be applied beyond the critical scale. Its factor $f$ then grows.

The numerical certificate in (1), divided by $n$, tends to zero along every prime sequence, even if the three integer targets move. To see this, any nonempty slice choice gives at most $m+1$ different valuations and $m+1$ bounds the ceiling in (1). A certificate of at least $cn$ bits therefore needs $m\gg_c n$. The product constraint makes all three targets bounded, so a subsequence has a fixed triple and $m\asymp n$. Since $K_i\ge1$, the certificate also gives $B\ll_c n^2$, hence $A\ll_c n^2$, contrary to (3). This conclusion concerns the explicit counting certificate. A particular window can outperform the lower bound obtained by averaging all windows.

### Rectangular boxes in one fixed group of rational units

Allow pairwise coprime integer targets $r_i>1$ to vary inside a fixed group of rational $S$-units, with $d\ge3$ fixed. Give the coordinates separate side lengths $m_i\ge1$ with $n\prod r_i^{m_i}<p$. The same counting proof works with $V=\prod_i(1+m_i)$, exponent range $W=\sum_i m_i|a_i|$, $B=1+\lfloor W/n\rfloor$, and the corresponding complementary slice multiplicities $K_i$. Even these asymmetric boxes cannot make $V/(B\min_iK_i)\gg n$ on an infinite sequence in this fixed group.

Indeed set $D=\operatorname{diag}(m_1,\ldots,m_d)$ and $L'=D^{-1}(a^\perp\cap\mathbb Z^d)$. An upper bound for its covolume follows from the normal vector transformation formula,
$$
\det L' = \frac{\|D a_0\|_2}{\prod_i m_i}\le \frac{W}{\prod_i m_i}.
$$
Equivalently, apply the ordinary volume change for $D^{-1}$ to an extended basis and divide by the height of its last vector. If $V/(B\min_i K_i)\gg n$, then $W\ll V\le2^d\prod_i m_i$, so $\det L'$ is bounded. Each nonzero $D^{-1}v\in L'$ satisfies
$$
\log p\le h(r^v)\le\|D^{-1}v\|_\infty\sum_i m_i\log r_i
                     \le\|D^{-1}v\|_\infty\log p .
$$
All its successive minima are therefore at least one. Since $d-1\ge2$, Minkowski's second theorem gives at least two independent vectors of bounded norm, providing independent $S$-units $r^v,r^z$ of heights $O(\log p)$ congruent to one at $p$. Proposition 2 again rules this out. This step permits the targets and their heights to vary. The set of permitted prime divisors stays fixed.

## An actually dense translated window lies in two dimensions

There is a stronger rank restriction on an individual window. Fix multiplicatively independent positive rationals $r_1,\ldots,r_d$ and constants $c,C>0$. For each prime $p$, multiplier $y$, and integer $H$, suppose at least $cn$ distinct stages $h\in[H,H+n)$ admit a representation $y^h=r^{u(h)}\pmod p$ with $u(h)\in\mathbb Z^d$ and $\|u(h)\|_\infty\le Cn$. Choose one such representation for each stage. For all sufficiently large primes the points $(u(h),h)$ lie in an affine plane of dimension at most two. The starting stage is unrestricted and no common vector of exact exponent representatives is required.

To prove this, take the real span $V$ of the differences between the points, write $k=\dim V$, and use the lattice
$$
\Delta=V\cap\{(u,h)\in\mathbb Z^{d+1}: r^u=y^h\pmod p\}.
$$
Its rank is $k$, and the differences lie in a ball of radius $C' n$. In particular its last successive minimum is at most $C'n$. Select $k$ independent difference vectors of lengths $O(n)$. Rounding coefficients in their real basis shows that every point of $V$ lies within $O_{C,d}(n)$ of an element of their integer span, hence of $\Delta$. A Voronoi cell of $\Delta$ is therefore contained in a ball of radius $O_{C,d}(n)$. Disjoint cell interiors for the $cn$ or more differences from one base point all fit in a ball of this radius after enlarging its constant. Comparing $k$-dimensional volumes gives $\det\Delta\ll_{c,C,d} n^{k-1}$.

The stage projection $\ell(u,h)=h$ has operator norm at most one on $V$ and the image of $\Delta$ is $q\mathbb Z$ for some $q\ge1$. The lattice $K=\Delta\cap\ker\ell$ has rank $k-1$ and
$$
\det\Delta=\det K\;q/\|\ell|_V\|\ \ge q\det K .
$$
Take a lattice basis of $K$, append a point projecting to $q$, and compute the volume by its last perpendicular height. For $k\ge3$, (2) and Minkowski's second theorem give $\det K\gg_d\lambda_1(\Lambda_p)\lambda_2(\Lambda_p)^{k-2}=\omega(n^{k-1})$. This contradicts the volume bound.

In rank one, a generator $(b,q)$ of $\Delta$ has bounded length, since $cn$ points on one translate are confined to a segment of length $O(n)$. If $b\ne0$ this gives a bounded positive power $y^q=r^b$ at a fixed-height rational different from one, and the single-return estimate gives $E_n\gg n$. If $b=0$, the multiplier has bounded order, outside the large-order regime of the finite-group question.

In rank two, $K$ is generated by $(w,0)$ with $\|w\|\asymp n$, and the above determinant identity implies $q=O(1)$. A basis for $\Delta$ is then $(w,0),(b,q)$. The representations in the window have the form $(u_0+ib+jw,h_0+iq)$ for integers $i,j$, with $r^w=1\pmod p$ and $y^q=r^b\pmod p$. Also $\|b-\operatorname{proj}_{\mathbb R w} b\|=O(1)$ by the area of this basis parallelogram. This gives a two-parameter description at every dense window. A general binary growth estimate for the rank-two case remains open.

One elementary check locates these windows relative to fixed algebraic lifts. Suppose $y$ is the reduction of a **fixed** nontorsion algebraic unit $\alpha$ at a degree-one prime above $p$. Then the entire translated window has $O_{\alpha,r,C,d}(1)$ such stages. Indeed, $\alpha,r_1,\ldots,r_d$ are multiplicatively independent, because a rational algebraic unit is $\pm1$. For any difference $(v,j)$ of distinct chosen points, $\beta=r^v\alpha^{-j}\ne1$ and $\beta\equiv1$ at that prime. Writing $D=[\mathbb Q(\alpha):\mathbb Q]$, the height of $\beta-1$ bounds its contribution at this prime, giving
$$
\log p\le D h(\beta-1)\le D\bigl(\log 2+\textstyle\sum_i |v_i|h(r_i)+|j|h(\alpha)\bigr).
$$
Partition the translated $(d+1)$-dimensional box into boxes of side $\eta n$ with $\eta>0$ sufficiently small depending on the fixed data. For sufficiently large $p$ two points in the same small box would violate this inequality. The number of boxes is bounded. The constant in this check can grow with the algebraic degree.

## What the exact kernel alone says about the slices

The lower bound $\lambda_1(L)\gg n$ and a covolume $\asymp n^2$ would make both successive minima of a rank-two $L$ comparable to $n$. This integer geometry alone allows unbounded multiplicities in all three coordinate slices. Take $t\to\infty$, $r=t^2$, $n=t^3$ and set

$$
M=
\begin{pmatrix}
 r-1&-r&0\\
 0&r-1&-r\\
 -(2r-3)&0&2r+1
\end{pmatrix},
\qquad e=(1,t,t^2)^T,\qquad a=M^{-1}e .
$$

Expanding the determinant gives $(r-1)^2(2r+1)-r^2(2r-3)=1$. The third column of $M^{-1}$ is $(r^2,r^2-r,(r-1)^2)^T$, and all entries of the inverse are $O(r^2)$. Consequently all $a_i\sim r^3=n^2$.

Every exact relation is $M^T h$ with $e\cdot h=0$ and $h\in\mathbb Z^3$. If all $|h_i|<t$, reducing modulo $t$ first gives $h_1=0$, then $h_2=h_3=0$. On the plane $e^\perp$, $M^T/r$ has its least singular value bounded below independently of large $t$. Indeed, those planes converge to $h_3=0$, while the kernel of the limiting matrix is spanned by $(2,2,1)^T$. Compactness of the unit sphere gives the stated lower bound. The two independent relations $h=(-t,1,0),(0,-t,1)$ also show that the two successive minima of the exact kernel are $\asymp rt=n$.

Each row of $M$ is supported on one pair of coordinates and has norm $O(r)$. Its dot product with $a$ belongs to $\{1,t,t^2\}$. For any fixed $\delta>0$, a translate of at least $c_\delta n/r$ consecutive multiples of each row lies in the corresponding two-dimensional box $[0,\lfloor\delta n\rfloor]^2$ and its images belong to one window of $n$ consecutive integers. Thus all three $K_i\gg_\delta t$. This example concerns integer exponents alone. Equation (3) explains why fixed independent rational targets cannot realize this critical-scale family at arbitrarily large primes.
