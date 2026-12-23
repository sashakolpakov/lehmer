# Neutral projections of sparse binary sums at finite width

A cluster of roots of a relation polynomial can have arbitrarily small angular spacings. We recover a positive fraction of the dimensions of the cluster by interpolation at a shifted Fourier grid. This gives a finite bound for the fraction of distinct readings with a sparse representation. The bound uses the ordinary doubling cost and a root count obtained from the same finite input.

When the doubling cost per counted root is bounded, any positive limiting fraction at small budget comes from a finite list of algebraic units. In this range the associated Abel series has all derivatives finite at one. We identify exactly what a radius of convergence of one for some such bound would mean.

## The finite bound

Let $n\ge8$ and take a list $`v_0,\ldots,v_{n-1}`$ in an abelian group. Use the sets and log doubling cost

~~~math
 A=\sum_{j\lt n}\{0,v_j\},\qquad
 D(u)=\left\{\sum_{j\in I}v_j:I\subseteq\{0,\ldots,n-1\},
                                      \ |I|\le un\right\},\qquad
 \kappa=\ln\frac{|A+A|}{|A|}.
~~~

Take all nonzero polynomials

~~~math
      \sum_{j\lt n}a_j X^j,\qquad a_j\in\{-2,-1,0,1,2\},\qquad
                                    \sum_{j\lt n}a_j v_j=0 .
~~~

Let $b$ be the number of **distinct common complex roots** in the annulus

~~~math
                    |\ln|z||\le\frac{1}{200n}.
~~~

Equivalently use the roots of the polynomial gcd. If the list of polynomials is empty take $b=n$, using the $n$-th roots of unity. In the prime cycle $`v_j=x^j\bmod p`$ this test uses only equalities of sums with digits $0,1,2$.

**Theorem.** For $b>0$ there is an integer $b/1600\le r\le b$ independent of $u$ such that for all $`0<u<1/2`$, with $h(u)=-u\ln u-(1-u)\ln(1-u)$ and an absolute constant $C$,

~~~math
 \boxed{\displaystyle
    \frac{|D(u)|}{|A|}\le
        \min\left\{\exp(n h(u)-b\ln2),
           \ e^\kappa\left[C\left(\sqrt u+\sqrt{b/n}\right)\right]^r
             \right\}.}                                             \tag{1}
~~~

In particular for every fixed $L>0$ there is $`u_0(L)>0`$ such that

~~~math
        \kappa\le Lb,\quad 0\lt u\le u_0(L)
                \quad\Longrightarrow\quad
          \frac{|D(u)|}{|A|}\le e^{-b/4}.                            \tag{2}
~~~

For the first bound in (1), the first $b$ sites have distinct subset sums since a nonzero difference there has degree below $b$. Use the binomial entropy bound for the numerator. This already gives (2) when $b/n\ge 2h(u)/\ln2$. For smaller $b/n$ the bracket in (1) tends uniformly to zero as $u\downarrow0$, so the second bound gives (2).

## A Fourier projection without a spacing assumption

Let $V\subseteq\mathbb C^n$ be the span of the rows $(1,z,\ldots,z^{n-1})$ at the $b$ roots. It has dimension $b$ by Vandermonde, and is the complexification of a real subspace by conjugation symmetry. Let $\Pi$ be its orthogonal projection and $I$ the middle interval left after removing $\lfloor n/4\rfloor$ sites at each end. We show

~~~math
        \sum_{j\in I}\|\Pi e_j\|^2\ge b/800,\qquad
                      \|\Pi e_j\|^2\le 8b/n\quad(j\in I).            \tag{3}
~~~

For the upper bound use the [shift argument for middle sites](../2026-12-21/keeping-both-ends-in-the-fourier-rounding-estimate.md#two-gaps-and-four-retained-pieces). On an interval of length $\lfloor n/4\rfloor$ the restricted space in local coordinates is independent of the start because all $z$ are nonzero. Its projection has trace at most $b$. Place $j$ at a local site of smallest diagonal entry. The squared value there of any row in $V$ of norm one is at most $b/\lfloor n/4\rfloor$ by restriction, proving the bound.

For the lower bound write the nodes as $z=e^{2\pi\mathrm i \xi}$, with real parts of $\xi$ taken modulo one and $`|\mathop{\mathrm{Im}}\xi|\le1/(400\pi n)`$. Put $\delta=1/200$. Call $y$ in the real circle good if for some $1\le s\le b$ at least $s$ nodes have real parts within circular distance $\delta s/n$ of $y$, counting the nodes individually even when the real parts coincide.

The good set has length at least $\delta b/n$. If it is the whole circle this is immediate. Otherwise it is a finite union of closed arcs. In a component containing $s>0$ real parts the length is at least $\delta s/n$. Indeed if it were shorter, extend an arc from its first real part forwards by $\delta s/n$. Every point of this arc would be good using all $s$ nodes, contradicting the length of the component. Sum over components, since every real part is good.

By averaging the shift of a grid of mesh $1/n$, some such grid contains at least $\delta b$ good points. Its vectors
$`g_y=n^{-1/2}(e^{2\pi\mathrm i j y})_{0\le j<n}`$ are orthonormal. At each good $y$ interpolate the vector-valued exponential at the $s$ nearby complex frequencies, choosing lifts near $y$. The interpolant evaluated at $y$ belongs to $V$. The error satisfies

~~~math
 \begin{aligned}
        \|(1-\Pi)g_y\|
          &\le \frac{e^{1/200}(2\pi n)^s}{s!}
                         \left(\frac{\delta s+1/(400\pi)}{n}\right)^s
          \\ &\le e^{1/200}\big(\mathrm e(2\pi\delta+1/200)\big)^s
             <1/8 .
 \end{aligned}
~~~

Indeed the error is the product of the $s$ differences times the divided difference at the nodes and $y$. The latter is the integral of the $s$-th derivative over convex combinations of the $s+1$ arguments, with simplex volume $1/s!$. This follows inductively from the divided difference recurrence by integrating along the segment between the first and last arguments while holding the other barycentric coefficients fixed. The derivative norm on that simplex is at most $e^{1/200}(2\pi n)^s$. If $y$ is itself a node the error is zero.

Since $`\|g_y|_I\|\ge1/\sqrt2`$, each good grid point gives $`\|(\Pi g_y)|_I\|\ge1/2`$. Summing squares over the full grid gives the trace on the left of (3), proving the lower bound.

Take a real orthonormal row basis for $V$ over the reals and diagonalize its Gram matrix after restriction to $I$. The eigenvalues are in $[0,1]$ and their sum is at least $b/800$. At least $b/1600$ eigenvalues are at least $1/1600$. Denote the corresponding rows on the full interval by the matrix $Q$, of size $r$ by $n$. Then

~~~math
           QQ^{\mathsf T}=1_r,\qquad Q_I Q_I^{\mathsf T}
                  \succeq 1_r/1600,\qquad
                 \|Q e_j\|\le\sqrt{8b/n}\quad(j\in I).              \tag{4}
~~~

Here $`1_r`$ denotes the identity matrix and $`Q_I`$ keeps the indicated columns.

## Expansion of the sparse readings

Assign to every ternary reading with digit vector $a$ the point $\pi(a)=Qa/\sqrt n$. This is well defined on $A+A$ by the choice of the common roots. For binary readings $a,a'$ it satisfies $\pi(a+a')=\pi(a)+\pi(a')$, identifying each digit vector with its reading in this identity. We need no homomorphism from the ambient finite group to real space.

Write $\mathbb B$ for the Euclidean unit ball in $\mathbb R^r$. We have $`\pi D(u)\subseteq\sqrt u\,\mathbb B`$ by the operator norm in (4). Set

~~~math
         Z=n^{-1/2}Q_I[0,1]^I,\qquad
         \tau=(|Z|/|\mathbb B|)^{1/r},\qquad
         \rho=\tfrac12\sqrt{r/n}.
~~~

Then $\tau$ is bounded below by an absolute positive constant. Indeed the squared maximal minors of $`n^{-1/2}Q_I`$ sum to at least $(1600n)^{-r}$ by Cauchy–Binet. Each absolute minor is at most $(\sqrt{8b}/n)^r$ by Hadamard. Their sum is the [zonotope volume](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#statements), giving $`|Z|\ge(1600\sqrt{8b})^{-r}`$. Use $`|\mathbb B|^{1/r}\le\sqrt{2\pi\mathrm e/r}`$ and $r\ge b/1600$. Also $Z\subseteq\pi A+\rho\mathbb B$. Round each input coefficient independently to a bit with the same mean. The expected squared error is at most $`\sum_{j\in I}\|Qe_j\|^2/(4n)\le\rho^2`$.

For clarity, apply the [projected growth argument (4)](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#growth-from-a-projected-net) to $D(u)+A$. At a point $x$ count the elements of $D(u)$ whose images are within $\sqrt u$ of $x$. At $x+y$ for any $y\in Z$ the count for $D(u)+A$ within $\sqrt u+\rho$ is at least as large, by adding one reading approximating $y$. Every positive superlevel set of the first count lies in $`2\sqrt u\,\mathbb B`$, and its sum with $Z$ lies in the corresponding second superlevel set. Brunn–Minkowski gives growth by at least $(1+\tau/(2\sqrt u))^r$. Integrating both counts yields

~~~math
       |A+A|(\sqrt u+\rho)^r\ge
          |D(u)|(\sqrt u)^r(1+\tau/(2\sqrt u))^r .
~~~

This proves (1). Neither (1) nor (2) uses a fixed algebraic unit.

## Which powers can contribute to the Abel limit?

Use the [prime-cycle test and its Abel averages](how-few-powers-can-reach-a-positive-fraction-of-the-distinct-sums.md#the-abel-average-and-a-converse-from-successive-moments). Thus $p$ is an $n$-bit prime and $`v_j=x^j`$ in $`\mathbb F_p`$, with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. In every maximum impose the further finite condition $\kappa\le Lb$ for a fixed $L>0$. Let $`W_{n,L}(u)`$ be the prime average of the maximum of
$`|D(u)\cap(c-D(u))|/|A|`$, where $`c=\sum_{j<n}v_j`$. An empty maximum is zero. Write $`W_L(u)`$ for its upper Abel limit. For $k\ge0$ let $`M_{k,L}`$ be the corresponding upper Abel limit of the prime average of the maximum of

~~~math
              \frac1{|A|}\sum_{a\in A}(1+\ell(a))^{-k},\qquad
       \ell(a)=\min\{u\in[0,1]:a\in D(u)\cap(c-D(u))\}.
~~~

For this maximum use $2^{-k}$ if empty. In both cases the upper Abel limit of coefficients $`a_n`$ means $`\limsup_{r\uparrow1}(1-r)\sum_{n\ge2}r^{n-2}a_n`$. Put $`\mathcal F_L(z)=\sum_{k\ge0}M_{k,L}z^k`$.

**Corollary.** For each fixed $L$, at every sufficiently small fixed $u>0$, any inputs with $`|D(u)|/|A|\ge\epsilon>0`$ and $\kappa\le Lb$ come at all sufficiently large widths from a finite list of nontorsion algebraic units. The list may depend on $L,u,\epsilon$. Moreover, for some $`c_0>0`$ and all sufficiently large $k$,

~~~math
        \boxed{M_{k,L}\le
              \exp\left(-c_0 k\frac{(\ln\ln k)^2}{(\ln k)^3}\right).}   \tag{5}
~~~

Thus the series and every derivative converge absolutely on $`|z|\le1`$. For its radius there is the following equivalence.

* For some finite $L>0$ the radius of $`\mathcal F_L`$ equals one.
* There is a sequence of nontorsion algebraic units with log Mahler measure tending to zero and with a fraction of conjugates on the unit circle bounded below by a positive constant.

The condition on $L$ is important. Large log doubling compared with the number of roots in the annulus is outside this argument.

### From positive mass to a finite list

Decrease $`u_0(L)`$ so $`h(u_0)<1/400`$. Fix $`0<u\le u_0`$ and a lower bound $\epsilon>0$ for the fraction of sparse readings. If $b=0$ the restriction forces $A+A=A$, hence $`A=\mathbb F_p`$ since it contains $0,1$. The entropy bound excludes this eventually. Otherwise (2) gives $b\le4\ln(1/\epsilon)$, so $\kappa$ is bounded, and $`\ln |A|\le nh(u)+\ln(1/\epsilon)`$. The [finite list argument](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts) now gives a nontorsion unit $\theta$ reducing to $x$, with bounded degree $d$ and $`H=\ln M(\theta)\le(\ln|A|)/n\le1/400`$. The entire binary and ternary partitions transfer by the norm bound $`nH+d\ln(2n)<\ln p`$ on differences. On this finite list we may restrict to $H\le h(u)$ by taking $n$ sufficiently large.

For each remaining unit the [integral binary relation theorem](../2026-12-21/the-integral-lattice-of-binary-differences-at-a-fixed-unit.md) implies that the common roots used to compute $b$ are eventually exactly the neutral conjugates. Indeed every ternary relation vanishes at $\theta$, and the binary relations alone generate all fitting multiples of its minimal polynomial. Every nonneutral root eventually leaves the annulus.

The limiting log doubling of this fixed unit lies between $d\ln2$ and $7d$. To verify the constants here, let $`K,K_2`$ be the visible neutral bodies for binary and ternary digits and $J$ the limiting convex hull of all normalized binary neutral readings. Write $`E_-,E_+`$ for the two binary endpoint attractors. By the [volume theorem](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) the limiting doubling ratio is

~~~math
             \frac{|K_2|}{|K|}
                  \prod_{\pm}\frac{|E_\pm+E_\pm|}{|E_\pm|}.
~~~

Only $b>0$ occurs here. We have $`2K\subseteq K_2\subseteq 2J`$. Doubling a visible word also doubles its contracting cylinder inside the ternary one, and the upper inclusion follows from convex hulls. The lower bound now follows from Brunn–Minkowski. For the upper bound each $`E_\pm`$ contains a translate of $1/500$ of its convex hull by [triangular rounding (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md). The [neutral filling estimate (2)](../2026-12-20/filling-the-embedding-body-with-a-neutral-conjugate.md#when-a-power-identifies-conjugates) gives $`|J|/|K|\le e^{3b/2}`$. Indeed the effective dyadic stride there can be taken equal to two since $2H\le1/200$, and the endpoint factors cancel by the volume theorem. Thus the log doubling is at most $`(d-b)\ln1000+b(\ln2+3/2)<7d`$.

Consequently every unit occurring along arbitrarily large eligible widths on the finite list satisfies

~~~math
                 d\ln 2\le Lb,\qquad H\le h(u).                      \tag{6}
~~~

In particular if $`L<\ln2`$ there can be no positive limiting fraction for this range of $u$.

### Bounding the Abel moments

The [degree bound (1)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and the nonzero integral discriminant imply for small $H$ that $\ln d\gg H^{-1/3}\ln(1/H)$. By (6), for all sufficiently small $u$,

~~~math
        b\ge\exp\left(c_1 u^{-1/3}\big(\ln(1/u)\big)^{2/3}\right)
~~~

with an absolute $`c_1>0`$, taking $u$ sufficiently small in terms of $L$. Applying (2) once more gives

~~~math
       W_L(u)\le
         \exp\left(-\tfrac14\exp\left(c_1 u^{-1/3}
                                      \big(\ln(1/u)\big)^{2/3}\right)\right).
                                                                         \tag{7}
~~~

Indeed the same upper bound holds for the ordinary limsup over individual inputs. If it failed, along a subsequence the sparse fraction would exceed the displayed positive bound and the finite-list argument would apply with that bound as $\epsilon$.

Now $`M_{k,L}\le W_L(u)+(1+u)^{-k}`$. Take $u=\alpha(\ln\ln k)^2/(\ln k)^3$ with $\alpha>0$ a sufficiently small absolute constant so the inner exponential in (7) is at least $k^2$. This proves (5). Notice that $u$ is fixed while taking each Abel limit in the width.

### The radius criterion

As in the [successive moment comparison](how-few-powers-can-reach-a-positive-fraction-of-the-distinct-sums.md#the-abel-average-and-a-converse-from-successive-moments), the radius is one exactly when $`W_L(u)>0`$ for every small $u>0$. Indeed $`(1+u)^{-k}W_L(u)\le M_{k,L}\le W_L(u)+(1+u)^{-k}`$. If the radius is one, take inputs of positive limiting fraction for each such $u$ and use (6). This gives units with $H\to0$ and $b/d\ge(\ln2)/L$.

Conversely let $b/d\ge\delta>0$ along units with $H\to0$, now writing $b$ for the number of neutral conjugates. Fix $L>7/\delta$. For each small $u>0$ choose one unit on the sequence with $H\le1/400$ and $`H<u\ln(49/48)`$. By [the transition bound (5) and prime test](how-few-powers-can-reach-a-positive-fraction-of-the-distinct-sums.md#bounds-for-the-transition), the intersection has a limiting fraction strictly above zero at this unit, and that fraction transfers to eligible inputs at a positive proportion of the primes at every sufficiently large width. The ternary partition transfers too, so eventually the computed root count is $b$ and the log doubling is below $`7d<Lb`$. Hence $`W_L(u)>0`$ as required. This proves the equivalence without deciding whether either condition holds.
