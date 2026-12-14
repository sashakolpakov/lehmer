# Identifying one prime-field multiplier by three equal subset sums

Let $p$ be prime and call $x\in\mathbb F_p^\times$ eligible when $\varphi(\mathrm{ord}_p x)>2\ln p$. For an $m$-bit word $I$ write $W_I(T)=\sum_{i\in I}T^i$, with positions numbered from zero. Group the words by their values $W_I(x)$. A largest group has at least $2^m/p$ words.

**Open problem.** Does some fixed $C>0$ guarantee the following at $m=\lceil C\ln p\rceil$ for every sufficiently large prime and every eligible $x$? Find three distinct members $I,J,K$ of a largest group for which $x$ is the **only eligible** $y\in\mathbb F_p^\times$ satisfying
```math
                           W_I(y)=W_J(y)=W_K(y).
```
This uses one prime and one triple. The existence of $C$ is equivalent to uniform positive exponential growth of the binary power sums. One can require any two distinct members of any largest group to be the first two of the triple. Unconditionally for every fixed $0<\epsilon<1$, this stronger conclusion holds at every sufficiently large prime with
```math
    m=\left\lceil B_\epsilon\ln p\,
       \frac{(\ln\ln p)^3}{(\ln\ln\ln p)^2}\right\rceil.                  \tag{1}
```
Here $B_\epsilon$ is an absolute constant depending only on $\epsilon$. For each prescribed pair the fraction of third members which repeat a word or allow another eligible multiplier is at most $p^{-1+\epsilon}$. Under a uniform measure gap the same probability bound holds at $m=\lceil C_\epsilon\ln p\rceil$. [The integer-label triple problem](common-roots-of-equal-subset-sums-of-increasing-integers.md) · [Preservation of the full collision partition](../../research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md)

## Concentration at two prescribed points

Fix distinct eligible $x,y$. For a fair independent binary word, let $Q_m(x,y)$ be the largest point mass of $(W_I(x),W_I(y))$ in $\mathbb F_p^2$. We show that $Q_m(x,y)\le p^{-2+\epsilon/2}$ at the widths above, uniformly over the pair.

For each prefix $t$ let $L_t\subseteq\mathbb Z^t$ be the kernel of simultaneous evaluation at $x,y$ modulo $p$. At $t\ge2$ its index is $p^2$ by Vandermonde. Take the low subspace in the stable filtration of this coefficient lattice through slope one. The following dichotomy is the two-point instance of the joint diameter argument. Given $b>8\ln p$ at sufficiently large $p$, either the low subspace is full at some $t\le b$, or a monic irreducible nontorsion unit polynomial of degree $d\le2\ln p$ has logarithmic measure less than $2\ln p/b$ and vanishes at $x$ or $y$ modulo $p$.

Here are the parameters of the dichotomy. In the second alternative the low subspace codimensions are at most $2\ln p$ by the index bound. The last equal consecutive codimensions give a polynomial $P$ of degree at most their common value $q$ and a cofactor space of length at least $b-2q$. If $P$ is nonzero at $s$ of the two marks, the index on that cofactor lattice is $p^s$. Comparing its determinant with the high slopes gives
```math
                   (2-s)\ln p>(b-2q)\ln M(P)+q .
```
Thus $s<2$ and $\ln M(P)<2\ln p/b$. A marked irreducible factor has this same upper bound and degree at most $2\ln p$. Eligibility excludes cyclotomic factors at either mark, including reduction at primes dividing their conductor, where the root order can only decrease. The small measure and nonzero mark force its extreme coefficients to be units. These arguments use only $b>8\ln p$ and the stated order condition, also when $b/\ln p$ grows. [Joint stable filtration, padding and determinant proof](../../research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Scalar filtration and stable dual lattice](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

Under a positive uniform logarithmic measure gap take $b=\lceil A\ln p\rceil$ with $A>8$ and $2/A$ below the gap. Unconditionally take $A=A_0(\ln\ln p/\ln\ln\ln p)^3$ with $A_0$ a sufficiently large absolute constant. The degree-dependent height bound excludes the second alternative at that width, using $d\le2\ln p$ and the fixed positive lower bounds at small degrees. In both cases the scaled dual lattice $`eL_t^*`$ at a full prefix is weakly stable, meaning that every positive-rank sublattice has covolume at least one. Such a prefix has $t\ge2$, since $L_1=p\mathbb Z$. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

At a frequency $(u,v)\in\mathbb F_p^2$ let $z(u,v)$ be the vector of centered representatives of $(ux^i+vy^i)/p$ modulo one for $0\le i<t$, using integer lifts. These vectors are distinct and lie in $`L_t^*`$. Each fair bit contributes Fourier modulus $|\cos(\pi z_i)|\le\exp(-2z_i^2)$. On $j$ consecutive blocks of length $t$, block shifts permute the frequencies by invertible diagonal maps. Hölder and Fourier inversion therefore give
```math
      p^2 Q_{jt}(x,y)
         \le \sum_{u,v}\exp(-2j\|z(u,v)\|_2^2)
         \le \left(1-\exp[-j/(\pi e^3)]\right)^{-t}.                  \tag{2}
```
For the last inequality, sum over the scaled lattice with Gaussian parameter squared $\pi e^2/(2j)$ and apply the weakly stable Gaussian mass bound. Appending independent bits can only decrease the peak. [Gaussian mass bound, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) · [Scalar block calculation](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#mixing-with-one-use-of-each-consecutive-position)

Choose $j$ large enough that $\exp[-j/(\pi e^3)]\le \epsilon\ln p/(4b)$. Then the logarithm of the right side in (2) is at most $(\epsilon/2)\ln p$. It suffices to take $m\ge jb$. For fixed $A$ this costs a fixed number of blocks. For the unconditional $A$ it costs $O_\epsilon(\ln\ln\ln p)$ blocks, giving (1).

## A third word and the obstruction at short widths

Fix any largest group at $x$ and any two distinct members $I,J$. At most $m-1$ elements $y$ satisfy $W_I(y)=W_J(y)$, since the nonzero difference polynomial stays nonzero modulo $p$. For each eligible such $y\ne x$, the fraction of words $K$ in the group that still agree at $y$ is at most $pQ_m(x,y)$. This follows by dividing the unconditional bound on the prescribed ordered pair of values by the mass of the group, which is at least $1/p$. Thus the fraction failing is bounded by
```math
                      2p\,2^{-m}+(m-1)p^{-1+\epsilon/2}\le p^{-1+\epsilon}
```
for all sufficiently large primes at the stated widths. In particular there are always both a pair and a completing third word.

The argument permits a prescribed collection of at least $2^m p^{-o(1)}$ words before forming the groups. Its largest group has mass at least $p^{-1-o(1)}$ in the full cube, and the bound follows after using a smaller fixed $\epsilon$ in (2). For instance, take $4\mid m$ and use only subsets of size $m/2$ whose indices sum to $m(m-1)/4$. The joint central layer costs only $O(\ln m)$ in log size. Thus all three words in the identification test can have both the same cardinality and the same index sum. [Density of the exact central layer](testing-the-weighted-cap-on-one-exact-central-layer.md#size-of-the-exact-layer)

For a finite example take $p=61$, $x=17$, $m=9$. The group at residue $14$ is a largest one, of size $11$, by enumerating the $512$ words. The subsets with binary masks $23,103,132$ lie in this group and identify $17$ even among all nonzero multipliers. The first difference is $T^4(1-T-T^2)$, whose nonzero roots are $17,43$ in this field. The other difference is $1+T+T^4-T^7$, which takes the values $0,37$ there respectively.

For the converse suppose $C>0$ and take a nontorsion unit $\gamma$ with $H=\ln M(\gamma)<1/C$. On a positive proportion of primes in each sufficiently large dyadic interval its fixed minimal polynomial splits completely, with at least two distinct roots. All these roots have order greater than $p^{1/3}$ after removing a relative-density-zero set. Indeed primes with a bad root divide some nonzero norm $N(\gamma^i-1)$ for $i\le(2X)^{1/3}$, and their product has logarithm $O_\gamma(X^{2/3})$. These roots are eligible. At $m=\lceil C\ln p\rceil$, any nonzero signed difference at $\gamma$ has absolute norm at most $m^{\deg\gamma}\exp((m-1)H)<p$. Every equality at one reduced root therefore holds at every other reduced root, in every fiber. This proves that each such $C$ fails the identification problem, even if one can choose all three words freely and choose any fiber. In particular every $C<1/\ln(1.176280818\ldots)$ fails, interpreting the decimal as the degree-ten Salem number. [Splitting and transfer for a fixed source](../../research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#why-small-units-produce-arbitrarily-large-classes)

## Detecting a common root in prime fields of bounded size

There is a separate finite scalar criterion for the integer-label triple. Take two nonzero ternary polynomials $R,S$ of degree below $m$. For every sufficiently large $m$ their gcd over $\mathbb Q$ has a nonzero root outside the roots of unity if and only if they have a common scalar root $x$ in some $\mathbb F_p$ with
```math
                         m^m\lt p\le m^{3000m},\qquad \mathrm{ord}_p(x)>p^{1/3}.  \tag{3}
```
The constants here give a uniform finite range for any pair of words.

To see why a scalar root certifies a common factor, consider the Sylvester matrix of $R,S$. A nonzero maximal-rank minor has absolute value at most $m^m$ by Hadamard, since the matrix has fewer than $2m$ columns and each row has Euclidean norm at most $\sqrt m$. Thus its rank and hence the gcd degree are unchanged at $p>m^m$. The leading coefficients are units; consequently the reduced monic rational gcd is exactly the modular gcd. A monomial has no nonzero root, and the scalar root of a cyclotomic polynomial of degree below $m$ has order at most $2m^2$ by $\varphi(n)\ge\sqrt{n/2}$. These possibilities are excluded in (3).

In the reverse direction take a shared irreducible nontorsion unit factor $f$, $K=\mathbb Q(\alpha)$ for one of its roots, and $d=\deg f$. Then $M(f)\le\sqrt m$ and the field discriminant satisfies $D_K\le d^d M(f)^{2(d-1)}\le m^{2m}$. The inequality follows by bounding the Vandermonde determinant of the conjugates by the product of its row norms. Put $X=m^{3000m}$. Thorner and Zaman's degree-one prime ideal count at trivial modulus and trivial class quotient applies at $X$. Its threshold is at most $D_K^{694}+D_K^{232}d^{290d}+(D_Kd^d)^{1/1000}$. It gives at least a constant times $X/((D_Kd^d)^5\ln X)$ degree-one primes of $K$ up to $X$ when $D_Kd^d$ is large. The remaining fields belong to a fixed finite set, where the prime ideal theorem gives the same required lower bound up to an absolute constant. Dividing by $d$ shows that there are at least $X^{0.99}$ distinct rational primes for all sufficiently large $m$. Each supplies a scalar reduction of $\alpha$. The primes below $m^m$ contribute at most $m^m$. Those at which some reduction has order at most $X^{1/3}$ divide the product of the nonzero integers $N(\alpha^i-1)$ for $i\le X^{1/3}$. Its logarithm is $O(dX^{1/3}+X^{2/3}\ln m)$, by $|N(\alpha^i-1)|\le 2^d M(f)^i$. The two deletions together cost $o(X^{0.99})$ primes. Any remaining prime gives (3). [Thorner and Zaman, Theorem 3.1](https://arxiv.org/pdf/1604.01750#page=12)
