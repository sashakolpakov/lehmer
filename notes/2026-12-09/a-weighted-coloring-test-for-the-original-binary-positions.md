# A weighted coloring test for the original binary positions

For \(J\subseteq[0,n)\) call \(J\) admissible if its binary subset sums at \(x\) are all different. The fractional chromatic number \(\chi_n^*(x)\) is the minimum total weight of admissible sets covering each position with weight at least one. Equivalently, \(1/\chi_n^*(x)\) is the least, over all probability weights on the positions, of the maximum weight carried by one admissible set. This is finite-dimensional linear programming duality.

**A uniform bound on this fractional number is equivalent to the original exponential support bound.** Write \(r\) for the maximum size of an admissible set and \(Y_n\) for the full binary support. At each nonzero multiplier in any field,
\[
   \frac nr\le\chi_n^*(x)\le\frac{2n-1}{r},\qquad
   2^r\le Y_n\le\sum_{i=0}^r {n\choose i}.                              \tag{1}
\]
The upper covering bound uses the \(2n-1\) translates of a maximum set that can meet the interval. Clip each translate to the interval and give it weight \(1/r\); each position occurs \(r\) times, and multiplication by a power of \(x\ne0\) preserves admissibility. Summing the cover over all positions gives the lower bound. For the support upper bound take the lexicographically first word representing each sum. Every restriction of such a word is the first representative of its partial sum on those positions. Thus a shattered set of positions is admissible, and Sauer–Shelah bounds the number of representatives. [Support and dissociation](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

In particular \(Y_n\ge\exp(cn)\) forces \(r/n\ge\delta(c)>0\) by the binomial entropy bound, so (1) gives a uniform fractional cover. Conversely \(\chi_n^*\le K\) gives \(Y_n\ge2^{n/K}\). The familiar unconstrained maximum over admissible sets therefore has a weighted formulation in which the requested positive fraction must hold **for every choice of weights on the original sites**. Ordinary colorings give upper bounds on the fractional number. A bounded rounding loss is unnecessary for the finite-group conjecture.

At a fixed nonzero algebraic source set \(b=\lim_{m\to\infty}r_m/m\), which exists by subadditivity. Then \(\chi_n^*\to1/b\) with the usual convention at zero. Indeed a maximal set from width \(m\) supplies a fractional cover of width \(n\) at cost at most \((m+n-1)/r_m\) by the same clipped translations. First take \(m\to\infty\) for the upper bound, and then \(n\to\infty\) in \(n/r_n\) for the lower bound. The periodic approximation theorem gives a second description of \(b\) through periodic admissible masks. [Periodic approximation](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

## An exact test for a whole family of signed relations

Take \(d\ge2\) and the real root \(1<\beta<2\) of \(\beta^d=1+\beta+\cdots+\beta^{d-1}\). At every \(n\ge1\),
\[
         r_n(\beta)=n-\left\lfloor\frac{n-1}{d}\right\rfloor ,
         \qquad \lim_n\chi_n^*(\beta)=\frac d{d-1}.                     \tag{2}
\]
For instance at the golden ratio only \(1/2+O(1/n)\) of the sites can be kept injective, while the full support grows at rate \(\ln\beta\), strictly larger than \((\ln2)/2\). Thus even the optimal injective mask can lose a fixed proportion of the full logarithmic support.

Read a mask from the highest power downward, as a string of zeroes and ones. It is admissible precisely when it contains no contiguous pattern
\[
                     1(1^{d-1}0)^t1^d,\qquad t\ge0.                    \tag{3}
\]
Here exponents in the pattern mean repetitions of digits. To prove this, put \(u=\beta^{-1}\) so that \(u+\cdots+u^d=1\). The infinite mask \((1^{d-1}0)^\infty\) after a chosen leading position has normalized sum one, since \(\sum_{i=1}^{d-1}u^i=1-u^d\). At any of its zero positions the entire remaining reference tail sums to the weight of that one position. Hence (3) supplies an equality between a single power and a sum of distinct lower powers.

Conversely compare the digits below any occupied position with that infinite reference, padding by zeroes. If their first discrepancy inserts a one, the leading position begins (3). If it removes a one at distance \(s\), every possible later insertion on a reference zero has total weight strictly less than \(u^s\,u/(1-u^d)\) for a finite mask, and \(u/(1-u^d)\le1\). The finite lower sum is strictly smaller than the leading power. Thus when (3) is absent every occupied power exceeds the sum of all preceding occupied powers in increasing exponent order, which proves injectivity.

An admissible mask has runs of ones of length at most \(d\). Between two runs of length \(d\) there must be a run of length at most \(d-2\), counting empty runs between consecutive zeroes. Otherwise two long runs with only runs of length \(d-1\) in between give (3). For \(s\) occupied sites and \(z=n-s\) zeroes there are \(z+1\) runs including endpoint runs. Their total length exceeds \((d-1)(z+1)\) by at most one. This gives \(s\le\lfloor (d-1)n/d\rfloor+1\). Equality is attained by taking, in descending order, the first \(n\) digits of \(1^d(0\,1^{d-1})^\infty\). This proves (2).

Each of these multinacci numbers is a Pisot unit. For fixed \(d\) the norm criterion applies at \(n=\lceil\log_2p\rceil\) at every sufficiently large prime admitting a reduction. It transfers the entire list (3) of forbidden patterns, the exact finite maximum (2), and the limiting fractional coloring to those prime-field words. [Multinacci Pisot units](https://files.sciengine.com/pdfs/2267-3059/0E7C230C462C4022AC3407D01B38E8E6.pdf) · [Norm criterion and full support](how-many-colors-make-each-binary-subset-sum-unique.md)
