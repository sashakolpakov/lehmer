# Hyperplane concentration and short progressions at moving unit degrees

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$, let $d=\deg P$, and let $0<H=\log M(P)\le1$. All logarithms are natural. On $m$ fair independent bits let $X_m=\sum_{i<m}e_i\alpha^i$. There is an absolute $c>0$ such that every nonzero rational linear form $\ell$ on $\mathbb Q(\alpha)$ satisfies
~~~math
 \sup_z\Pr(\ell(X_m)=z)\ \le\ 2\exp\!\left(-c\frac{(m-d+1)H}{d}\right)
 \qquad(m\ge d).                                                       \tag{1}
~~~
The constants are independent of the form, source and degree.

This gives an interval and progression test at the original prime. Put $n=\lceil\log_2p\rceil$, suppose $P(x)=0\bmod p$ and $\operatorname{ord}_p(x)\ge n$, and form $Z=\sum_{i<n}e_ix^i$. Let a polynomial of fixed degree $D\ge1$ map $Z$ into a translated progression $B$ of fixed rank $r$, with probability $\eta$. Write $V$ for the product of the side lengths of its parameter box. Along any such sequence with
~~~math
       d\log(2n)=o(n),\qquad d\log(2/\eta)=o(nH),                     \tag{2}
~~~
one nonzero scalar puts **all** bounded-digit words in $1,x,\ldots,x^{D(n-1)}$ in an enlargement of $B-B$ along its original generators of parameter volume $p^{o(1)}V$. Digit bounds of $p^{o(1)}$ are allowed. This also holds for every value of the complete monomial image $Z^D$. If $V\le p^{1-\delta}$ with fixed $\delta>0$, the original multiplier then comes from a fixed finite list depending only on $r,\delta$, and its first $n$ powers have at least $\exp(c_{r,\delta}n)$ distinct subset sums.

## A degree-uniform bound on the mass of a rational hyperplane

Multiplying $\ell$ by a suitable integer, write $b_i=\ell(\alpha^i)\in\mathbb Z$ for $i<m$. A linear atom of mass $\rho$ implies
~~~math
     \int_0^1\prod_{i<m}|\cos(\pi t b_i)|\,dt\ge\rho.
~~~
There is a symmetric subset $E$ of the circle of measure at least $\rho/2$ on which $\sum_{i<m}\|t b_i\|^2\le C\log(2/\rho)$. Indeed take the region where the product is at least $\rho/2$ and use $|\cos(\pi u)|\le e^{-2\|u\|^2}$. Here $\|u\|$ denotes distance to an integer.

Take $d$ independent uniform points $t_j$ of $E$, indexed from zero. The signed centered representative of $t_j b_{i+j}$ has mean zero by symmetry. Half-integer ties have measure zero for a nonzero coefficient. Consequently, for $k=m-d+1$,
~~~math
 \sum_{i<k}\mathbb E\left\|\sum_{j<d}t_j b_{i+j}\right\|^2
     \le \sum_{i<k}\sum_{j<d}\mathbb E\|t_j b_{i+j}\|^2
     \le C d\log(2/\rho).
~~~
For one lazy digit taking $0,1,-1$ with probabilities $3/4,1/8,1/8$, the characteristic function $L(u)=(3+\cos(2\pi u))/4$ is nonnegative and at least $\exp(-C\|u\|^2)$. The map $a\mapsto(\ell(a),\ldots,\ell(\alpha^{d-1}a))$ is injective on the field because for $a\ne0$ the elements $a,\ldots,a\alpha^{d-1}$ form a rational basis. The vectors $(b_i,\ldots,b_{i+d-1})$ are integral. Fourier inversion on their ambient integer lattice therefore computes the native return probability of the $k$-digit lazy sum by integrating the product of the $L$ factors over the full $d$-torus. Restrict that integral to $E^d$ and apply Jensen's inequality to the last display. The native return has probability at least $\exp(-C'd\log(2/\rho))$.

At least $kH/(4\log4)$ of the $k$ power sites form a dissociated set, meaning that all their binary sums are different. This is the outer-factor estimate for nontorsion units with $H\le1$. Realize a lazy digit as the difference of independent Bernoulli bits of parameter $q=(1-1/\sqrt2)/2$. Freeze all the second bits and the first bits outside the dissociated set. At most one choice of the remaining first bits gives the required return, so its probability is at most $(1-q)^{kH/(4\log4)}$. Comparing with the preceding lower bound proves (1). [Dissociated powers, inequality (2)](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#the-linear-lower-bound-at-small-measure)

## Determinants for the complete word on a varying degree

Take $m=\lceil d+C_D d\log(2/\eta)/H\rceil$, with a sufficiently large fixed $C_D$. In a window of $Dm$ sites freeze the outside bits to retain probability at least $\eta$. Independently sample two native $m$-bit sums on each of the $D$ blocks. The product-space box inequality gives probability at least $\eta^{2^D}$ that all $2^D$ corner values of the modular polynomial lie in $B$. The native product $w$ of the $D$ differences lies in any prescribed rational hyperplane with probability strictly less than $\eta^{2^D}$. Indeed (1) controls the probability of a zero among the first $D-1$ differences. Conditional on their nonzero values, multiplication by their product is invertible in the field, and (1) applies again to the final difference by conditioning on one of its two samples. Thus $d$ successful products $w_1,\ldots,w_d$ can be chosen linearly independent over $\mathbb Q$. For a window starting at $i$, set $s_i=Di+\binom D2 m$. Each $D!a_D x^{s_i} w_j(x)$ is a sum of $2^{D-1}$ elements of $B-B$, by taking the alternating sum over the corners, where $a_D$ is the original leading coefficient. [Corner identity and choice of independent products](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md#recovering-all-monomial-values-from-a-sparse-set-of-windows)

Form the integral coefficient matrix with columns $w_j$ in the basis $1,\alpha,\ldots,\alpha^{d-1}$ and let $u_i$ be its nonzero determinant. This determinant equals the determinant of the columns $(\sigma w_j)_\sigma$ divided by the Vandermonde on the conjugates of $\alpha$. The denominator has magnitude at least one by integrality of the nonzero discriminant. Since $|\sigma w_j|\le m^D\max(1,|\sigma\alpha|)^{D(m-1)}$, Hadamard on the embedding rows gives
~~~math
           \log |u_i|\le C_D(d\log(2dm)+mH).
~~~
More generally replace any one column by $\alpha^a$, with **any integer** $a$. Its power-basis coordinates are integral also for negative $a$ because $\alpha$ is a unit. The new determinant has absolute value at most
~~~math
          \exp\!\left(C_D(d\log(2dm)+mH)+|a|H\right).
~~~
For negative powers this uses $\sum_\sigma\log^+|\sigma\alpha|^{-1}=H$. Cramer's rule expresses $u_i\alpha^a$ as a linear combination of the $w_j$ with these integer determinants as coefficients. The use of the embedding rows charges $mH$ only once across all conjugates.

Under (2) we have $m=o(n)$ and $E_0=d\log(2dn)+mH=o(n)$. Choose $t\to\infty$ so slowly that $t E_0=o(n)$ and $t\le n^{1/2}$. Take $t$ windows with starts evenly spaced, up to integer rounding, from $0$ to $n-Dm$. Every $0\le k\le D(n-1)$ is within $O_D(m+n/t+1)$ of some $s_i$. Use the replacement determinant at $a=k-s_i$ and multiply its readings by the product of $|u_j|$ from the other windows, changing the sign if necessary. The result reads the common scalar $D!a_D\prod_i|u_i|$ times $x^k$ on the original generators of $B-B$. Each coordinate bound grows by at most
~~~math
        \exp\big(O_D(tE_0+H(m+n/t))\big)=p^{o(1)} .
~~~
The product of determinants is less than $p$ eventually, so the scalar is nonzero. Adding words with bounded digits and expanding the monomial costs at most another $p^{o(1)}$. This proves the volume assertion. A fixed-rank progression of parameter volume at most $p^{1-\delta+o(1)}$ can be dilated into an interval of length at most $p^{1-\delta/(2r)}$ for all sufficiently large $p$ by simultaneous approximation. Apply this to the centered box containing the scalar powers, then use finite-list recovery on the first $n$ readings. [Compression on the original generators](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md#bounded-rank-and-the-original-progression-generators) · [Finite-list and growth theorem](recovering-a-bounded-degree-multiplier-from-integer-readings-with-erasures.md)

## Probability bounds at a small marked unit

There is a stronger one-window conclusion along sequences with $H\to0$, $d\log(2n)=o(n)$ and $nH/d\to\infty$. For fixed $D,r,\delta$ and all sufficiently late members of any such sequence, every degree-$D$ polynomial and every target of rank at most $r$ and volume at most $p^{1-\delta}$ satisfy
~~~math
                 \Pr(f(Z)\in B)<\exp(-c_D nH/d)                        \tag{3}
~~~
for a positive $c_D$ depending only on $D$. Indeed take $m=\lfloor n/(2D)\rfloor$. Since $d=o(n)$, equation (1) and the product argument still supply independent successful products if (3) fails, on choosing $c_D$ small enough. Use just this one window for every exponent, so $|a|\le Dn$. All replacement determinants and the scalar cost at most $\exp(O_D(d\log(2n)+nH))=p^{o(1)}$. Compression and recovery would put $x$ on a fixed list of irreducible polynomials $Q$. If $P$ and such a $Q$ were different up to sign, their nonzero resultant would be divisible by $p$, while its log magnitude is at most $d\log\|Q\|_1+(\deg Q)H=o(n)$. The two polynomials must therefore agree up to sign, contrary to $H\to0$ for a finite list of nontorsion units. This proves (3).

For a version using only ordinary sums, put $b=\lfloor\log_2n\rfloor$ and assume the first $b$ powers have at most $e^{b/4}$ distinct subset sums. At every sufficiently large eligible prime there is then a marked nontorsion unit with $d<b$ and $0<H\le(\log2)/2$. Its degree-height bound gives $H\gg(\log(3d))^{-3}$. Thus (2) holds, for example, throughout
~~~math
              \eta\ge p^{-1/(\log\log p)^2}.
~~~
For these inputs the sharp small-doubling bound $|A|\ge p^{\log_2\tau-o(1)}$ for the ordinary fair word continues to hold at this probability whenever $|A+A|\le K|A|$ for a fixed $K<2^{47}$. Indeed the rectification and covering theorem gives a bounded number of boxes of rank at most $46$ and volume $O(|A|)$. Keep one box with the indicated mass up to a constant factor. When $|A|\le p^{1-\delta}$ the preceding result fills the original box up to $p^{o(1)}$ and gives a fixed source. The resultant with its recovered polynomial identifies that source with $P$. The proof of the exact rank profile now applies, including its simultaneous rank and degree bounds. In detail, compression of the enlarged box supplies the rank bound on the interval deficit, and the count of the bounded-digit sums in that same box supplies the degree bound on the deficit. Both arguments use parameter volume and allow repeated outputs. The benchmark reductions giving sharpness for $2^{10}\le K<2^{47}$ satisfy this prefix test since their width-$b$ support is at most $(6b)^{10}\tau^b$ and $\log\tau<1/4$. [Short-prefix transfer and finite-width source bounds](the-fewest-separated-full-words-in-one-cyclic-subset-sum-collision.md#why-complete-endpoint-alphabets-separate) · [Exact rank profile and degree-ten plateau](additive-collision-doubling-after-independent-noise.md#the-ordinary-profile-through-rank-46)
