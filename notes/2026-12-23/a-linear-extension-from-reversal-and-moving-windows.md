# A linear extension from reversal and moving windows

Let $p$ be an $n$-bit prime and $x$ have multiplicative order at least $n$ modulo $p$. For an integer interval $I$ write

~~~math
   A_I=\sum_{i\in I}\{0,x^i\},\qquad A=A_{[0,n)},\qquad S=\ln|A|.
~~~

Write $`D A_I`$ for repeated addition and $Q\cdot A$ for scalar multiplication.

**Theorem.** Fix integers $q>J\ge1$, a real $\nu>0$ and any $`0\le\kappa<q/J-1`$. There is $c>0$ depending only on these parameters such that the following holds for all sufficiently large $n$. Let $0\le m\le\kappa n$ and take either $V=[0,n+m)$ or $V=[-m,n)$. If for some $`z\in\mathbb F_p`$ all but at most $`|A|^{1-\nu}`$ **distinct** elements $a\in A$ satisfy

~~~math
                          qa\in z+J A_V ,
~~~

then $S\ge cn$. The extra digits in each summand can be arbitrary.

**Uniform version.** For fixed $\kappa\ge0$ and $\varepsilon,\nu>0$ one can take $c=c(\kappa,\varepsilon,\nu)$ and allow $q,J$ to vary subject to

~~~math
          q/J\ge 1+\kappa+\varepsilon,\qquad k\ln q\le n/800,
~~~

where $k$ is the codimension of the greatest-rank minimizer at width $n$ and price $\ln\sqrt2$ defined below. For small $s=S/n$ the [ordinary degree estimate (5)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives $k\ln(1/s)\ll S$. Thus the second condition holds in particular for $`\ln q\le c_1\ln(1/s)/s`$ with an absolute $`c_1>0`$. For fixed $q$ it is automatic along any sequence with $s\to0$.

This gives a linear range at one end in the [affine cover problem](one-sided-extra-powers-in-an-affine-cover-of-binary-sums.md#growth-from-an-extension-at-one-end), up to any fixed margin in $qn>J(n+m)$. The proof only needs a collection of modular errors small enough to control their average over Gaussian directions. In those directions the expected absolute coordinate sizes have reversal symmetry. Moving the test window makes the contribution of the extra sites small, even if most of the mass is at the two ends.

## A projection with few short errors

Suppose along a sequence that $s=S/n\to0$. We first show the following independently of the affine cover. Fix an integer $b\ge4$. For some $`(b-1)n\le N<bn`$ there is a nonzero space $W\subseteq\mathbb R^N$ of dimension $r$, invariant under reversal of the coordinates, such that the orthogonal projection $\pi$ onto $W$ satisfies, for $L=O(\exp(n/(800k)))$,

~~~math
   \ln\left|\left\{\pi f:f\in\Lambda_N,\ \|\pi f\|_2\le L\sqrt n\right\}\right|
                     =o(r^2/n),                                      \tag{1}
~~~

where $`\Lambda_v`$ is the index-$`p`$ sublattice of $\mathbb Z^v$ consisting of coefficient vectors of polynomials vanishing at $x$ modulo $p$.

For $t>0$ minimize

~~~math
     C_v(t)=\min_{M\subseteq\Lambda_v}
          \{\ln\det M+t(v-\mathrm{rank}\,M)\}
~~~

over sublattices, with determinant the covolume in the span, including $\det 0=1$. At each rank the minimum exists since squared covolumes are positive integers. Take the greatest-rank minimizer $`M_v(t)`$ and denote its codimension by $`r_v(t)`$. Put $u=\ln\sqrt2$ and $`k=r_n(u)`$. The cost is the minimum of finitely many affine functions. Its right derivative is $`r_v(t)`$.

We recall two elementary comparisons. For integer lattices $B,C$ in the same ambient space,

~~~math
               \det(B+C)\det(B\cap C)\le\det B\det C.
~~~

Indeed let $H=C\cap\mathrm{span}(B)$. By rationality $B\cap C$ has finite index in $H$. The index of $B$ in $(B+C)\cap\mathrm{span}(B)=B+H$ equals this same index. Factor the covolume of $B+C$ by projecting off $\mathrm{span}(B)$ and that of $C$ by projecting off $\mathrm{span}(H)$. The first projected lattice is an orthogonal projection of the second of the same rank, so its covolume is no larger. Cancelling the common index proves the inequality. Ranks satisfy equality in the corresponding sum, so sums and intersections of minimizers are minimizers. This yields uniqueness of the greatest-rank choice, since a proper finite-index enlargement decreases covolume. The same argument shows that $`M_{v+1}(t)`$ contains both the initial and the one-site shifted copies of $`M_v(t)`$. In each case the intersection is admissible at the smaller width because $x$ is a unit, and the sum at the larger width. Thus both must minimize.

Also $`C_v(t)\le C_{bn}(t)`$ for $v\le bn$. Intersect a minimizer at $bn$ with the first $v$ coordinates and project to the remaining coordinates. Covolumes multiply and codimensions add. The projected integer lattice has nonnegative cost.

Every nonzero optimizer uses both endpoints. If the first coordinate were always zero, shifting one place left would give another greatest-rank minimizer, contradicting uniqueness by the smallest occupied index. The other end is identical. Therefore once $`M_v(t)`$ is nonzero the two copies at width $v+1$ together have rank at least $`\mathrm{rank}\,M_v(t)+1`$, and $`r_v(t)`$ is nonincreasing thereafter.

### Choosing the price

The [binary determinant bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`C_{bn}(u)\le48\ln|A_{[0,bn)}|\le48b S=o(n)`$ by splitting into $b$ blocks. Hence $1\le k=o(n)$ since full rank costs at least $\ln p$. In particular $`M_n(u)`$ is nonzero and $`r_{bn}(u)\le k`$. With $`t_0=n/(100k)\to\infty`$, using $`M_{bn}(u)`$ as a trial lattice gives $`C_{bn}(t_0)\le n/100+o(n)`$. We can choose $`t\ge t_0`$ with

~~~math
                  C_{bn}(t)\le n/50,\qquad r_{bn}(t)\ge n e^{-t/4}. \tag{2}
~~~

Indeed the cost eventually equals $\ln p$ by the full-rank lattice. Stop at the first point with cost $`C_{bn}(t_0)+5n e^{-t_0/4}\le n/50`$. Before that point the right derivative cannot always be below $n e^{-t/4}$, whose integral to infinity is only $`4n e^{-t_0/4}`$.

Fix this price. At all widths $(b-1)n\le v\le bn$ we have $`1\le r_v\le C_{bn}(t)/t=o(n)`$, using the cost of full rank for the lower bound. Thus $`r_v`$ is nonincreasing in this range. There must be some $`(b-1)n\le N<bn`$ with

~~~math
                   r_N=r_{N+1}=r\ge n e^{-t/4}.                     \tag{3}
~~~

### Reversal of the whole recurrence

Write $`U=\mathrm{span}_{\mathbb Q}M_N`$ as a polynomial space in $T$, of dimension $h=N-r$. Equality of codimensions implies $\dim(U+TU)=h+1$. Consequently

~~~math
                U=\mathrm{span}_{\mathbb Q}\{R,TR,\ldots,T^{h-1}R\}
~~~

for some primitive integer polynomial $R$. To see this, induct on $h$ with $h=1$ immediate. The space $`U'=\{f\in U:Tf\in U\}`$ has dimension $h-1$, and $U'+TU'$ lies in $U$ with dimension at least $h$ by considering a polynomial of largest degree. Apply induction to $U'$ and use $U=U'+TU'$. Endpoint usage gives $\deg R=r$ and $R(0)\ne0$.

By Gauss's lemma the rows of $`M_N`$ are integral multiples of $R$. The lattice on the displayed shifts thus has covolume at most $`\det M_N`$. Each shift contributes at least the Mahler measure $M(R)$ to the Gram–Schmidt product. Subtraction of a real combination of previous shifts leaves $R$ times a monic polynomial, whose coefficient two-norm is at least $M(R)$ by Parseval and Jensen. Therefore

~~~math
                 h\ln M(R)\le\ln\det M_N\le C_{bn}(t)\le n/50 .
~~~

Since $h\ge n$, the leading and constant coefficients have magnitude one. Every irreducible factor has measure at most $`M(R)\le e^{1/50}<1.3`$ by multiplicativity and integrality. Every noncyclotomic factor is reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). Each cyclotomic factor is reciprocal up to sign, including $T-1$. Thus $T^r R(1/T)=\pm R(T)$ with all multiplicities retained. The real span of the shifts is invariant under reversal at width $N$, and so is its orthogonal complement $W$.

### Projecting the errors

The lattice $`\Gamma=\pi\Lambda_N`$ has rank $r$ since the projection is rational. Every rank-$`a`$ sublattice of $\Gamma$ has determinant at least $e^{ta}$. Indeed, adjoining lifts of its basis to $`M_N`$ multiplies the covolume by that determinant and reduces the codimension by $a$. By minimality this cannot lower the cost. Hence $e^{-t}\Gamma$ is weakly stable, meaning all its sublattices have determinant at least one. Apply the [Gaussian lattice bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to this scaled lattice at width $e^{-t/2}$. For an absolute $`c_0>0`$ it gives

~~~math
 \begin{aligned}
 \ln\sum_{\gamma\in\Gamma}\exp(-\|\gamma\|_2^2/(2e^t))
        &\le -r\ln(1-e^{-c_0 e^t}),
 \\ \ln|\{\gamma\in\Gamma:\|\gamma\|_2\le L\sqrt n\}|
        &\le \tfrac12 L^2 n e^{-t}+O(r e^{-c_0 e^t}).
 \end{aligned}
~~~

Since $`L=O(e^{t_0/8})`$, dividing by $r^2/n$ makes the last line $`O(e^{-t/4}+e^{t/4-c_0e^t})`$ by (3). This tends to zero, proving (1).

## A width inequality for every window

To prove the uniform theorem, suppose $s\to0$ along counterexamples. By replacing $x$ by its inverse and multiplying all readings by $x^{1-n}$ we may assume $V=[0,n+m)$. This reverses the width-$`n`$ relation lattice, preserving $k$. Choose a fixed integer $H>1$ so large that

~~~math
       \rho=\frac{H}{(H-1)(1+\kappa+\varepsilon)}
              <\frac1{1+\kappa},\qquad \eta=1-\rho(1+\kappa)>0 .
~~~

The [opposite completions in (5)](one-sided-extra-powers-in-an-affine-cover-of-binary-sums.md#from-almost-all-to-an-exact-inclusion) with $H$ parts give integers $Q=2q(H-1)$ and $D=2JH$ and a translate $`z_1`$ such that

~~~math
                  Q\cdot A\subseteq z_1+D A_V,\qquad D/Q\le\rho .
~~~

Take $N,W,r,\pi$ from (1) with $b$ sufficiently large in terms of $\kappa,\varepsilon$. For $0\le j\le K=N-n-m$ put

~~~math
                     I_j=[j,j+n),\qquad E_j=[j+n,j+n+m).
~~~

For each $v\in W$ choose two opposite binary words on $`I_j`$ whose difference paired with $v$ gives $`\|v_{I_j}\|_1`$. Apply the inclusion multiplied by $x^j$ to both words and subtract. The difference of the two output vectors has entries bounded by $D$ on $`I_j\cup E_j`$. Subtracting this output difference from $Q$ times the input difference gives a relation $`f\in\Lambda_N`$ with $`\|f\|_2\le L\sqrt n`$, where $L=Q+D\sqrt{1+\kappa}=O(q)$. The translates cancel. With $a=1-\rho$ and $`\mathcal B=\{\gamma\in\Gamma:\|\gamma\|_2\le L\sqrt n\}`$ this proves

~~~math
               a\|v_{I_j}\|_1-\rho\|v_{E_j}\|_1
                      \le\frac1Q\max_{\gamma\in\mathcal B}\langle v,\gamma\rangle .
~~~

Take $v$ standard Gaussian in $W$ and put $`w_i=\mathbb E|v_i|`$. By the Gaussian exponential moment bound the expected right side is at most $`(L/Q)\sqrt{2n\ln|\mathcal B|}=o(r)`$, also valid when $`\mathcal B=\{0\}`$. Here $L/Q=O(1)$ and $L=O(\exp(n/(800k)))$ by the size assumption on $q$, allowing (1). We obtain uniformly in $j$

~~~math
                a\sum_{i\in I_j} w_i-\rho\sum_{i\in E_j}w_i\le o(r).
                                                                    \tag{4}
~~~

Reversal gives $`w_i=w_{N-1-i}`$. Moreover $`w_i=(\mathbb E|g|)\|\pi e_i\|_2`$ for a scalar standard Gaussian $g$. Since the norms are at most one and their squares sum to $r$, we have $`\sum_i w_i\gg r`$.

## Paying for both ends with the first window

For $j\ge0$ let $`c_j=\max(1-j/K,0)`$. Sum (4) with these weights over $0\le j\le K$, then add weight $\beta n$ to the first window, where $\beta=\eta/16$. Take the fixed $b$ large enough that

~~~math
        K\ge 3N/4,\qquad
        \Delta=\frac{\rho m(n+m)}{K}
              \le n\min\{\eta/16,\ a\beta/2\}.
~~~

This is possible since $N\ge(b-1)n$ and $m\le\kappa n$. Before the first-window adjustment, each site $i\ge n$ has coefficient at least

~~~math
       an c_i-\rho m\left(c_i+\frac{n+m}{K}\right)
                      \ge\eta n c_i-\Delta .
~~~

Indeed the $n$ possible input starts $i-n+1,\ldots,i$ have weights at least $`c_i`$, taking weight zero after $K$. The at most $m$ possible extra starts precede $i$ by at most $n+m$, so each has weight at most $`c_i+(n+m)/K`$.

Pair the sites by reversal. For $`n\le i<N/2`$ we have $`c_i\ge1/3`$, so after the adjustment the coefficient is at least $\eta n/3-\Delta-\rho\beta n$. Its mate has coefficient at least $-\Delta$ since $`E_0`$ lies entirely in the first half. The sum is at least $\eta n/8$, and the bound on the first coefficient alone also handles an unpaired center. For $`0\le i<n`$ no extra interval meets the site and the adjustment gives at least $a\beta n$. Its mate has coefficient at least $-\Delta$, leaving at least $a\beta n/2$ for the pair.

Since paired weights $`w_i`$ are equal, the weighted left side of (4) is $`\gg_{\kappa,\varepsilon} n\sum_i w_i\gg_{\kappa,\varepsilon} nr`$. Its right side is $o(nr)$ since the total window weight is $`O_{\kappa,\varepsilon}(n)`$. This contradiction proves the uniform theorem and hence the fixed-parameter statement.
