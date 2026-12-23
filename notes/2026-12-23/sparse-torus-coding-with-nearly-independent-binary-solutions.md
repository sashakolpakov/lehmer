# Sparse torus coding with nearly independent binary solutions

For every target in the [coordinate-line lifting problem](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#the-integer-equations), one can put the entire correction on a periodic set of density $O(aH)$, where $a$ is the dimension and $H$ is the log Mahler measure. This permits prescribed patterns of order $1/(aH)$, and also a joint law close to independent bits on sets of **arbitrary diameter**. There is a matching lower bound on the entropy deficit in the worst target. The size of a finite box is unrestricted.

## Results

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$, $H=\ln M(P)$ and $a\ge1$. Use $`S_i f(x)=f(x-e_i)`$ on $\mathbb Z^a$. The targets are arbitrary phase arrays $`z_i`$ satisfying $`P(S_i)z_i=0`$ modulo one. A solution consists of a common binary array $b$ and bounded real lifts with

~~~math
                    u_i\bmod1=z_i,\qquad P(S_i)u_i=b .
~~~

All real bounds below are uniform over the targets. They may depend on $P,a$ and a specified accuracy. The same results apply on finite boxes with [integer carries](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#the-integer-equations) by extending phases along lines, then subtracting their original representatives from the real lifts.

Suppose $aH\le1/1000$. There are integers $m,e$ with $\theta=e/m\le200aH$ such that the following hold.

1. For any translate of the set

~~~math
         \mathcal R=\{x:\ x_1+\cdots+x_a\bmod m
                                  \in\{0,\ldots,e-1\}\},
~~~

every target has a solution with $b$ supported on that translate. On the complement we can instead prescribe any bits of finite support, at an additional cost in the lift bound proportional to the largest number of prescribed ones on any one coordinate line. In particular any pattern on $k$ sites with $`k\theta<1`$ extends, with a bound independent of the positions.

2. Given any $\epsilon>0$, for each target there is a single joint law of a solution and an array $Y$ of independent fair bits satisfying

~~~math
 \boxed{\begin{aligned}
      \Pr(b_x=1)&=1/2,\qquad
                    \Pr(b_x\ne Y_x)\le\theta/2+\epsilon,
      \\ \mathsf H(b_J)&\ge ((1-\theta)\ln2-\epsilon)|J|
                   \quad\text{for every finite }J\subset\mathbb Z^a.
 \end{aligned}}                                                       \tag{1}
~~~

Here $\mathsf H$ is Shannon entropy in nats. In particular the total variation distance from uniform on every $k$ sites is at most $k(\theta/2+\epsilon)$ simultaneously. The construction allows conjugates on the unit circle. With no such conjugates the error $\epsilon$ can be taken zero.

3. These orders of magnitude have converse bounds. A fixed periodic set supporting solutions to every target with a uniform bound must have density at least $aH/\ln2$. Given any uniform lift bound, some targets on $[0,L)^a$ have at most

~~~math
                      \exp((\ln2-aH)L^a+O(L^{a-1}))                 \tag{2}
~~~

binary solutions there, even testing the equations just in that box. Consequently the deficit in (1) cannot be made smaller than $aH$ for every target. The constant in (2) may depend on the lift bound.

## Choosing the stride and the required residue classes

Take $m$ to be the first power of two for which the log measure $`H_F`$ of the minimal polynomial $F$ of $\alpha^m$ exceeds $1/(200a)$. At each squaring the degree either halves or stays fixed. The log measure correspondingly stays fixed or doubles since squaring doubles the absolute logarithmic height. Only finitely many halvings of the degree are possible, so this first power exists. With $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]$ we have

~~~math
       H_F=mH/e,\qquad 1/(200a)\lt H_F\le 1/(100a),
              \qquad \theta=e/m<200aH .
~~~

Thus $`2aH_F\le1/50`$. In particular degree loss at powers is allowed. Put

~~~math
                       F(X^m)=P(X)G(X).
~~~

Both $F$ and $G$ are integral with unit ends. By the [unbiased lifting theorem (8)](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#unbiased-binary-solutions-on-every-finite-box), $F$ in dimension $a$ admits solutions with all bits individually fair. This uses admissibility in dimension $2a$. The result on the entire lattice follows by taking limits of finite solution laws on increasing boxes, using bounded lifts and compactness. Concretely, one can first take limits of the distributions of the bits and bounded integer carries on each finite box.

On each individual line, let $R$ be any $e$ consecutive residues modulo $m$, allowing wraparound. Every phase sequence $z$ killed by $P(S)$ can be written

~~~math
       z=G(S)w,\qquad F(S^m)w=0,\qquad
                         w(x)=0\ \text{for }x\bmod m\notin R         \tag{3}
~~~

in $\mathbb R/\mathbb Z$. To prove this, work first with real homogeneous recurrences. The space of $w$ in (3) has dimension $e\deg F=\deg P$, as each active residue carries an independent $F$ sequence. Its image lies in the real kernel of $P(S)$. It suffices to show that the only such $w$ killed by $G(S)$ is zero.

All roots of $F(X^m)$ are simple. For each root $\beta$ of $F$, precisely $e$ of its $m$ preimages are roots of $P$, by conjugacy. The remaining $m-e$ are roots of $G$. Over $\mathbb C$ write a sequence killed by $G(S)$ as a sum of modes $\zeta^{-x}$ for these remaining roots. On a fixed complementary residue $x=h+jm$, the coefficients of the distinct modes $\beta^{-j}$ vanish separately. For fixed $\beta$ this gives $m-e$ equations with coefficients $\zeta^{-h}$ in the $m-e$ unknown mode amplitudes over $\beta$. Use consecutive integer representatives for the complementary residues. The resulting Vandermonde matrix times a nonsingular diagonal matrix is invertible. This proves injectivity. Finally every phase sequence killed by $P(S)$ lifts to a real homogeneous sequence by choosing $\deg P$ consecutive representatives and solving in both directions. Solve the real problem and reduce $w$ modulo one to obtain (3). These intermediate real homogeneous lifts need no bound.

## Using a sparse set for the correction

Fix a translate of $\mathcal R$. It is a union of residue sublattices modulo $m$ in all coordinates. On every axis line its sites occupy $e$ consecutive residues. Apply (3) on every line to get $`w_i`$ supported on that translate. On each active residue sublattice, $`S_i^m`$ acts as a unit shift in rescaled coordinates. Use the $F$ theorem there, with the restricted $`w_i`$ as targets for all axes simultaneously. Extend all the resulting lifts $`U_i`$ and bits by zero off the active set. Then

~~~math
   F(S_i^m)U_i=b,\qquad U_i\bmod1=w_i,\qquad u_i=G(S_i)U_i
~~~

give the required solution, with a bound at most the coefficient $\ell^1$ norm of $G$ times the uniform $F$ bound. Each bit in the active set can be taken fair under the same law.

More generally suppose a binary background $b^0$ vanishes on the active set and admits bounded real lifts $`P(S_i)v_i=b^0`$ with no phase constraint. The residual phases $`z_i-v_i\bmod1`$ are legal. Apply the preceding construction there and add the lifts. The bits add without overlap. For a finitely supported prescription off the active set, use zero at all unspecified sites. Convolve along each axis with a bounded Green function for $P$, which exists by the [partial fraction construction](prescribing-bits-and-controlling-conditional-bias-in-torus-lifts.md#changing-the-target-at-selected-bits). This proves the asserted bound in terms of the number of ones on a line. A uniformly chosen translate meets any prescribed $k$ sites with probability at most $k\theta$. This proves the pattern assertion.

## A nearly independent background with bounded real lifts

We need an auxiliary statement with **no specified phases**. For the polynomial $F$ above, any dimension $a$ and any $\epsilon>0$, we can couple a binary array $b^0$ on $\mathbb Z^a$ to independent fair bits $Y$ so that each bit of $b^0$ is fair,

~~~math
         \Pr(b_x^0\ne Y_x)\le\epsilon,\qquad
             \mathsf H(b_J^0)\ge(\ln2-\epsilon)|J|                  \tag{4}
~~~

for every finite $J$, and $`F(S_i)v_i=b^0`$ has uniformly bounded real solutions. With no roots on the unit circle take $b^0=Y$ and use the absolutely summable two-sided Laurent expansion of $1/F$. In the remaining case we give a block construction. Its constants can depend on $F,a,\epsilon$.

### Filling the boundary with real entries

Use signs first. Let $V$ be the product of the factors $1-z/\zeta$ for the roots $\zeta$ of $F$ on the circle. These roots are simple. Choose a large integer $N$, set $b=\lceil N^{4/5}\rceil$, $h=N-b$ and start with independent fair signs on $[0,h)^a$ inside a block $[0,N)^a$ of integer sites. Call an interior good if on every axis line in this interior

~~~math
              \left|\sum_{j=0}^{h-1}s_j\zeta^j\right|\le N^{3/5}
                             \quad\text{for every such }\zeta .
~~~

Here $j$ is the coordinate along the line. The probability $`p_N`$ of a good interior tends to one. Indeed each real or imaginary sum has a tail bounded by $2\exp(-c N^{1/5})$ by the exponential moment bound $\cosh u\le e^{u^2/2}$, and there are $`O_{F,a}(N^{a-1})`$ tests.

There is a common real linear extension on a line, keeping the first $h$ entries, so all these sums at length $N$ vanish exactly. Its last $b$ coordinates have absolute values bounded by

~~~math
             \frac{C_F}{b}\max_\zeta
                       \left|\sum_{j=0}^{h-1}s_j\zeta^j\right|.
~~~

In fact the matrix $`T=(\zeta^j)_{\zeta,\ h\le j<N}`$ has $`TT^*=bI+O_F(1)`$ by geometric summation since the nodes are distinct. Apply $`-T^*(TT^*)^{-1}`$ to the original sums. The output is real by conjugate symmetry. Denote this extension by $E$ and its boundary rows by $`E_1`$. The operator norm of $`E_1`$ from sup norm to sup norm may grow as $N/b$. Thus a bound for one line alone does not control repeated applications on intersecting boundary slabs. We impose the following additional conditions on a good interior.

For each nonempty subset $I$ of the axes, fix the other coordinates in $[0,h)$ and test every product of unit root modes on $I$. Require

~~~math
      \left|\sum_{x\in[0,h)^I}s_x\prod_{i\in I}\zeta_i^{x_i}\right|
                                      \le N^{3|I|/5}.                 \tag{5}
~~~

These include the original line tests. The same probability argument applies with at most polynomially many tests and failure probability $O(\exp(-c N^{1/5}))$ per test, so $`p_N\to1`$ for this definition as well.

Apply the tensor product of the $a$ extensions, obtaining an array $v$. Each line of $v$ sums to zero against every required mode by linearity. At a site having boundary coordinates exactly on $I\ne\varnothing$, expansion of the extension matrices and (5) give

~~~math
                       |v_x|\le C_{F,a} N^{3|I|/5}b^{-|I|}
                                     \le 1/500
~~~

for large $N$. On the interior $v$ is the original sign array. Tile the lattice by these blocks. Along each line each block of $N$ values of $v$ has polynomial divisible by $V$, by the vanishing sums. Polynomial division on each block gives $`v=V(S_i)w_i`$ with uniformly bounded $`w_i`$, since the division is a fixed linear map on a finite-dimensional space and its quotient fits within the block. As $V/F$ has no pole on the circle, its Laurent coefficients in an annulus about the circle are absolutely summable. Thus $v$ already has bounded real lifts for $F$ on every axis.

### Rounding just the boundary sites

The union of the boundary sites consists of complete residue sublattices modulo $N$. We leave the interior signs fixed. Put

~~~math
       A(z)=\prod_{\zeta:V(\zeta)=0}
                     \frac{1-z/\zeta^N}{1-\rho z/\zeta^N},
                                \qquad 0<\rho<1 .
~~~

Repeated powered nodes cause no problem. This filter has real absolutely summable Taylor coefficients and constant one. On the circle its modulus tends to one almost everywhere as $\rho\uparrow1$, with a bound depending only on $\deg V$ for $\rho\ge1/2$. Choose $\rho$ close enough to one that the squared coefficient sum off the constant term in $`\prod_i A(z_i)`$ is less than $211/5000-128^{-2}$, by Parseval.

On every boundary sublattice apply [triangular rounding (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) in the rescaled coordinates, to the input $v$ there. On a finite cube the convolution matrix is lower triangular in lexicographic order with the required column bound. Extend its error array by zero and take a diagonal limit through growing cubes. Absolute summability passes the convolution to the limit. Assembling the boundary sublattices and taking zero error on the interior yields a sign array $s$ and $`|w|\le300`$ with

~~~math
               s-v=\prod_{i=1}^a A(S_i^N)w .
~~~

Since $A(z^N)/F(z)$ has no pole on the circle, this difference also has bounded real lifts along every axis. Adding the lifts for $v$ and changing signs to bits gives the asserted lifts for the output, using the constant $1/F(1)$ for the constant array one.

### The distribution on all masks

Choose a uniform grid translation modulo $N$. On each interior keep the independent input signs if good and otherwise resample from the conditional distribution given goodness. The resulting interiors are independent conditional on the grid and each has the conditional distribution given goodness. For a nonempty subset of an interior the entropy deficit from uniform is at most $`-\ln p_N`$. Indeed the full conditional probability of any interior word is at most $`2^{-h^a}/p_N`$, and the same ratio bound survives marginalization. For an empty subset the deficit is zero. Thus conditional on the grid, summing over interiors, the entropy restricted to interior sites of any finite $J$ is at least their number times $`\ln2+\ln p_N`$. Adding boundary coordinates cannot reduce entropy. Averaging over the grid gives

~~~math
          \mathsf H(b^0_J)\ge (h/N)^a(\ln2+\ln p_N)|J|.
~~~

The probability of changing any input bit is at most $`1-(h/N)^a+1-p_N`$, since the interior on a good block is kept exactly. Mix the joint law with its simultaneous complement to make every bit fair. Complementing the output uses the constant lift minus the previous lift and preserves a uniform bound. It preserves the mismatch probabilities and cannot decrease entropy under mixing. This proves (4) for large $N$.

For precision, all these couplings can be formed without a measurable selection theorem. On any finite window there are finitely many choices of input bits and grid labels relevant to its interior restrictions. For each positive-probability restriction of these random arrays to a growing finite box, take one admissible full extension and then any bounded rounding and lifts. Take a weak subsequential limit of these laws on the countable product of compact intervals and finite sets. Every fixed finite marginal of the input and the chosen good interiors is eventually the required one. All lift identities and uniform bounds are closed conditions. The same procedure works below when the phase correction depends on a random background, by partitioning finitely many bounded real coordinates into cells of mesh tending to zero and choosing representatives in the support. If the conditional correcting bit is fair for each representative, the corresponding unconditional marginal remains fair in the limit.

## The joint law and the converse

Choose the translate of $\mathcal R$ uniformly among its $m$ choices, independently of the fair input $Y$. On every inactive residue sublattice modulo $m$ take an independent copy of (4) for $F$. Set its bits and real lifts to zero on the active sublattices when assembling the background. Applying $`G(S_i)`$ to these lifts gives real lifts for $P$ with the same background bits, since $P G=F(X^m)$. Conditional on this background, correct on the active set as in (3) with all correcting bits individually fair. The input $Y$ on active sites can be sampled independently of this correction. Thus all output bits are fair. On an active site the conditional mismatch probability is $1/2$. On the complementary sites the bound is $\epsilon$. The entropy on the inactive part of each $J$ is at least $(\ln2-\epsilon)$ times its size conditional on the translate. Average over the translate to obtain (1). If $P$ has no root on the circle, neither does $F$, so (4) works with zero error.

For the converse use Haar targets, independent on the axes and lines. For fixed bits on $[0,L)^a$, the [volume and packing bounds (4)–(5)](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#volume-of-a-window-of-phases) show that the probability of their being feasible with the given real bound is at most $\exp(-aHL^a+O(L^{a-1}))$. Along each line differences of lifts with fixed bits satisfy the homogeneous real recurrence in the window. Cover their bounded subset by a constant number of balls in the sup norm at fixed small radius, independently of the length, since the space has dimension $\deg P$ for $L\ge\deg P$. The measure of the corresponding phase ball on each line is $\exp(-LH+O(1))$. Multiplying over the lines gives the bound. Sum over all $2^{L^a}$ words to obtain (2) in expectation and hence for some target. For a periodic set of density $\rho$ use only $2^{\rho L^a+O(L^{a-1})}$ words instead. Universal feasibility forces $\rho\ln2\ge aH$.

## A finite counting problem equivalent to a gap

One can discard the probability laws in the resulting criterion. In dimension one, for an integer $K\ge1$ and $L\ge1$, let $`N_{P,K}(L)`$ be the **minimum** over legal target windows of the number of distinct binary words solving the [finite integer equations (3)](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#the-integer-equations). Set

~~~math
        c(P)=\sup_{K\ge1}\ \inf_{L\ge1}
                        \frac1L\ln\max(1,N_{P,K}(L)).
~~~

For each $K,L$ the count is a finite problem, since only finitely many right sides can arise and feasibility for a given right side is a bounded rational linear system with some strict inequalities. For every polynomial in the stated class,

~~~math
     \ln2-c(P)\ge\min(H,\ln2),\qquad
     \ln2-c(P)\le 200(\ln2)H \quad(H\le 1/1000).
~~~

The first inequality follows by (2) with $L$ tending to infinity for each fixed $K$. The second uses (1) on every window, then takes $\epsilon$ down to zero, allowing $K$ to increase. Entropy is at most log support size.

Thus a uniform gap is equivalent to the following assertion. There is an absolute $\delta>0$ such that for every $P$ and every positive integer $K$, some finite legal right side at some length $L$ permits at most $2^{(1-\delta)L}$ distinct binary words. For the forward direction one may decrease the margin to handle an infimum that is not attained. The reverse uses the second inequality above. The uniform assertion is open.
