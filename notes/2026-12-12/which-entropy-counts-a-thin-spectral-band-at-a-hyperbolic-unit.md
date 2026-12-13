# Which entropy counts a thin spectral band at a hyperbolic unit

Let $y$ be a fixed algebraic unit of degree $d$ with no conjugate on the unit circle, and assume $0<H=\ln M(y)<\ln2$. On the character torus of $\mathbb Z[y]$ let $T$ be the automorphism dual to multiplication by $y$. Let $t_i(v)$ denote the character's argument on $y^i$ in turns. Write $f(v)=\sin^2(\pi t_0(v))$ and $E_n(v)=\sum_{i<n} f(T^iv)$. With $h_\mu(T)$ denoting metric entropy, put
```math
   b(\alpha)=\sup\left\{h_\mu(T):\mu\text{ invariant},\ \int f\,d\mu=\alpha\right\},
       \qquad 0<\alpha<1/2 .
```
For a prime admitting a reduction $y\mapsto x$, put $n=\lfloor\log_2p\rfloor$. The $p$ characters of the reduction form a subgroup $\Gamma_p$ of the torus by composition with the reduction map. Thus $E_n$ on this subgroup is exactly $\sum_{i<n}\sin^2(\pi h x^i/p)$, indexed by $h\in C_p$.

Let $N_p(\alpha,w)$ be the number of these characters with $|E_n-\alpha n|\le w/2$. There are constants $c,C,\eta>0$, depending on the fixed unit and center, such that for every sequence of sufficiently large reducing primes and $0<w\le1$ with $\ln(1/w)=o(n)$ one has
```math
 c w\,\frac{p}{\sqrt n}e^{-n(H-b(\alpha))}
       \le N_p(\alpha,w)\le C w^\eta\,\frac{p}{\sqrt n}e^{-n(H-b(\alpha))}.       \tag{1}
```
In particular the thin-band exponential cost is exactly $H-b(\alpha)$. At each fixed width this also gives the $n^{-1/2}$ factor. More generally (1) holds whenever $w(p/|N(y^n-1)|)^{1/d}\to\infty$, which permits some exponentially shrinking widths as well. The lower bound for a general shrinking width uses a deformation of periodic points in a contracting direction. The external local limit theorem is used only at fixed intervals of positive width. The dependence on $y$ leaves the uniform Mahler gap open. [Elementary bounds at arbitrary signatures](how-additive-frequency-shifts-fill-thin-intervals-in-the-power-spectrum.md)

## The periodic points and their hypotheses

The real linear lift $A$ of $T$ is diagonalizable over $\mathbb C$, with eigenvalues the conjugates of $y$. It is hyperbolic by hypothesis and an integral toral automorphism since $y$ is a unit. No eigenvalue is a root of unity, so the toral map is mixing for Haar measure by Fourier orthogonality. Haar has full support, giving topological mixing. The entire torus is its nontrivial mixing basic set: it is compact, locally maximal, uniformly hyperbolic, and its periodic points include all rational points and are dense.

The observable $f$ is smooth and nonlattice. Indeed lattice periodic data would give numbers $c\in\mathbb R$ and $a\ne0$ for which the circle-valued Hölder cocycle $\exp(2\pi i a(f-c))$ has trivial product on every periodic orbit. The compact-group Livšic theorem would give a continuous circle-valued transfer $u$ whose multiplicative coboundary is this cocycle. The cocycle itself lifts to a real function. Consequently the character class of $u$ in the first integral cohomology of the torus is fixed by $A^\top$. This class vanishes because 1 is not an eigenvalue. Lifting $u$ to a real function now makes $f$ a real coboundary plus a constant: the remaining integer-valued term is continuous on the connected torus. At the zero fixed point such a constant must be zero, whereas the Haar integral of $f$ is $1/2$. This proves nonlattice also after subtracting $\alpha$. [Compact-group Livšic theorem for hyperbolic systems](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/livsic-periodic-point-theorem-for-nonabelian-cocycles/DB568596D86AE1B2B8BF57C0A572EBFC)

There is a Hölder Gibbs equilibrium state with mean $\alpha$. For completeness the pressure $P(sf)$ is differentiable with derivative the mean under the unique, full-support Gibbs equilibrium state for $sf$ on this mixing basic set. At $s=0$ this is Haar, the measure of maximal entropy for the hyperbolic toral automorphism. As $s\to-\infty$ the mean tends to zero, because the fixed point has pressure contribution zero and all entropies are bounded above by the finite topological entropy. Thus some finite $s$ attains mean $\alpha$. Alternatively the limiting slope at $+\infty$ is at least the Haar mean $1/2$, so existence of a tilt uses only the two invariant measures. The variational principle shows that this tilted state $\mu_\alpha$ uniquely attains $b(\alpha)$. In particular $b(\alpha)>2\alpha H$: the mixture of the zero point mass with weight $1-2\alpha$ and Haar with weight $2\alpha$ has mean $\alpha$ and entropy $2\alpha H$ by affineness of entropy. This mixture is nonergodic, whereas the unique tilted Gibbs state is ergodic. [Bowen, equilibrium states for Axiom A diffeomorphisms](https://link.springer.com/book/10.1007/978-3-540-77695-6)

For every fixed nondegenerate compact interval $I$, Proposition 4.1 of Pollicott and Sharp now gives
```math
    \#\{v:T^n v=v,\ E_n(v)-n\alpha\in I\}
                      \asymp_{I,y,\alpha} e^{n b(\alpha)}/\sqrt n .       \tag{2}
```
Their proposition is stated for points of $\mathrm{Fix}(T^n)$ on a mixing basic set and a nonlattice function admitting a mean-zero Gibbs state. It includes points with smaller periods dividing $n$. Apply it to $f-\alpha$. The constrained entropy in their Section 4 is exactly $b(\alpha)$ above. [Pollicott and Sharp, Section 4 and Proposition 4.1](https://warwick.ac.uk/fac/sci/maths/people/staff/richard_sharp/p2/shrink.pdf#page=15)

## The lattice of prime characters inside each periodic cell

Write the covering torus as $V/L$ with $L$ an integral lattice and choose a bounded fundamental parallelotope $D$ centered at zero. Put $F_n=A^n-I$. The $T^n$-fixed points are $F_n^{-1}L/L$. With $J_n=|\det F_n|$, the cells $v+F_n^{-1}D$ at those points tile the torus up to boundaries, and
```math
          J_n=|N(y^n-1)|\asymp_y e^{nH}.
```
For any bounded subset of $u\in V$, uniformly in $n$,
```math
     \sum_{i\lt n} |t_i(F_n^{-1}u)|\le C_y\|u\| .                      \tag{3}
```
Here evaluations on the cover are real linear forms. In eigencoordinates each sum is bounded by a constant times $\sum_{i<n}|z|^i/|z^n-1|$, bounded at every hyperbolic conjugate. Hence the energy changes by at most $`O_y(\|u\|)`$ under $F_n^{-1}u$, uniformly in the starting point.

Let $L_p$ be the preimage of $\Gamma_p$ in $V$. Its dual in the integral order is the index-$`p`$ kernel of reduction. The dual of $F_nL_p$ identifies with $(y^n-1)^{-1}\ker(\mathbb Z[y]\to C_p)$. For each nonzero numerator $a$ its absolute field norm is a nonzero multiple of $p$, since multiplication by $a$ on the order becomes singular modulo $p$. Norm comparison in the fixed embedding space proves that the shortest nonzero dual vector has length at least
```math
            c_y (p/J_n)^{1/d}.
```
The covolume of $F_nL_p$ is $J_n\mathop{\rm covol}(L)/p$. At the chosen widths $p/J_n$ grows exponentially in $n$, since $H<\ln2$.

It follows uniformly for translates that each box of side comparable to $w$ in $F_n$ coordinates contains between constant multiples of $w^d p/J_n$ points of $F_nL_p$, whenever $w(p/J_n)^{1/d}\to\infty$. To see this, minorize and majorize a fixed box indicator by nonnegative smooth compactly supported functions, with minorant of positive integral. After scaling to width $w$, Poisson summation gives a main term proportional to $w^d p/J_n$. The absolute relative error tends to zero uniformly in the translate. Indeed the Fourier transform decays faster than every inverse power, and packing dual points in shells at multiples of their minimum spacing bounds the sum of all nonzero Fourier terms by $O_{B,y}((w(p/J_n)^{1/d})^{-B})$ for any fixed $B>d$. Boxes with sides and angles in a compact nondegenerate family have uniform constants. Counts in bounded sets of the cover can be used with multiplicity: all lattice lifts occur there with their ordinary multiplicity.

Every point of the target prime band belongs to the periodic cell of some center with $|E_n-n\alpha|\le C_y+1$, by (3). Each cell contains at most $C_y p/J_n$ lifted prime points by the preceding bound at fixed scale, including any boundary overlaps. Equation (2) proves the upper bound in (1) at width one.

## Periodic starts that allow motion to both sides of the band

Choose a real vector $v$ in the contracting subspace with $t_0(v)=1/2$. Such a vector exists because the embedding coordinates of the algebraic element 1 are nonzero at every place and a hyperbolic unit has a contracting conjugate. At a complex place use its two-dimensional real space. The series $\sum_i |t_i(v)|$ converges. Fix $M$ with $\pi\sum_{i\ge M}|t_i(v)|<1/20$, and choose a neighborhood $U$ of the zero torus point where the sum of the first $M$ energies is below $1/20$ and $f(z+v)>19/20$. At each starting point $z\in U$, for $n\ge M$,
```math
             E_n(z+v)-E_n(z)> 17/20 .                                   \tag{4}
```
Only the gain at site zero is needed among the first $M$ updated energies. The loss in the tail is bounded by the sine Lipschitz inequality.

Use (2) in the interval $I=[-0.4,-0.3]$. At least a fixed positive fraction of its periodic points start in $U$. Here is an entropy proof retaining the factor $n^{-1/2}$. Choose $0\le\psi\le1$ continuous, supported in $U$, with $`m=\int\psi\,d\mu_\alpha>0`$ by full support. Within the interval count, periodic points with orbit mean of $\psi$ at most $m/2$ number at most $e^{n(b(\alpha)-\delta)}$ for some $\delta>0$ and all sufficiently large $n$. If this failed, take uniform probabilities on these rotation-invariant sets along a subsequence approaching rate $b(\alpha)$, and take an invariant weak limit $\mu$. Its mean of $f$ equals $\alpha$, and its mean of $\psi$ is at most $m/2$. A finite partition of diameter below the expansivity constant with $\mu$-null boundaries separates the periodic points by their length-$`n`$ names, since these names repeat. The entropy of the name under each uniform law is exactly the logarithm of the set size. For fixed $j$, invariance and subadditivity bound its normalized entropy by the length-$`j`$ partition entropy divided by $j$, plus $O_j(1/n)$. Pass to the weak limit and then $j\to\infty$. This gives $h_\mu(T)\ge b(\alpha)$, contradicting uniqueness of $\mu_\alpha$. The interval count is rotation invariant, hence averaging the orbit means over the remaining points gives a fixed positive fraction of starts in $U$.

## Crossing a shrinking interval in a periodic cell

For each of the selected periodic points $z$, its energy starts at least $0.3$ below $\alpha n$ and ends at least $0.4$ above after translation by $v$. In $F_n$ coordinates this segment has direction $v_n=F_n v$, bounded above and bounded away from zero for large $n$ since $A^n v\to0$. Perturb the entire segment by $F_n^{-1}u$ with $u$ in a small fixed transversal disk perpendicular to $v_n$. By (3), both endpoint inequalities still hold with margins $0.2$. Each such perturbed segment therefore contains a point of energy exactly $\alpha n$. Equation (3) gives a ball of radius $c_y w$ in $F_n$ coordinates about that point lying in the target band.

A grid on the transversal with spacing $3c_y w$ gives at least $c_y' w^{1-d}$ balls with disjoint interiors (decrease the constants if $w$ is comparable to 1). Each contains at least a constant multiple of $w^d p/J_n$ lifted prime points by the small-box estimate. For different selected periodic centers all these balls lie within a uniformly bounded set in $F_n$ coordinates about their center images in $L$. The total torus multiplicity is bounded by a constant: including every lift of every periodic center gives a subset of $L$ in these coordinates, and only boundedly many elements of $L$ lie in any translate of a fixed bounded set. Thus each selected center contributes at least $c w p/J_n$ points to the count before division by this fixed multiplicity bound. Equations (2) and (4) prove the lower bound in (1).

## A power of the width in the upper count

For the upper bound at shrinking widths, choose a contracting conjugate of modulus $r<1$ and a real direction $v'$ in its real eigenspace or complex invariant plane so that $c_i=t_i(v')$ obey $c_0=1$ and $|c_i|\le r^i$. At a complex conjugate one takes the direction giving $c_i=\Re(z^i)$. On any line in this direction the energy is the sum of $\sin^2(\pi(t_i+c_i t))$ over the indexed sites. Its $k$-th derivative for $k\ge1$, after division by $(2\pi)^k/2$, is the cosine from site zero with a phase shift $k\pi/2$, up to sign and a remainder of size at most $r^k/(1-r^k)$. Choose $j$ with this remainder below $1/4$ at every order $k\ge j$. The two successive site-zero cosines at $j,j+1$ have maximum absolute value at least $1/\sqrt2$. Consequently at every line parameter one of the derivatives of these orders is bounded away from zero. All derivatives of orders one through $j+2$ are bounded uniformly in the line and $n$.

On a bounded line segment, subdivision into a fixed number of sufficiently short intervals therefore leaves on each interval one order $`k\in\{j,j+1\}`$ with $|g^{(k)}|\ge c_y>0$, where $g$ is the restricted energy. Its portion with $|g-\alpha n|\le C_y w$ has length $O_y(w^{1/k})$. Indeed if this portion has measure $m>0$, select $k+1$ of its points separated by at least $m/(3k)$ by deleting intervals of radius $m/(3k)$ about successive choices. The $k$-th divided difference there is $O_y(w/m^k)$ and equals $g^{(k)}(t)/k!$ at an intermediate point. This proves a bound $O_y(w^\eta)$ with $\eta=1/(j+1)$ on the portion of every bounded segment. In $F_n$ coordinates its direction is $F_n v'$, with norm bounded above and below, so Fubini gives the same volume bound in any translate of a fixed bounded cell.

Partition the cell into cubes of side $w$ on a fixed ambient grid, allowing intersecting boundary cubes. By (3), every cube meeting the target band lies in a band of width $C_y w$. Their total volume is therefore $O_y(w^\eta)$. Each cube has at most $C_y w^d p/J_n$ lifted prime points by Poisson summation. This improves the bound per periodic cell to $C_y w^\eta p/J_n$. Summing over the fixed interval of periodic centers in (2) proves the upper bound at shrinking widths.

## An exact width factor with a stable derivative weight

For the direction $v'$ from the upper count let $D_{v'} E_n$ denote the derivative on the cover. It is an explicitly weighted sine sum with coefficients $\pi c_i$, and is defined at each finite character by the torus inclusion. Under the hypotheses of (1), including the general width condition, one has
```math
  \sum_{\substack{h\in\Gamma_p\\ |E_n(h)-\alpha n|\le w/2}}
       |D_{v'}E_n(h)|^2
             \asymp_{y,\alpha} w\,\frac{p}{\sqrt n}e^{-n(H-b(\alpha))}.    \tag{5}
```

For the upper bound, take any bounded segment of a $v'$-line in the cell coordinates used above, and write $g(t)$ for its energy. Its first two derivatives are bounded uniformly. A continuous clipped linear function $G$ with derivative one on the enlarged band and zero elsewhere can be chosen with $0\le G\le C_y w$. Integration by parts bounds $\int 1_{\rm band}(g)|g'|^2$ by $C_y w$, from the endpoint terms $G(g)g'$ and the integral of $G(g)g''$. The same bound holds over a translate of a fixed bounded convex box by Fubini. The derivative weight is bounded and Lipschitz in $F_n$ coordinates, uniformly in the cell and in $n$, by (3) and $|c_i|\le1$. In each grid cube meeting the band it is therefore bounded by its average plus $C_y w$. All such cubes lie in a fixed bounded enlargement of the cell and in the enlarged band. Multiplying these bounds by the upper count per cube and summing gives $O_y(wp/J_n)$ weighted prime points per cell. Equation (2) supplies the number of cells.

For the lower bound use the fixed interval $[-0.04,-0.03]$ in (2). At a starting torus point sufficiently close to zero in its first $M$ observations, the function $g(t)=E_n(z+t v')$ on $0\le t\le1/8$ is strictly convex and satisfies $g(1/8)-g(0)>0.11$, uniformly for large $n$. Indeed at the zero orbit the gain is at least $\sin^2(\pi/8)>0.14$ from the first site. Its second derivative is $2\pi^2\sum_i c_i^2\cos(2\pi c_i t)$, at least $\pi^2$ on this interval. For other starts, the tails of the gain and of the second derivative are bounded by constants times $\sum_{i\ge M}|c_i|$ and $\sum_{i\ge M}c_i^2$, respectively, uniformly in $n$. Choose $M$ large and then the first $M$ phases sufficiently close to zero. The assertions persist for every transversal perturbation in a sufficiently small fixed disk in cell coordinates; one may ensure that the initial energy remains between $0.05$ and $0.02$ below $\alpha n$. At an exact crossing, convexity and $t\le1/8$ therefore give $g'(t)\ge 0.02/(1/8)$. By the uniform Lipschitz estimate, the derivative remains bounded away from zero throughout sufficiently small balls of radius $c_y w$ at each crossing. The periodic-start selection, disjoint transversal balls and prime lattice count in the proof of (1) now give the lower bound in (5).
