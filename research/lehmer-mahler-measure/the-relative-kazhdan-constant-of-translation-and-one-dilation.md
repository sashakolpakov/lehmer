# The relative Kazhdan constant of translation and one dilation

Let $`T`$ be translation by one and $`U`$ dilation by $`x\in\mathbb F_p^\times`$. For the group $`G=\mathbb F_p\rtimes\langle x\rangle`$, write $`\kappa(p,x)`$ for the infimum of $`\max(\|(T-I)v\|,\|(U-I)v\|)`$ over unit vectors in unitary representations on the orthogonal complement of their translation-fixed vectors. Write $`\lambda_{\rm aff}(p,x)`$ for the smallest eigenvalue on mean-zero functions on $`\mathbb F_p`$ of the normalized Laplacian for the four operations $`T,T^{-1},U,U^{-1}`$, counted with multiplicity. All unmarked logarithms are natural.

**Fixed algebraic multiplier.** Let $`P`$ be primitive, irreducible with positive leading coefficient and nonzero constant coefficient, and let a root $`\alpha`$ be nontorsion. Write $`H=\log M(P)`$. As primes admitting a nonzero root $`x`$ of $`P`$ tend to infinity, uniformly over all such roots,

```math
     (\log p)\,\kappa(p,x)\longrightarrow \pi H,\qquad
     (\log p)^2\,\lambda_{\rm aff}(p,x)\longrightarrow \frac{\pi^2H^2}{4}.
```

This includes integer, rational and nonintegral algebraic multipliers. For instance, for $`x=2`$ the first limit is $`\pi\log 2`$ through all odd primes.

**Varying multiplier.** Lehmer's conjecture is equivalent to the existence of $`c>0`$ such that for all sufficiently large primes and every multiplier of order at least $`(\log_2 p)^2`$,

```math
                         \kappa(p,x)\ge\frac{c}{\log p}.                 \tag{1}
```

The equivalence also holds if the bound is required on a density-one set of primes. The unconditional bound obtained here for the same multipliers is

```math
 \kappa(p,x)\gg\frac{1}{\log p}
                  \left(\frac{\log\log\log p}{\log\log p}\right)^3.    \tag{2}
```

A single positive constant in (1) remains open.

## Fourier orbits and the variational problem

Write $`e_p(b)=\exp(2\pi i b/p)`$. On Fourier characters of the translations, dilation permutes indices by $`\xi\mapsto x\xi`$ or its inverse according to convention. Orient the orbits so indices are $`\xi x^j`$. On each such orbit write $`b_j`$ for the norm of the component of a vector at its $`j`$th character, and put $`V_j=|e_p(\xi x^j)-1|^2`$. All indices on the orbit are cyclic. Translation energy is exactly $`\sum V_j b_j^2`$. Dilation energy is at least $`\sum(b_{j+1}-b_j)^2`$ by the reverse triangle inequality. Equality holds for nonnegative real coefficients in the Fourier basis of the permutation representation on $`\ell^2(\mathbb F_p)`$. Summing over the nonzero orbits covers every admissible representation, including arbitrary multiplicities. In the permutation representation the Laplacian form is one quarter of the sum of the two displacement squares.

## Long intervals with small translation displacement

We give a determinant bound used in both directions. Let $`z_0,\ldots,z_{n-1}`$ be the centered integer representatives of $`\xi x^j`$ for $`\xi\ne0`$. Suppose they satisfy an integer polynomial recurrence with nonzero endpoints and degree less than $`n/2`$ at every shift inside the interval. Extend the sequence bilaterally over the rationals by the recurrence. Let $`D`$ be its primitive minimal recurrence polynomial of degree $`r`$ and positive leading coefficient. It divides the given recurrence, and $`D(x)=0\bmod p`$ by reducing the recurrence at the first position. Set $`h=n-2r+1`$, let $`B`$ be the matrix with entries $`z_{i+j}`$ for $`0\le i,j<r`$, and let $`B_h`$ have entries $`z_{h+i+j}`$. Minimality makes $`B`$ invertible. Indeed a nonzero combination of its columns vanishing in all $`r`$ positions would give a shorter recurrence everywhere, by extending those zeros with $`D`$. Each mixed determinant of columns of $`B`$ and $`B_h`$ is divisible by $`p^{r-1}`$ since the columns reduce into one line modulo $`p`$. Thus

```math
       F_h(Y)=p^{1-r}\det(YB-B_h)\in\mathbb Z[Y],
       \qquad M(D)^h\le M(F_h).
```

For the second assertion, $`B_h=A^hB`$ for the companion matrix $`A`$ of the monic rational normalization of $`D`$. The primitive part of $`F_h`$ is the power resultant of $`D`$, up to sign. The resultant is primitive since $`X^h-Y`$ is monic in $`X`$ and cannot share a root over $`\mathbb F_\ell(Y)`$ with a nonzero reduction of $`D`$. Its roots are the $`h`$th powers of the roots of $`D`$, with multiplicity, and its leading coefficient has magnitude $`|\mathrm{lc}(D)|^h`$. This gives the inequality even for nonmonic $`D`$. [Details of the determinant argument](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#from-a-low-eigenvalue-to-a-bounded-recurrence).

Fix $`P`$ of degree $`d`$. Choose $`\eta_P>0`$ so small that $`\eta_P\sum_i|P_i|<1`$ and $`2\sqrt d\,\eta_P\le1`$. On a run with $`|z_j|\le\eta_Pp`$, the recurrence $`\sum P_i z_{j+i}=0`$ holds exactly since its value is divisible by $`p`$ and smaller in magnitude than $`p`$. For $`n>2d`$ the preceding argument gives $`D=P`$ by irreducibility. On $`|Y|=1`$ each column of $`YB-B_h`$ has norm at most $`2\sqrt d\,\eta_Pp`$. Hadamard's bound now gives $`M(P)^{n-2d+1}\le p`$. Consequently every orbit has sites with $`V_j\ge v_P>0`$, and consecutive such sites have cyclic distance at most

```math
                         L=\frac{\log p}{H}+O_P(1).                   \tag{3}
```

One may apply the argument to the periodic extension to exclude an orbit consisting entirely of small phases. The threshold can be taken to be $`v_P=4\sin^2(\pi\eta_P)`$.

## Constructing a nearly invariant vector on an interval of matching length

Set $`a=\mathrm{lc}(P)`$ and $`O_m=\sum_{j<m}\mathbb Z\alpha^j`$ for $`m\ge d`$. These lattices have $`[O_{m+1}:O_m]=a`$, since $`k\alpha^m\in O_m`$ requires $`a\mid k`$ by Gauss's lemma, and the shift of $`P`$ gives the converse. For large $`p`$, evaluation at $`x`$ is a well-defined surjection $`O_m\to\mathbb F_p`$ with kernel $`I_m`$ of index $`p`$. Every integral polynomial equality at $`\alpha`$ is divisible by $`P`$ in $`\mathbb Z[X]`$. Under the trace pairing the dual lattice $`I_m^\vee`$ has Minkowski covolume $`\asymp_P a^m/p`$, and $`I_m^\vee/O_m^\vee`$ parametrizes the additive characters modulo $`I_m`$.

For a field embedding $`\sigma`$ put $`w_\sigma=(\sum_{j<m}|\sigma\alpha|^{2j})^{1/2}`$, and let $`u`$ be the number of conjugates on the unit circle. Over all $`d`$ embeddings,

```math
              a^m\prod_\sigma w_\sigma\asymp_P e^{mH}m^{u/2}.
```

Minkowski's theorem on a box of real intervals and complex disks with radii $`R/w_\sigma`$ gives $`0\ne\gamma\in I_m^\vee`$ for $`R=c_P(e^{mH}m^{u/2}/p)^{1/d}`$ with a sufficiently large fixed $`c_P`$. By Cauchy–Schwarz, $`\sum_{j<m}|{\rm Tr}(\gamma\alpha^j)|^2\le d^2 R^2`$. Take

```math
         m=\left\lfloor\frac{\log p-A_P\log\log p}{H}\right\rfloor,
                     \qquad A_P>d+u/2+1 .
```

Then $`R=o(1/\log p)`$. The element supplies a nontrivial character since, if its first $`d`$ traces were integers, they would all be zero and the nondegenerate trace pairing would give $`\gamma=0`$. Thus on the resulting Fourier interval every translation displacement is $`o(1/\log p)`$. Its sites are distinct for all large $`p`$. Indeed for $`q=\mathrm{ord}_p(x)`$, the nonzero integer $`{\rm Res}(P,X^q-1)`$ is divisible by $`p`$ and has magnitude at most $`2^d M(P)^q`$. In particular $`q>m+1`$.

On these $`m`$ characters take coefficients proportional to $`\sin(\pi(j+1)/(m+1))`$, zero elsewhere, with total squared norm one. The translation displacement is $`o(1/\log p)`$ and the dilation displacement is $`2\sin(\pi/(2(m+1)))`$. This proves both stated fixed-multiplier upper bounds.

## The matching lower constant

It suffices to consider unit vectors for which each displacement is $`O_P(1/L)`$, by the upper bounds. The sum of $`b_j^2`$ over the sites with $`V_j\ge v_P`$ is then $`O_P(L^{-2})`$. On each orbit linearly interpolate the values of $`b_j`$ between consecutive such sites, calling the interpolation $`g`$. By convexity of the square and (3), its total squared norm is $`O_P(L^{-1})`$. The gradient of $`b-g`$ is orthogonal to the gradient of $`g`$ on each segment since the latter gradient is constant and the former has sum zero. The residual vanishes at both ends. The first Dirichlet eigenvalue for a path of length $`l`$ edges is $`4\sin^2(\pi/(2l))`$ for $`l\ge2`$. Segments of one edge have zero residual. Summing the path inequalities and using $`\|b-g\|\ge1-o(1)`$ gives

```math
                     \|(U-I)v\|\ge \frac{\pi-o(1)}{L}.
```

All bounds are uniform over the roots of this fixed polynomial. This completes both sharp limits. For a related longest-interval argument in a random one-dimensional potential see [Bishop and Wehr](https://doi.org/10.1007/s10955-012-0480-3).

## Uniform asymptotics in growing degree

Fix $`1<m_0<2`$. Let $`P=P_p`$ be any monic irreducible nontorsion unit polynomial with $`M(P)\le m_0`$, $`P(x)=0\bmod p`$ and degree $`d`$ satisfying

```math
                    d=o\!\left(\frac{\log p}{\log\log p}\right).
```

Both fixed-multiplier formulas continue to hold **with relative error tending to zero**, including when $`H=\log M(P)`$ tends to zero. More explicitly, $`\kappa(p,x)\log p/(\pi H)\to1`$ and $`4\lambda_{\rm aff}(p,x)(\log p)^2/(\pi^2H^2)\to1`$ along every such sequence. The restriction on the degree is essential to the estimates below.

Put $`L_0=(\log p)/H`$. Dobrowolski gives $`\log L_0=O(\log\log p)`$. For the upper bound, the covolume of the trace dual of the unit order in real and complex coordinates is at most one, since it equals $`2^{-r_2}/\sqrt{|\mathrm{disc}(P)|}`$ for the usual unscaled real and complex coordinates, where $`r_2`$ counts complex pairs. Indeed the ordinary lattice has covolume $`2^{-r_2}\sqrt{|\mathrm{disc}(P)|}`$, and the trace form has real determinant of magnitude $`4^{r_2}`$. Passing to the dual of an index-$`p`$ ideal divides its covolume by $`p`$. Also $`\prod_\sigma w_\sigma\le m^{d/2}e^{mH}`$. In the box argument we may therefore use $`R=2\sqrt m\,(e^{mH}/p)^{1/d}`$, since the interval and disk volume factors are at least one. Choose

```math
                m=\left\lfloor\frac{\log p-5d\log(2dL_0)}{H}\right\rfloor .
```

Then $`m/L_0\to1`$, $`dR=o(1/L_0)`$ and $`q>m+1`$ by the power resultant. The sine vector gives the required upper constants uniformly.

For the lower bound choose $`k=\lceil A_{m_0}d\log(2d)\rceil`$. The number of distinct binary sums of $`1,\alpha,\ldots,\alpha^{k-1}`$ is at most $`(Ck)^d e^{kH}`$ for an absolute $`C`$. Each conjugate has magnitude at most $`k\max(1,|\sigma\alpha|)^k`$ on these sums. Partition the resulting box into real coordinate intervals of length $`1/4`$. Distinct algebraic integers in one cell would have a nonzero norm of absolute value smaller than one. Taking $`A_{m_0}`$ sufficiently large makes this count smaller than $`2^k`$. Thus some nonzero ternary polynomial $`Q`$ of degree at most $`k`$ vanishes at $`\alpha`$. Trim its initial zeros and fix its sign to make it monic. Here $`k=o(\log p)`$.

Take $`L=\lceil L_0\rceil+2k+2`$. We claim that every length-$`L`$ interval on each nonzero Fourier orbit has $`\sum V_j\ge 1/(k+1)`$ for all sufficiently large primes along the sequence. Suppose $`S=\sum(z_j/p)^2\le1/(4(k+1))`$. Cauchy–Schwarz lifts $`Q`$ to an exact recurrence as in (4). Its minimal polynomial $`D`$ divides $`Q`$ and has a factor $`A`$ vanishing at $`x`$ modulo $`p`$. Writing $`r=\deg D`$, the stronger bound in (5) gives

```math
        1\le M(D)^{L-2r+1}\le p(k+1)^{-r/2},
             \qquad r\le\frac{2\log p}{\log(k+1)} .
```

The two factors $`P,A`$ of $`Q`$ must coincide. In fact, for distinct factors, with $`j=\deg A\le r`$, the resultant estimate is

```math
       \log|{\rm Res}(P,A)|\ll_{m_0} k+d\log(2k)+\sqrt{dj}\log(2k).
```

The right hand side is $`o(\log p)`$ by the rank bound and $`d\log(2k)=o(\log p)`$, whereas their common root modulo $`p`$ forces the nonzero resultant to be divisible by $`p`$. Thus $`M(D)\ge M(P)`$, contradicting $`L-2r+1>L_0`$. The phase inequality following (5) proves the claimed potential bound. [Proof of the factor separation estimate](separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md).

A lower bound on the *total* potential in each window is enough for the sharp Dirichlet constant. Set $`\delta=1/(k+1)`$ and $`b=\lceil L(\delta L)^{-1/3}\rceil`$. Then $`b=o(L)`$ and $`\delta b\to\infty`$. Also $`q\ge(1-o(1))L`$, so each orbit can be divided into consecutive cells of lengths between $`b`$ and $`2b`$. Mark a cell when its potential sum is at least $`\delta b/(4L)`$. An interval of length $`L`$ meets at most $`L/b+2`$ cells, counting periodically. If they were all unmarked their total mass would be less than $`\delta`$. Thus every such interval meets a marked cell. Select a site of smallest amplitude $`b_j`$ in each marked cell. Successive selected sites have distance at most $`L+4b+2`$. For a unit vector with both displacements $`O(1/L)`$,

```math
       \sum_{\rm selected} b_j^2
          \le \frac{4L}{\delta b}\sum_j V_j b_j^2
          =O\!\left(\frac{1}{\delta bL}\right).
```

Interpolating through those sites produces a vector of squared norm $`O(1/(\delta b))=o(1)`$. The same Dirichlet argument on segments now gives dilation displacement at least $`(\pi-o(1))/L`$, which proves both lower constants. The restriction to nearly minimizing vectors is justified by the uniform upper bounds.

## Uniform control when the multiplier varies

Let $`r_0=\lceil\log_2 p\rceil`$. Two of the $`2^{r_0+1}`$ binary coefficient strings have the same value at $`x`$, giving a ternary recurrence polynomial $`Q`$ of degree at most $`r_0`$ modulo $`p`$. Remove its initial power of $`X`$. If a window of length $`n>2r_0`$ satisfies

```math
            S=\sum_{j\lt n}(z_j/p)^2\le \frac{1}{4(r_0+1)},             \tag{4}
```

then for every interior shift $`|\sum Q_i z_{j+i}|\le p\sqrt{(r_0+1)S}<p`$. Hence the recurrence holds over the integers and its minimal polynomial $`D`$ has degree $`r\le r_0`$. The two column segments in the determinant bound each have norm at most $`p\sqrt S`$. For $`|Y|=1`$ this gives the degree-uniform bound

```math
                   M(D)^{n-2r+1}\le p(2\sqrt S)^r\le p.             \tag{5}
```

For all sufficiently large $`p`$ with $`q\ge(\log_2p)^2`$, no cyclotomic polynomial of degree at most $`r_0`$ can vanish at $`x`$. If $`\Phi_k(x)=0\bmod p`$ then $`q\mid k`$ and $`\varphi(q)\le\varphi(k)`$. The elementary estimate $`\varphi(q)\gg q/\log\log(3q)`$ gives $`\varphi(q)>r_0`$ in this range. Some irreducible factor of $`D`$ vanishes at $`x`$, so $`D`$ has a nontorsion factor with nonzero constant coefficient.

Under Lehmer's conjecture there is $`h>0`$ with $`\log M(D)\ge h`$ for every such $`D`$. Take $`n=\lceil 2r_0+2\log(p)/h\rceil`$. By (5), (4) is impossible for every nonzero character on every translated window. Unconditionally Dobrowolski's bound gives the same conclusion with
$`h=c(\log\log r_0/\log r_0)^3`$ for sufficiently small absolute $`c>0`$ and large $`p`$. For a nonmonic factor or a nonunit irreducible algebraic integer the measure is at least two. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401).

In both cases $`q\ge n`$ for all large $`p`$. Partition each orbit into disjoint blocks with lengths from $`n`$ to $`2n`$. On each block $`\sum V_j\gg1/r_0`$ by the failure of (4) and $`|e^{2\pi i t}-1|\ge4\|t\|_{\mathbb R/\mathbb Z}`$. Write $`B_*=\max b_j`$ on that block. If some $`b_j\le B_*/2`$, Cauchy–Schwarz bounds the gradient energy from below by $`B_*^2/(8n)`$. Otherwise the translation energy is $`\gg B_*^2/r_0`$. In either event the sum of energies is at least an absolute constant times the block's squared norm divided by $`n^2`$. Summing yields $`\kappa\gg1/n`$. These are (1) under Lehmer and (2) unconditionally.

Conversely, fix any nontorsion algebraic unit. Its polynomial splits completely at a positive density of primes. The primes in $`[Y,2Y]`$ supporting a root of order at most $`(\log_2(2Y))^2`$ divide a product of nonzero power resultants whose logarithm is $`O_P((\log Y)^4)`$, so they have density zero. Along the remaining splitting primes the fixed-multiplier limit and (1) give $`\log M(P)\ge c/\pi`$. This proves the converse even with the stated density-one exception. Nonunits already have measure at least two.

The threshold in (1) therefore has the same quantifiers as the finite-window question whether $`E(C)=0`$ for some fixed $`C`$. The proof uses the two affine generators themselves. A bound independent of $`p`$ would fail even for dilation by two, and allowing arbitrary growth in the length of a word in the dilation would lose the fixed logarithmic window. [Finite-window classification](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md). [Almost-invariant vectors on Fourier intervals](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#relative-displacement-in-the-affine-group). [Breuillard and Varjú, Section 2, on the directed affine recursion](https://arxiv.org/pdf/1909.09053#page=7).

For a fixed algebraic unit the characteristic-zero affine group $`\mathbb Z[\alpha,\alpha^{-1}]\rtimes\mathbb Z`$ is solvable. The classical relative property (T) example has a linear part $`\mathrm{SL}_2(\mathbb Z)`$ acting on two translation coordinates. In its finite-field action a transverse shear moves the nonzero characters of a chosen Fourier line onto a disjoint set. A unit vector supported on those characters has displacement equal to the square root of two. That shear is absent from the present one-dilation action. The scale in (1) comes directly from the action of the two specified generators. [Relative property (T) for linear groups](https://aif.centre-mersenne.org/articles/10.5802/aif.2227/).

At every large prime and each fixed $`\epsilon>0`$, outside a set of at most $`p^\epsilon`$ multipliers one can already prove $`\kappa(p,x)\asymp_\epsilon(\log\log p)/\log p`$. In particular only $`p^{o(1)}`$ multipliers can satisfy $`\kappa(p,x)\le A/\log p`$ for any fixed $`A>0`$. The uniform criterion still tests the least displacement among all high-order multipliers. [Counting the exceptional multipliers](how-often-is-an-affine-almost-invariant-vector-exceptionally-stable.md).
