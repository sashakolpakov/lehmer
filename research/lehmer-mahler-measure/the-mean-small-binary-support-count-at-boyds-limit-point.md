# Many different sources of small binary sums below the plastic number

Let $`N_p(C,\delta)`$ count the multipliers in $`\mathbb F_p^\times`$ of order at least $`(\log_2p)^2`$ with at most $`p^\delta`$ binary sums on the first $`\lceil C\log p\rceil`$ powers. Consider Boyd and Mossinghoff's polynomial

```math
       F(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y ,
       \qquad M(F)=1.255433866\ldots .
```

For every fixed $`C>0`$ and $`\delta>C\log M(F)`$, the dyadic prime mean of $`N_p(C,\delta)/\log p`$ tends to infinity, even after omitting any prescribed set of primes of relative density zero. This lowers the threshold for mean divergence from the plastic number. The [Coxeter theorem](when-the-mean-number-of-small-binary-supports-exceeds-log-p.md) gives convergence to infinity in prime density above the plastic threshold. Here contributions to the mean come from at least a constant times $`D^2`$ different multiplicative lines represented in degrees at most $`4D`$. A uniform bound for all multipliers at some smaller positive exponent is open. [Boyd and Mossinghoff, *Small Limit Points of Mahler’s Measure*](https://doi.org/10.1080/10586458.2005.10128936).

## Quadratically many multiplicative lines of bounded degree

Take positive coprime integers $`a,b`$ in $`[D/2,D]`$. There are $`\gg D^2`$ such pairs by Möbius inversion. Each $`F(T^a,T^b)`$ is monic of degree $`2a+2b`$ and constant term one. Uniformly as $`D\to\infty`$, its logarithmic Mahler measure tends to $`m(F)=\log M(F)>0`$ by the Boyd–Lawton theorem. Indeed the shortest nonzero integer relation on $`(a,b)`$ in maximum norm has size $`\max(a,b)`$. Hence each polynomial has a nontorsion unit root $`\alpha`$ whose minimal polynomial has logarithmic measure at most $`m(F)+o(1)`$. This uses any nontorsion irreducible factor and requires no irreducibility of the specialization. [Boyd–Lawton theorem, statement with integer relations](https://dms.umontreal.ca/~mlalin/Boyd-Lawton-gen-fv.pdf#page=1).

Identify two nontorsion algebraic numbers when, after conjugating one, two nonzero integer powers agree up to a root of unity. For a fixed $`\theta`$, let $`\Gamma_\theta`$ consist of all numbers some positive power of which is an integral power of $`\theta`$ up to torsion. An equivalence class consists of the nontorsion elements of the conjugates of this division group. There is a constant $`K_F`$, independent of $`\theta`$, such that one class contributes roots to at most $`K_F`$ different positive coprime pairs $`(a,b)`$.

To see this, conjugate each selected root into the same $`\Gamma_\theta`$. The equation has rational coefficients, so $`(\alpha^a,\alpha^b)`$ still belongs to $`F=0`$. The curve in the torus is absolutely irreducible and is not a translate of a subtorus. In fact the three coefficients in $`Y`$ are coprime and the quadratic discriminant $`X^4-2X^3-5X^2-2X+1`$ has four simple roots, since after division by $`X^2`$ it is $`(X+X^{-1}-1)^2-8`$. Its support is not collinear. Evertse's uniform bound on the intersection of a curve with the division group of a rank-two subgroup applies to $`\Gamma_\theta^2`$. Every coset contained in this curve has dimension zero. The resulting number of points is bounded solely in terms of the degree of $`F`$ and rank two. A point $`(z,w)=(\alpha^a,\alpha^b)`$ with $`\alpha`$ nontorsion determines its slope: $`z^{b'}=w^{a'}`$ forces $`ab'=ba'`$. Positive coprimality therefore determines $`(a,b)`$. This proves the asserted uniform bound. [Evertse, *Points on subvarieties of tori*, Corollary 1.4](https://pub.math.leidenuniv.nl/~evertsejh/00-torus.pdf#page=4).

Select one root on each of the resulting $`\gg_F D^2`$ lines. Replace it by a primitive unit $`\eta`$ on the same line such that its minimal polynomial $`P`$ has $`P(T^j)`$ irreducible for every positive $`j`$. The replacement stays in its root field, has degree $`d\le4D`$, and does not increase the Mahler measure. This follows by dividing the original class in the unit group modulo roots of unity by its content and applying the binomial criterion. Distinct selected lines therefore give distinct dilated polynomials even if their exponents and degrees vary. [Primitive-unit argument](binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents).

## A uniform binary bound and its prime mean

For any one source of degree $`d`$ and logarithmic measure $`H`$, the number $`s_k`$ of binary sums of its first $`k`$ powers satisfies, with an absolute constant $`c_1`$,

```math
                      s_k\le[c_1(1+k)]^d e^{kH}.                       \qquad (1)
```

For $`k\ge1`$, divide the coordinates in the Minkowski embedding by $`R_\sigma=\max(1,|\sigma\eta|)^{k-1}`$. Each normalized absolute coordinate is at most $`k`$. Any two distinct values have nonzero integral norm of their difference. Since $`\prod_\sigma R_\sigma=e^{(k-1)H}`$, their normalized maximum complex-modulus distance is at least $`e^{-(k-1)H/d}`$. Cubes of side one third of this distance in real coordinates each contain at most one value, proving (1). The empty word is immediate.

Choose $`h`$ strictly between $`m(F)`$ and $`\delta/C`$. For sufficiently large $`D`$ all the selected primitive sources have $`H\le h`$. For a sufficiently small fixed $`c_2=c_2(C,\delta,h)>0`$ take

```math
                   B_D=\left\lfloor
                        \frac{c_2\log X}{D\log(2D)}
                          \right\rfloor .
```

At a prime in $`[X,2X]`$, take any root $`y`$ of $`P(T^j)`$ with $`j\le B_D`$. The positions in each residue class modulo $`j`$ contribute a scalar multiple of a binary sum on $`k=\lfloor n/j\rfloor`$ or $`k+1`$ powers of $`y^j`$, where $`n=\lceil C\log p\rceil`$. Reduction and (1) give

```math
             \log |S_n(y)|\le nH+
                    dj\log[c_1(2+n/j)]\le \delta\log p .
```

For the last inequality, $`j\log[c_1(2+n/j)]`$ increases with $`j`$. At $`B_D`$ its contribution divided by $`\log X`$ is $`O_C(c_2[1+\log(1/c_2)])`$ uniformly for large $`D`$ and $`B_D\ge1`$, using $`d\le4D`$. Take $`c_2`$ small compared with $`\delta-Ch`$.

For each fixed $`D`$ these sources form a finite family. By the [exact prime-mean theorem](the-exact-prime-mean-of-binary-power-preimages.md), each contributes $`(1+o_D(1))B_D`$ distinct eligible preimages in prime mean, with the same leading term after any density-zero deletion. The sets from different lines are disjoint off a negligible set of primes, by the nonzero pairwise resultants of their dilations. Thus

```math
 \liminf_{X\to\infty}
 \frac1{\pi(2X)-\pi(X)}
   \sum_{\substack{X\lt p\le2X\\p\notin\mathcal E}}
                   \frac{N_p(C,\delta)}{\log p}
                         \gg_{F,C,\delta}\frac D{\log(2D)} .
```

The implied constant is independent of $`D`$. Letting $`D`$ increase proves divergence. For each fixed $`L`$ the same construction gives a positive lower proportion of primes with $`N_p(C,\delta)>L\log p`$. Choose $`D`$ so the finite-family mean exceeds $`2L`$ after normalization. This finite family is uniformly integrable by the exact prime-mean theorem, so a positive lower proportion must supply values above $`L`$. The proportion obtained here can depend on $`L`$.

## A lower bound when the family grows with the prime range

Keeping all primes in the dyad gives a rate. For every fixed $`\delta>Cm(F)`$ and large $`X`$,

```math
    \mathbb E_{X\lt p\le2X}\frac{N_p(C,\delta)}{\log p}
          \gg_{F,C,\delta}\frac{\log\log X}{\log\log\log X}.           \qquad (2)
```

Here use the original nontorsion roots $`\alpha`$ on the distinct lines. First we improve the binary block bound for these specializations. In the discrete module $`\mathbb Z[U^{\pm1},V^{\pm1}]/(F)`$, the log count of binary sums of monomials over an $`R`$ by $`R`$ square is at most $`(m(F)+\epsilon)R^2`$ for all sufficiently large $`R`$. Indeed this count is the finite-set trajectory of $`\{0,1\}`$ under the two shifts. Its limiting normalized log size along the squares is bounded by the algebraic action entropy. The bridge theorem identifies that entropy with the topological entropy of the dual principal action, which is $`m(F)`$. Fix such an $`R`$. [Entropy bridge theorem and finite-set definition](https://arxiv.org/pdf/2302.07174#page=4). [Lind, Schmidt and Ward, Theorem 3.1](https://sites.math.washington.edu/~lind/Papers/MahlerMeasure.pdf).

Write each integer $`0\le j<k`$ uniquely as $`j=ai+bv`$ with $`0\le v<a`$ and $`i\in\mathbb Z`$. These lattice sites lie in a parallelogram of area $`k`$ and perimeter $`O(D+k/D)`$, since $`D/2\le a,b\le D`$. Tile the plane by $`R`$ by $`R`$ lattice squares, retaining the full squares inside the set. At most $`O(R(D+k/D)+R^2)`$ sites lie in the remaining boundary strip. Evaluation at $`U=\alpha^a,V=\alpha^b`$ is defined on the module. Hence each full square contributes at most the fixed square count to the support of these $`k`$ binary powers of $`\alpha`$. Its location just multiplies its values by a nonzero scalar. Supply one free binary digit per remaining site. For all sufficiently large $`D`$ and $`k\ge K D`$, choosing $`K=K(F,\epsilon)`$ large enough yields $`\log|S_k(\alpha)|\le k(m(F)+2\epsilon)`$. Fix $`\epsilon`$ so that $`C(m(F)+2\epsilon)<\delta`$. Grouping positions modulo the exponent as above now works throughout $`j\le B=\lfloor c_3\log X/D\rfloor`$ for a suitable fixed $`c_3>0`$.

For the required uniform prime estimate take $`D=\lfloor c_4\log\log X/\log\log\log X\rfloor`$, for a sufficiently small absolute constant $`c_4>0`$ (the coefficient height of $`F`$ is fixed). Let $`P`$ be a selected minimal polynomial, $`d\le4D`$, and let $`Z_m(p)`$ be the number of roots of $`P(T^m)`$ modulo $`p`$. Write $`\nu_m\ge1`$ for its number of irreducible factors over $`\mathbb Q`$. For $`m\le D^2`$ and primes $`q\le Q_0=(4D^3)^2`$ we have uniformly, with $`K_i`$ the individual root fields,

```math
 \mathbb E_X Z_m=\nu_m+O((\log X)^{-2}),\qquad
 \mathbb E_X[Z_m\mathbf1_{q\mid p-1}]
      =\sum_{i=1}^{\nu_m}
           \frac{[K_i\cap\mathbb Q(\zeta_q):\mathbb Q]}{q-1}
             +O((\log X)^{-2}).                                       \qquad (3)
```

For clarity, the Galois field obtained by splitting $`P(T^m)`$ and adjoining $`\zeta_q`$ has degree $`g\le d!\varphi(m)m^d(q-1)`$. Its ramification lies over the prime divisors of $`mq\,\mathrm{disc}(P)`$, because $`P(0)=\pm1`$ and the derivative gives the discriminant of $`P(T^m)`$. From the bounded measure, the Vandermonde estimate gives $`\log|\mathrm{disc}(P)|=O(d\log(2d))`$. The local different bound in a Galois field of degree $`g`$ bounds its root discriminant by $`g\prod_{r\ {\rm ramified}}r`$. Thus $`g`$, the root discriminant, and the logarithmic discriminant are all at most $`(\log X)^{1/8}`$ on taking $`c_4`$ small. Effective Chebotarev on the dyad applies since $`g(\log|\Delta|)^2=o(\log X)`$. Stark's exceptional-zero estimate gives $`1-\beta\gg1/\max(|\Delta|^{1/g},\log|\Delta|)`$. Both the exceptional term and the remaining error are smaller than any fixed negative power of $`\log X`$ relative to the dyadic prime count, even after summing over conjugacy classes and weighting by at most $`dm`$ fixed points. The class means in (3) follow by counting orbits. In the cyclotomic kernel the embeddings of $`K_i`$ have $`[K_i\cap\mathbb Q(\zeta_q):\mathbb Q]`$ orbits. [Effective Chebotarev and exceptional-zero bound, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6). [Root-discriminant estimate](how-many-exceptional-multipliers-come-from-power-preimages.md#many-branches-at-the-same-prime).

Take $`z=(\log(3D))^2`$ and $`V_z=\prod_{q\le z}(1-1/q)`$. Use exponents $`j=mk\le B`$ where $`m\le D^2`$ has all prime factors at most $`z`$, and $`k`$ has none of those factors and is coprime to $`p-1`$. This decomposition is unique. For every such $`k`$, the $`k`$th power permutes the field's nonzero residues, so $`j`$ contributes exactly $`Z_m(p)`$ roots. The fixed divisibility sieve for $`k\le B/m`$ leaves $`V_z B/m+O(2^{\pi(z)})`$ integers after sieving to $`z`$. The error is $`o(V_z B/m)`$ uniformly in $`m`$ at these parameter choices. Larger prime factors of $`p-1`$ remove at most $`(B/m)\sum_{z<q\le B,\ q\mid p-1}1/q`$.

In prime mean weighted by $`Z_m`$, this last reciprocal sum is $`o(\nu_m V_z)`$. For $`q\le Q_0`$ use (3). For each $`K_i`$ the nontrivial intersection degrees at distinct prime conductors have product dividing $`[K_i:\mathbb Q]\le4D^3`$, since the corresponding cyclotomic fields are jointly linearly disjoint. Thus only $`O(\log D)`$ such primes can occur. The excess they cost is $`O(\log D/z)`$ per root field. The trivial intersections cost $`O(1/z)`$. For $`Q_0<q\le B`$, Brun–Titchmarsh gives $`\mathbb E_X\mathbf1_{q\mid p-1}\ll1/(q-1)`$, and $`Z_m\le4D^3`$ gives total cost $`O(D^3/Q_0)`$. All are $`o(V_z)`$ since $`V_z\gg1/\log z`$. [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708).

Consequently the mean root count from the retained $`j`$ is at least $`(1-o(1))B`$ per source. Indeed the weights $`V_z/m`$ over all positive $`z`$-smooth $`m`$ sum to one. Their expected $`\log m`$ is $`\sum_{q\le z}\log q/(q-1)=O(\log z)`$, so the omitted $`m>D^2`$ have mass $`o(1)`$. We used only $`\nu_m\ge1`$.

There are $`\gg_F D^2`$ sources. Their dilations at distinct $`j`$ are pairwise coprime over $`\mathbb Q`$, even if individual dilations factor. Across distinct lines this follows from the choice of the sources. For two exponents of a single source, equality of two positive powers of one root with conjugates of that source would give $`j_1h(y)=j_2h(y)`$ with $`h(y)>0`$. The number of pairs of dilations, their degrees, and the logarithms of their nonzero resultants are all bounded by fixed powers of $`\log X`$, by the degree and measure bounds and the Sylvester determinant. The order test costs only a further fixed power of $`\log X`$ primes, by the same estimate with $`T^i-1`$ for $`i\le(\log_2(2X))^2`$ at the source. At any discarded prime the total number of roots counted with multiplicity over all sources and exponents is likewise bounded by a fixed power of $`\log X`$. Thus these omissions are negligible in mean. Summing the lower bounds gives $`\gg_F D^2B`$ distinct eligible small-support multipliers in mean and proves (2). This growing-family argument asserts the displayed rate before any arbitrary deletion of primes.

## Locating the threshold

For $`x=e^{i\theta}`$ set $`u=2|\cos(\theta/2)|`$. Rotating the $`Y`$ variable on its circle and applying Jensen's formula to the reciprocal quadratic give the following integral. The mean of the leading log modulus $`\log|1+x|`$ is zero.

```math
 m(F)=\frac1\pi\int_0^{\sqrt2-1}
      \frac{\mathrm{arcosh}((1-u^2)/(2u))}
           {\sqrt{1-u^2/4}}\,du .
```

In particular $`m(F)>0`$. The positive logarithm in the integrand is at most $`-\log u`$, since $`\mathrm{arcosh}(v)\le\log(2v)`$ for $`v\ge1`$. With $`a=\sqrt2-1`$ this gives $`m(F)\le a(1-\log a)/(\pi\sqrt{1-a^2/4})<19/70<\log(33/25)`$. For the strict numerical bounds use $`a<5/12`$, $`\sqrt{1-(5/12)^2/4}>35/36`$, $`\pi>3`$, $`\log(12/5)<9/10`$ and $`\log(33/25)\ge8/29`$ by the elementary logarithm inequality. The root of $`T^3-T-1`$ exceeds $`33/25`$. The theorem uses the exact integral for its threshold. The quoted decimal is the published numerical evaluation.
