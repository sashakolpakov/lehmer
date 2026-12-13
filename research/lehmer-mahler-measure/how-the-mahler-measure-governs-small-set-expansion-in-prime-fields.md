# How the Mahler measure governs small-set expansion in prime fields

Fix a nontorsion algebraic unit $`\alpha`$, its monic minimal polynomial $`P`$ of degree $`d`$, and $`H=\log M(P)>0`$. Let $`p`$ be any prime for which $`P`$ has a root $`a\in\mathbb F_p`$. For $`n=\lfloor\kappa\log p\rfloor`$, $`\kappa>0`$ fixed, form the undirected additive Cayley multigraph on $`\mathbb F_p`$ with the $`2n`$ labeled steps $`\pm a^j`$, $`0\le j<n`$. All logarithms here are natural. Use its normalized Laplacian $`L`$ and, for nonempty $`S`$, its conductance $`\Phi(S)=|\partial S|/(2n|S|)`$, counting steps with multiplicity.

Put $`r=\kappa H`$. For every $`0<\eta<\min(1,r)`$ there exists $`b=b(P,\kappa,\eta)>0`$ such that every sufficiently large such prime, every reduction root $`a`$, and every $`S`$ of size at most $`p^\eta`$ satisfy $`\Phi(S)\ge b`$. Conversely, for $`r<\eta<1`$, every sufficiently large such prime and every reduction root have a nonempty $`S`$ of size at most $`p^\eta`$ with $`\Phi(S)\le p^{-(\eta-r)/(3d)}`$. Thus the critical exponent for expansion of small sets is exactly $`\min(1,r)`$. The conductance at the critical exponent itself remains undetermined.

There is a numerical spectral observable at the same threshold. Write $`\mathcal H_p(t)=p^{-1}\mathop{\mathrm{Tr}}e^{-tnL}`$. At the single time parameter $`t_p=(\log\log p)^2`$ one has

```math
 -\log\mathcal H_p(t_p)=\min(nH,\log p)+O_{P,\kappa}(\log\log p).       \tag{1}
```

Both statements apply to every fixed signature, including Salem inputs. Uniformity over reduction primes and their roots here is for a fixed $`P`$. A lower bound for the critical exponent independent of the nontorsion unit $`\alpha`$ is equivalent to Lehmer's conjecture. Breuillard and Varjú's finite-field reformulation quantifies over the multipliers of high multiplicative order in the field itself. [Breuillard–Varjú, Theorems 3 and 4](https://doi.org/10.19086/da.8306).

## Two-sided comparison for finite abelian groups

Let $`g_1,\ldots,g_n`$ be any elements of a finite abelian group $`G`$. Write $`C`$ for the probability that two independent uniform subsets of the list give the same sum. Let $`L`$ be the normalized Laplacian with steps $`\pm g_j`$ and $`\mathcal H(t)=|G|^{-1}\mathop{\mathrm{Tr}}e^{-tnL}`$. For $`t\ge1/2`$ one has

```math
 C\le\mathcal H(1/2),\qquad
 C^{2t}\le \mathcal H(t)\le (1+e^{-2t})^n C.                           \tag{2}
```

For a uniform random character $`\chi`$, write $`\chi(g_j)=e^{i\theta_j}`$, $`y_j=1-\cos\theta_j`$, and $`f_j=1-y_j/2`$. Character orthogonality gives $`C=\mathbb E\prod_j f_j`$, while Fourier diagonalization gives $`nL`$ eigenvalues $`\sum_j y_j`$. Since $`f_j\le e^{-y_j/2}`$, the first bound follows. Jensen gives the second from $`\mathbb E e^{-t\sum y_j}\ge(\mathbb E\prod f_j)^{2t}`$.

For the upper bound take $`q=e^{-2t}`$. Convexity along $`0\le y\le2`$ gives $`e^{-ty}\le q+(1-q)(1-y/2)`$. Expand the product by retaining each index with independent probability $`1-q`$. For each retained set $`I`$, its collision $`C_I`$ satisfies $`C\ge C_I C_{I^c}`$ because independent collisions in the two complementary sets suffice. Also $`C_{I^c}\ge 2^{-|I^c|}`$ by identical words. Averaging $`C_I\le 2^{|I^c|}C`$ proves (2).

In particular a fixed exponential upper bound on $`C`$ along a family with increasing $`n`$ is equivalent to one on $`\mathcal H(t)`$ at any fixed $`t>0`$, allowing the exponents to differ. Given a cube saving $`e^{-cn}`$, first take $`T`$ so large that $`\log(1+e^{-2T})<c/2`$. For $`0<t<T`$ use $`\mathcal H(t)\le\mathcal H(T)^{t/T}`$ by concavity. In the reverse direction use (2), or monotonicity if $`t<1/2`$.

## An ordinary Gaussian comparison with one scalar digit

For $`t>0`$, let $`v=4t/\pi^2`$ and let $`U`$ have integer probabilities proportional to $`e^{-k^2/(2v)}`$. Its characteristic function $`\psi_v`$ satisfies, on $`-\pi\le\theta\le\pi`$,

```math
 e^{-t(1-\cos\theta)}\le e^{-v\theta^2/2}\le\psi_v(\theta).           \tag{3}
```

The first inequality uses $`1-\cos\theta\ge2\theta^2/\pi^2`$. For the second, the Poisson formula expresses $`\psi_v`$ as a normalized sum of translates of the Gaussian in frequency space. Factoring out $`e^{-v\theta^2/2}`$ and pairing opposite translation indices leaves hyperbolic cosine factors at least one. The same formula for a translated Gaussian in physical space gives $`\mathbb E e^{zU}\le e^{vz^2/2}`$ by completing the square.

Take a real companion matrix $`A`$ with precisely the strictly contracting conjugates of $`\alpha`$ as its eigenvalues and cyclic vector $`u`$. Its determinant has magnitude $`e^{-H}`$ by the unit norm. The positive definite matrix $`\Sigma=v\sum_{j\ge0} A^j uu^{\mathsf T}(A^j)^{\mathsf T}`$ is a stationary covariance for the transition $`Y\mapsto AY+uZ`$ with continuous Gaussian digit $`Z\sim N(0,v)`$. In this stationary law the conditional variance of the *scalar* digit given the output is exactly

```math
 v-v^2 u^{\mathsf T}\Sigma^{-1}u
 =v\frac{\det(\Sigma-vuu^{\mathsf T})}{\det\Sigma}
 =ve^{-2H}.                                                           \tag{4}
```

When $`Z`$ is replaced by $`U`$ the one-step density divided by the stationary density is the sum of normalized conditional Gaussian densities over the integers divided by the corresponding sum of normalized prior densities. Poisson summation bounds the denominator below by one and the numerator above by its value at zero shift. By (4) this ratio is at most $`K(t,H)=\sum_{h\in\mathbb Z}\exp(-8t e^{-2H}h^2)`$, independent of the companion dimension. After $`m`$ steps the density is at most $`K(t,H)^m`$ times the stationary one by positivity. At its own center any atom of mass $`w`$ in the sum of the digit vectors contributes $`w|\det A|^{-m}`$ times the initial maximal density. Thus the probability of any given vector sum is at most $`\exp[-m(H-\log K(t,H))]`$. Every integral word vanishing at $`\alpha`$ has zero vector sum since $`P(A)=0`$. [Gaussian density and atom argument](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#density-and-atom-bounds).

## Every reduction prime

Use $`B=(\log p)^2`$ and take $`m`$ to be the largest nonnegative integer at most both $`n`$ and $`(\log p-d\log(2nB))/H`$, using zero when the second bound is negative. In the Fourier expression for $`\mathcal H_p(t)`$, discard the factors at sites $`m,\ldots,n-1`$, which are at most one. Apply (3) on the retained sites and average over characters. This bounds the return by $`\Pr(F(a)=0)`$ for $`F(X)=\sum_{j<m} U_jX^j`$ with independent copies of $`U`$.

Except on an event of probability at most $`2n\exp[-B^2/(2v)]`$, all coefficients have magnitude at most $`B`$. If $`F(a)=0`$ then $`p`$ divides $`N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha)`$, by the homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$ at $`a`$, or equivalently the common root of $`P,F`$ modulo $`p`$. A nonzero norm has absolute value at most $`(nB)^d\exp((m-1)H)<p`$ when $`m>0`$. Thus the event outside the tail implies $`F(\alpha)=0`$. This proves

```math
 \mathcal H_p(t)\le \exp[-m(H-\log K(t,H))]+2n\exp[-B^2/(2v)].         \tag{5}
```

For every fixed $`P,\kappa`$, we have $`mH=\min(nH,\log p)+O_{P,\kappa}(\log\log p)`$. At $`t=t_p`$ the Gaussian tail is $`O(p^{-2})`$ and $`n\log K(t_p,H)=o(1)`$.

For the reverse inequality trivially $`\mathcal H_p(t)\ge1/p`$ by the constant character. Also the semigroup identity writes the return as the collision probability of two independent half-time walks. Each half-time walk has position $`\sum_{j<n}V_j a^j`$, with independent $`V_j`$ distributed as a difference of two independent Poisson variables of mean $`t/4`$. With probability $`1-o(1)`$ at $`t=t_p`$, all $`|V_j|\le B`$, by the exponential moment of a Poisson variable and a union bound.

The corresponding algebraic sums take at most $`(C n B)^d e^{nH}`$ values for sufficiently large $`p`$. Indeed translate a fundamental parallelepiped of the order $`\mathbb Z[\alpha]`$ to each sum. At a conjugate $`z`$ their coordinates have absolute value at most $`(Bn+d)\max(1,|z|)^{n-1}`$ when $`n\ge d`$. Bound the containing volume using intervals at real places and disks at complex places, and divide by the covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}} P|}`$. Reduction can only decrease the number of images. Cauchy–Schwarz on the images of this typical event gives $`\mathcal H_p(t_p)\ge (1-o(1))^2 (CnB)^{-d}e^{-nH}`$. This and (5) prove (1).

## The sizes of sets with small edge boundary

For the normalized indicator $`f=\mathbf 1_S/\sqrt{|S|}`$ in counting measure, one has $`\langle Lf,f\rangle=\Phi(S)`$. Jensen applied to its spectral measure gives $`e^{-tn\Phi(S)}\le\langle e^{-tnL}f,f\rangle`$. Each heat-kernel entry has magnitude at most its diagonal value $`\mathcal H_p(t)`$, by translation invariance and positive semidefiniteness. Hence

```math
 \Phi(S)\ge\frac1{tn}\log\frac1{|S|\mathcal H_p(t)}.                  \tag{6}
```

Given $`0<\eta<\min(1,r)`$, choose $`\eta<\gamma<\min(1,r)`$ and fix $`t`$ so large that $`(1-\log K(t,H)/H)\min(1,r)>\gamma`$. Equation (5) now gives $`\mathcal H_p(t)\le p^{-\gamma}`$ at every sufficiently large reduction prime. Equation (6) gives the stated positive conductance whenever $`|S|\le p^\eta`$.

For the converse form $`S_j=\{\sum_{i<n} b_i a^i: b_i\in\mathbb Z,\ |b_i|\le j\}`$ for integers $`j\ge0`$. If $`r<\eta<1`$, choose $`J=\lfloor p^{(\eta-r)/(2d)}\rfloor`$. The same volume argument gives $`|S_J|\le (CnJ)^d e^{nH}\le p^\eta`$ for all sufficiently large $`p`$. Moreover $`S_0=\{0\}`$ and $`S_j+\{\pm a^i:0\le i<n\}\subseteq S_{j+1}`$. Multiplying the $`J`$ growth ratios shows that some $`j<J`$ has $`|S_{j+1}|/|S_j|\le\exp(\eta\log p/J)`$. For each generator the number of departing labeled edges from $`S_j`$ is at most $`|S_{j+1}|-|S_j|`$. Therefore $`\Phi(S_j)\le \exp(\eta\log p/J)-1\le p^{-(\eta-r)/(3d)}`$ eventually. This proves the converse by actual subsets of the reduction field.

The [finite replay](verify_prime_field_heat_expansion.py) computes the generator eigenvalues, the cube collision, the heat comparisons and the cut bounds on explicit prime fields.

## A uniform small-set test for the finite-field collision

For any finite abelian Cayley graph as above, suppose every nonempty $`S`$ with $`|S|\le k`$ has $`\Phi(S)\ge b`$. Then

```math
 \mathcal H(t)\le\max\{4/k,\exp(-tn b^2/8)\}.                         \tag{7}
```

To see this, write $`q_s=e^{-snL}\mathbf1_{\{0\}}`$ and $`u_s=(q_s-1/k)_+`$. The latter has support of size at most $`k`$ and $`\|q_s-u_s\|_2^2\le1/k`$, since $`q_s`$ is a probability. For nonnegative $`u`$ on at most $`k`$ sites, summing the cut inequalities of its level sets gives $`\langle Lu,u\rangle\ge b^2\|u\|_2^2/2`$. Indeed integrate the indicator cuts of $`u^2`$, then use $`|u(x)^2-u(y)^2|=|u(x)-u(y)|(u(x)+u(y))`$ and Cauchy–Schwarz over edges. Truncation decreases the Dirichlet form. While $`\|q_s\|_2^2\ge4/k`$ we have $`\|u_s\|_2\ge\|q_s\|_2/2`$, hence

```math
 \frac{d}{ds}\|q_s\|_2^2=-2n\langle Lq_s,q_s\rangle
     \le -(nb^2/4)\|q_s\|_2^2 .
```

Integrate to time $`s=t/2`$ and use $`\mathcal H(t)=\|q_{t/2}\|_2^2`$. Thus at logarithmic $`n`$, having a positive uniform collision exponent is equivalent to having a positive uniform conductance bound up to some fixed power of $`p`$, by (2), (6) and (7). The equivalence preserves any specified collection of primes and multipliers. It does not require a lower bound for the global spectral gap.

There is an unconditional bound for most multipliers at *each* prime, without any algebraic input. For fixed $`\kappa>0`$ and $`0<\eta<1`$, all but $`O_\kappa(p^\eta\log p)`$ multipliers have $`\Phi(S)\gg_{\kappa,\eta}1`$ simultaneously on all $`|S|\le p^{\eta/2}`$. To prove this use the heat return as a random polynomial of degree below $`n`$, with independent digits distributed as a difference of two Poisson variables of mean $`t/2`$. Let $`b_p(t)`$ be the probability of one digit being zero modulo $`p`$. The polynomial vanishes identically with probability $`b_p(t)^n`$, and otherwise has at most $`n-1`$ roots. Consequently

```math
 \sum_{a\in\mathbb F_p^\times}\mathcal H_{p,a}(t)\le p b_p(t)^n+n.
```

For fixed $`t`$, $`b_p(t)`$ tends to the integer zero probability $`(2\pi)^{-1}\int_{-\pi}^\pi e^{-t(1-\cos u)}\,du`$. This is $`O(t^{-1/2})`$ by (3), so choose $`t=t(\kappa)`$ large enough that $`p b_p(t)^n=O_\kappa(1)`$. Markov's inequality leaves $`\mathcal H_{p,a}(t)\le p^{-\eta}`$ outside the indicated set. Equation (6) then gives the conductance estimate. The exceptional multipliers here are allowed to depend on the prime.

For **every** multiplier of order at least $`n`$, one can also bound the conductance on a smaller range with no exceptional primes. Put $`w_n=(\log\log n/\log n)^3`$. For all sufficiently large $`n=\lfloor\kappa\log p\rfloor`$ there are constants $`c,c'>0`$ depending only on $`\kappa`$ such that

```math
 \mathcal H_{p,a}(1)\le e^{-c n w_n},\qquad
 |S|\le e^{c n w_n/2}\ \Longrightarrow\ \Phi(S)\ge c' w_n.            \tag{8}
```

Here is the direct transfer of the short signed-polynomial argument to heat. On $`0\le y\le2`$ one has $`e^{-y}\le1-y/3`$ by convexity and comparison at the endpoints. Thus $`\mathcal H_{p,a}(1)`$ is at most the zero probability $`T_n(a)`$ for the independent ternary digits with single-sign mass $`1/6`$ and mass $`2/3`$ at zero. Their characteristic function $`1-y/3`$ is nonnegative, so $`T_m(a)\ge T_n(a)`$ for $`m\le n`$. Suppose $`-\log T_n(a)\le\epsilon n w_n`$ for a sufficiently small fixed $`\epsilon`$. With $`m=\lfloor n/(100\max(1,\kappa)\log(2n))\rfloor`$, one has $`-\log T_m(a)/m=o(1)`$. Without a nonzero signed relation through length $`m`$ one would have $`T_m(a)=(2/3)^m`$. By the unique-short-factor lemma all signed words of that length vanish at $`a`$ exactly when divisible by one irreducible $`D`$ of degree at most $`m`$. It is monic with unit constant term, up to sign, since it divides a signed word after removal of its initial monomial. Write $`\beta`$ for one of its roots. [Unique short factor at every prime](lifting-small-geometric-binary-fibers-at-every-prime.md#a-unique-factor-for-a-short-prefix-with-larger-digits).

In the ordinary field, $`T_m(\beta)=T_m(a)\ge e^{-o(m)}`$ forces $`h=\log M(D)=o(1)`$. Indeed the ternary multiplier equals $`1/3+(2/3)f`$ for the fair collision multiplier $`f`$. For each positive integer $`l`$, convexity in $`f`$ gives $`(1/3+(2/3)f)^l\le 3^{-l}+(1-3^{-l})f`$. Jensen and the retained-subset argument of (2) show that $`T_m(\beta)^l\le (1+3^{-l})^m C_m(\beta)`$. First fixing $`l`$ and then sending it to infinity gives $`-\log C_m(\beta)/m=o(1)`$. The increasing ordinary binary atom bound implies $`h=o(1)`$. Now any signed word of length $`n`$ has nonzero norm at $`\beta`$ of magnitude at most $`n^m e^{nh}<p`$ for sufficiently large $`n`$. It follows that $`T_n(a)=T_n(\beta)`$. [Uniform binary atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

If $`\beta`$ is nontorsion, the ordinary ternary comparison gives $`-\log T_n(\beta)\ge n(h-O(h^3))`$, and Dobrowolski gives $`h\gg w_n`$. If $`\beta`$ is torsion then $`\deg D\ge\varphi(\mathop{\mathrm{ord}}a)\gg n/\log\log n`$ by the order assumption and the standard lower bound for the totient. Its first $`\deg D`$ powers are independent, so $`T_n(\beta)\le (2/3)^{\deg D}`$. Both alternatives contradict the assumed bound for sufficiently small $`\epsilon`$. This proves the heat estimate, and (6) proves the conductance estimate. The proven conductance in (8) still tends to zero. [Ternary atom estimate](biased-binary-differences-and-the-largest-polynomial-residue-class.md#the-biased-difference-and-the-gaussian-comparison). [Uniform degree and order estimates](lifting-small-geometric-binary-fibers-at-every-prime.md#extension-to-all-binary-words).

## How many nonconstant characters have polynomially small eigenvalue?

For the fixed unit $`\alpha`$, write $`u`$ for the number of its conjugates of modulus one, with both members of each complex pair counted. For every fixed $`e>0`$, let $`N_p(e)`$ count **nonconstant** characters of the graph at the chosen reduction root whose normalized Laplacian eigenvalue is at most $`p^{-e}`$. There is a positive constant $`b_P`$ such that, uniformly over the reduction roots at every sufficiently large prime,

```math
 \begin{aligned}
  N_p(e)&\sim b_P\,p^{1-ed/2} e^{-nH} n^{(d-u)/2}
     &&\text{if }1-\kappa H-ed/2\ge0,
  \\ N_p(e)&=0 &&\text{if }1-\kappa H-ed/2<0 .
 \end{aligned}                                                        \tag{9}
```

The bounded oscillation from the floor in $`n=\lfloor\kappa\log p\rfloor`$ is retained in $`e^{-nH}`$. At equality the count grows on the scale $`n^{(d-u)/2}`$, since $`u<d`$ by Kronecker. The [polynomial-gap classification](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md) gives a finite list of eligible irreducible polynomials even when the multiplier is chosen arbitrarily and has order at least $`(\log_2 p)^2`$, in its range $`n=\lfloor C\log_2p\rfloor`$, $`C>1`$. Distinct polynomials on that finite list have nonzero pairwise resultants. Thus at every sufficiently large prime each eligible multiplier has a unique polynomial on the list, and (9) counts its entire spectrum below the specified threshold, with multiplicities.

Write $`O=\mathbb Z[\alpha]`$, $`I=\ker(O\to\mathbb F_p)`$, and use the trace duals $`I^\vee\supset O^\vee`$. Their quotient parametrizes the additive characters of $`O/I`$. In real Minkowski coordinates (one real coordinate per real place and two per complex place), $`I^\vee`$ has covolume $`c_P/p`$ with $`c_P=\mathop{\mathrm{covol}}(O^\vee)`$. Every nonzero $`\gamma\in I^\vee`$ satisfies $`p|N(\gamma)|\gg_P1`$. Indeed $`\gamma I\subseteq O^\vee`$ since $`I`$ is an ideal. For a fixed positive integer $`b`$ with $`b O^\vee\subseteq O`$ the index $`[O:b\gamma I]=p b^d |N(\gamma)|`$ is a positive integer.

For a character indexed by $`\xi`$, center its phases $`z_j=\xi a^j/p\bmod 1`$ in $`[-1/2,1/2)`$. If its eigenvalue is at most $`p^{-e}`$, then $`\max_j |z_j|\le\sqrt{np^{-e}/8}`$. In every window inside the $`n`$ sites the recurrence sum with coefficients of $`P`$ is an integer of magnitude less than one for all sufficiently large $`p`$. It vanishes. The first $`d`$ rational phases determine a unique field element $`\gamma`$ with $`\mathrm{Tr}(\gamma\alpha^j)=z_j`$ there, by nondegeneracy of the trace pairing. The recurrence makes these traces equal to the centered phases throughout. The first $`d`$ equations modulo one show that $`\gamma\in I^\vee`$ induces the given character. Conversely each $`\gamma\in I^\vee`$ with all traces smaller than $`1/2`$ in absolute value gives its centered phase vector, with at most one such $`\gamma`$ per character.

Put $`V_n(\gamma)=(\mathrm{Tr}(\gamma\alpha^j))_{0\le j<n}`$, interpreting the trace formula as a real linear map of Minkowski space. Consequently the character count including the trivial character lies between the numbers of $`I^\vee`$ points in the two ellipsoids

```math
 \|V_n(\gamma)\|_2\le R,\qquad
 \|V_n(\gamma)\|_2\le R(1+O(np^{-e})),\qquad
 R=\sqrt{np^{-e}/(2\pi^2)} .
```

The inner inclusion uses $`1-\cos(2\pi z)\le2\pi^2z^2`$, and the outer inclusion follows by Taylor's formula on the above centered interval. Every point of either ellipsoid has traces of absolute value less than $`1/2`$ eventually.

For each conjugate $`z`$ set $`w_z=(\sum_{j<n}|z|^{2j})^{1/2}`$. Let $`W`$ scale its Minkowski coordinate by $`w_z`$, using the same multiplier on both real coordinates of a complex place. Then $`\det W\sim c'_P e^{nH} n^{u/2}`$. The singular values of $`V_n W^{-1}`$ are bounded above and away from zero, and the determinant of its Gram matrix tends to a positive constant. To verify this, use first the complex columns $`(z^j/w_z)_{j<n}`$. The columns for $`|z|<1`$ converge in the square-summable sequence space to independent geometric sequences, by the Vandermonde determinant. For $`|z|>1`$ reverse the indices and remove the phase of $`z^{n-1}`$. These columns likewise converge to independent geometric sequences with ratios $`1/z`$. The phases give only unitary conjugation of this diagonal block of the Gram matrix. The columns on the unit circle have Gram matrix tending to the identity. The inner products between different blocks tend to zero: the two contracting geometric tails are concentrated at opposite ends, while the unit-circle columns have maximum coordinate $`n^{-1/2}`$. Passing to real and imaginary coordinate pairs uses a fixed change of basis of the complexified real space. It preserves uniform conditioning and multiplies the Gram determinant by a constant.

Finally scale $`WI^\vee`$ by $`(p/\det W)^{1/d}`$. Its covolume is $`c_P`$, and the norm bound ensures that every nonzero vector has length bounded below independently of $`p`$ by the arithmetic-geometric mean inequality applied to its real and complex absolute values. Its covering radius is bounded above as well. Indeed Minkowski's successive minima theorem gives $`d`$ independent vectors of bounded length; translates of their parallelepiped alone suffice to cover the space within a bounded distance. In these normalized coordinates the ellipsoids have all radii comparable to

```math
 R(p/\det W)^{1/d}
 \asymp_P p^{(1-\kappa H-ed/2)/d} n^{(d-u)/(2d)} .
```

When this tends to zero no nonzero lattice point occurs. When it tends to infinity, tiling by Voronoi cells of uniformly bounded radius shows that the point count is asymptotic to volume divided by covolume: shifting every radius by a bounded relative error of order the inverse smallest radius changes volume by a factor tending to one. This applies to both ellipsoids since $`np^{-e}\to0`$. In the original coordinates the main term is

```math
 \frac{p\,\mathop{\mathrm{vol}}(B_d)}{c_P\sqrt{\det(V_n^{\mathsf T}V_n)}}
         \left(\frac{np^{-e}}{2\pi^2}\right)^{d/2}.
```

Here $`B_d`$ is the Euclidean unit ball. The Gram determinant asymptotic and $`\det W`$ give (9). Subtracting the trivial character has no effect on the diverging count.
