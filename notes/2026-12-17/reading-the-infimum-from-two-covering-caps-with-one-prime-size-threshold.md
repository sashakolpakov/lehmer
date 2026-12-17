# Reading the infimum from two covering caps with one prime-size threshold

Let $`p`$ be a prime, $`L=\ln p`$, $`n=\lceil\log_2p\rceil`$, and let $`x`$ have order at least $`n`$ in $`\mathbb F_p^\times`$. With integer digits $`0\le a_j\le t`$, put $`W(T)=\sum_{0\le j<n}a_j T^j`$. Write $`b`$ for the least cap $`t`$ for which $`W(x)`$ fills the field, and $`B`$ for the least cap for which the pair $`(W(x),W(x^{-1}))`$ fills the plane. The same word supplies both readings. For $`n>2`$, $`b\le B\le p-1`$ by interpolation on the first two sites. Set $`h=\inf_P\ln M(P)`$ over minimal polynomials of nontorsion algebraic units.

**Theorem.** At the single threshold $`\ln b\ge(\ln(2n))^2`$ one has

~~~math
 h=\liminf_{p\to\infty}
   \ \min_{\substack{\mathop{\mathrm{ord}}_p x\ge n,\ \ln b\ge(\ln(2n))^2
                    \\ B\ge b^{3/2}}}
       \frac{L}{n}\frac{\ln(B/b^2)}{\ln(B/b)}.                         \tag{1}
~~~

Use $`+\infty`$ at an empty minimum. The same equality holds on every fixed density-one set of primes. More generally one can replace the threshold by any prescribed function $`t(n)`$ with $`t(n)/\ln(2n)\to\infty`$ and $`t(n)=o(n)`$. There is no restriction to one fixed positive power of $`p`$ in (1). [Fixed-degree cap asymptotics](binary-growth-from-the-individual-and-joint-covering-caps-at-a-multiplier-and-its-inverse.md)

There is also a direct estimate for the original binary support $`Y_n(x)`$. Write $`A`$ for the individual quotient in (1), including the factor $`L/n`$. For some absolute $`C`$, on all sufficiently large tested marks,

~~~math
 \frac{\ln Y_n(x)}{n}\ \ge
 \ \frac12\left(1-\exp\left[-2\max\left(0,A-C\frac{\ln(2n)}{\ln b}\right)\right]\right).
                                                                         \tag{2}
~~~

In particular a uniform positive lower bound for $`A`$ is equivalent to a positive gap. The required lower bound remains open.

## A failed digit cap in one and two dimensions

Use $`j=n`$ and $`s=1`$ for the scalar reading or $`s=2`$ for the paired reading. Call its covering cap $`K`$. We prove the following estimate in the range needed here. With $`C_0`$ a sufficiently large absolute constant, put

~~~math
 w=\ln K-\tfrac12\ln\ln(2j)-C_0,\qquad a=\lfloor sL/w\rfloor .
~~~

Assume $`w>2sL/j`$ and $`a\le(j-2)/2`$. There exist $`1\le k\le a`$ and a primitive integer polynomial $`F`$ of degree at most $`k`$, vanishing at all $`s`$ readings modulo $`p`$, such that

~~~math
                   sL>(j-2k)\ln M(F)+wk .                              \tag{3}
~~~

For $`s=1`$ this is the ordinary failed-cap inequality. We explain the filtration and the common-root step for $`s=2`$. At each length $`u\ge2`$, let $`\Lambda_u\subseteq\mathbb Z^u`$ be the coefficient lattice of simultaneous relations. Its index is $`p^s`$ since the first two columns already span the target. In the Euclidean stable filtration take the rational low space $`V_u`$ through the last slope at most $`w`$, and put $`k_u=u-\dim V_u`$. The slopes are successive increments of the lower convex hull of minimal log covolumes by rank. They are nonnegative for an integral sublattice, have sum $`sL`$, and give $`k_u\le a`$. The low lattice has maximal slope at most $`w`$ and every positive-rank sublattice of the high orthogonal quotient has determinant greater than $`e^{w r}`$ at its rank $`r`$. The canonical low space is invariant under every orthogonal automorphism of the relation lattice. [Filtration and padding](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

If $`k_u=0`$, the dual of $`e^{-w}\Lambda_u`$ is weakly stable, meaning every positive-rank sublattice has determinant at least one. The cube covering theorem bounds its primal covering radius in the maximum norm by $`C\sqrt{\ln(2u)}`$. Thus every coset has an integral representative with signed digits bounded by $`C e^w\sqrt{\ln(2u)}`$. Translating the box to nonnegative digits and padding to length $`j`$ contradicts the definition of $`K`$ by the choice of $`C_0`$, including the rounding to integers. This applies for $`2\le u\le j`$ since each of these widths already maps onto the target with unrestricted digits. In particular $`a\ge1`$. The bound is the weakly stable dual theorem with the cube gauge and the elementary Gaussian maximum estimate. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4) · [Scalar digit-cap inverse](../2026-12-15/how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

Both isometric padding maps, inclusion and multiplication by $`T`$, take $`\Lambda_u`$ into $`\Lambda_{u+1}`$. They take $`V_u`$ into $`V_{u+1}`$: a positive-rank projection of the low lattice to the next high quotient would have determinant greater than $`e^{wr}`$, whereas the source quotient by its primitive kernel has determinant at most $`e^{wr}`$, and the projection contracts volume. For $`u>a`$ the low space is nonzero. Its span with $`TV_u`$ has dimension at least $`1+\dim V_u`$ by looking at the largest degree. Thus the positive integers $`k_u`$ are nonincreasing for $`a+1\le u\le j`$. Since $`j-a>a`$, they admit an equal adjacent pair. For the last one write $`k=k_u=k_{u+1}`$. The later strict drops and $`k_j\ge1`$ give $`u\ge j-k`$.

At that pair $`V_u`$ has dimension $`r=u-k\ge j-2k\ge2`$ and $`\dim(V_u+TV_u)=r+1`$. It has the form $`F\mathbb Q[T]_{<r}`$ for a primitive $`F`$ with $`\deg F\le k`$. Indeed the subspace of $`V_u`$ whose shifts remain in $`V_u`$ has dimension $`r-1`$. Its sum with its shift fills $`V_u`$ by the same largest-degree bound. Induction starts at dimension one. By Gauss's lemma the saturated lattice is $`F\mathbb Z[T]_{<r}`$.

For the two-coordinate reading, reversal $`D(T)\mapsto T^{u-1}D(1/T)`$ preserves $`\Lambda_u`$ and hence its low space and saturated lattice. On the two evaluations reversal swaps coordinates and rescales them by nonzero scalars. Vanishing of either evaluation on the saturated lattice therefore implies vanishing of both. If the evaluation is nonzero, both $`F(x),F(x^{-1})`$ must be nonzero, since every element is a multiple of $`F`$. Then $`F,TF`$ give two independent evaluation rows, as $`x\ne x^{-1}`$ and $`r\ge2`$. Thus the image of the saturated low lattice would be all of $`\mathbb F_p^2`$. For the one-coordinate reading any nonzero evaluation likewise gives the entire image. In both cases this would force $`\Lambda_u\cap V_u`$ to have determinant at least $`p^s`$ because the saturated integral lattice has determinant at least one. The positive-rank high quotient has determinant strictly greater than one, contradicting their product $`p^s`$. Consequently $`F`$ vanishes at every marked root and the low lattice equals its saturation.

The covolume of the $`r`$ shifts of $`F`$ is at least $`M(F)^r`$. Indeed replace each inside factor $`T-z`$ with $`1-\bar zT`$, keeping the coefficient modulus on the circle and hence the Gram matrix of its shifts. The resulting constant coefficient has modulus $`M(F)`$. The first $`r`$ coefficient coordinates of the shifts give a triangular minor with modulus $`M(F)^r`$. Multiplying the low covolume by the high determinant $`>e^{wk}`$ and using $`r\ge j-2k`$ proves (3). In particular $`\ln M(F)<sL/j`$, by $`w>2sL/j`$.

## Identifying all native factors seen at these caps

Suppose $`\ln b/\ln(2n)\to\infty`$. Apply (3) first to $`K=b`$ and then to $`K=B\ge b`$. Both choices have $`w\asymp\ln K`$ and $`a=O(L/\ln b)=o(n/\ln n)`$ uniformly once the prescribed threshold ratio tends to infinity. In particular the size hypotheses in (3) hold. Let $`P`$ be a primitive irreducible factor of the scalar $`F`$ vanishing at $`x`$, and normalize its leading coefficient to be positive. Its degree $`d`$ is at most $`a`$. Its measure is at most the scalar $`M(F)<e^{L/n}<2`$ for odd primes. Its initial and leading coefficient have absolute value one because they are nonzero integers of magnitude at most its measure. The initial coefficient cannot be zero since the irreducible factor $`T`$ does not vanish at $`x`$. Also $`P`$ cannot be cyclotomic: if $`\Phi_m(x)=0`$ then $`m\ge\mathop{\mathrm{ord}}_p x\ge n`$. The elementary estimate $`\varphi(m)\ge m/(1+\log_2m)`$ follows by ordering its distinct prime factors and multiplying $`q/(q-1)`$. The lower bound exceeds $`a`$ throughout $`m\ge n`$ for sufficiently large $`n`$. Write $`H=\ln M(P)`$.

Take any primitive irreducible factor $`Q`$ of the paired $`F`$ vanishing at $`x`$. It has $`\ln M(Q)<2L/n`$ and degree $`O(L/\ln b)`$. If it differs from $`P`$ up to sign, the nonzero resultant is divisible by $`p`$, whereas

~~~math
 2\ln|\mathop{\mathrm{Res}}(P,Q)|
 \le \ln|\mathop{\mathrm{disc}}(PQ)|
 \le D\ln D+2(D-1)\ln M(PQ)=o(L),\qquad D=\deg(PQ).
~~~

The first bound uses the product discriminant and the two nonzero integral discriminants. The second follows by Hadamard on the Vandermonde rows at the $`D`$ distinct roots, reintroducing the leading coefficient to the power $`2D-2`$. It applies to nonmonic factors as well. The last estimate uses $`D=O(L/\ln b)`$ and $`M(PQ)<8`$. Thus $`P`$ divides the paired $`F`$. At $`x^{-1}`$ exactly the same argument with the reciprocal polynomial $`P^*(T)=T^dP(1/T)`$ shows that $`P^*`$ divides that $`F`$ too.

For any native word at a root of $`P`$ scale each embedding coordinate by division by $`\max(1,|\alpha_i|^{n-1})`$. Distinct native endpoints are separated in this maximum norm by at least $`e^{-(n-1)H/d}`$, by the integral norm of their nonzero difference. Cap $`t`$ puts them all in a ball of radius $`nt`$. Packing balls in the real embedding space gives at most $`e^{(n-1)H}(1+2nt)^d`$ native endpoints. If $`P`$ is reciprocal, both marked evaluations factor through the same native value. We may therefore apply this count at the cover with output size $`p^s`$ for both $`s=1,2`$. Without reciprocity apply it only for $`s=1`$. It gives

~~~math
 \ln K \ge (sL-nH)/d-O(\ln(2n)).
~~~

On the other side (3) for the scalar $`F`$ gives $`L>nH+(w-2H)k`$ with $`k\ge d`$. For reciprocal $`P`$ the paired $`F`$ similarly gives $`2L>nH+(w-2H)k`$ with $`k\ge d`$. Thus with absolute implied constants the scalar identity always holds, and the second holds for reciprocal $`P`$,

~~~math
 \ln b=(L-nH)/d+O(\ln(2n)),\qquad
 \ln B=(2L-nH)/d+O(\ln(2n)).                                            \tag{4}
~~~

If $`P`$ is nonreciprocal then $`PP^*`$ divides the paired $`F`$. We have $`k\ge2d`$ and $`\ln M(F)\ge2H`$ there, whence $`2L>2nH+(w-4H)k`$. It follows that $`\ln B\le(L-nH)/d+O(\ln\ln(3n))\le\ln b+O(\ln(2n))`$. Such a source fails $`B\ge b^{3/2}`$ for all sufficiently large tested primes. Conversely (4) gives $`\ln B\ge 2\ln b-O(\ln(2n))`$ for every reciprocal source, so all these sources pass the filter.

## Recovering the rate at the original prime

For a reciprocal source subtract (4) once and twice to obtain

~~~math
 \ln(B/b)=L/d+O(\ln(2n)),\qquad
 \ln(B/b^2)=nH/d+O(\ln(2n)).
~~~

Here $`d\ll L/\ln b`$ gives $`d\ln(2n)/L=o(1)`$ uniformly at the prescribed threshold. Thus the denominator is positive and division yields $`|A-H|\le C\ln(2n)/\ln b`$ with an absolute constant. The scalar proof also gave $`L-nH>(w-2H)d`$ with $`w\asymp\ln b`$. A nonzero difference between native binary sums has absolute norm at most $`n^d e^{(n-1)H}<p`$ eventually since $`w/\ln n\to\infty`$. Hence the binary partition is preserved at $`x`$. The native estimate $`\ln Y_n(\alpha)\ge n(1-e^{-2H})/2`$ proves (2). [Native atom estimate and determinant lower bound](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

Since $`H\ge h`$ this proves the lower inequality in (1) at all large primes. The global infimum can be approached using fixed reciprocal units of log measure below $`\ln2`$. Indeed the degree-ten benchmark already has smaller measure than Smyth's lower bound for nonreciprocal units. For each such reciprocal polynomial $`P`$, a positive proportion of primes have reducing roots of order at least $`n`$, by complete splitting and removing the primes dividing the norms of $`\alpha^j-1`$ for $`j<n`$. At these marks the fixed-source bounds give $`\ln b=(1-H/\ln2)L/d+O_P(\ln n)`$ and $`\ln B/\ln b\to 2+H/(\ln2-H)>2`$. They meet even the general threshold $`t(n)=o(n)`$, and $`A\to H`$. This gives the opposite inequality, including after any density-zero exclusion. [Reciprocal cap estimates and prime selection](binary-growth-from-the-individual-and-joint-covering-caps-at-a-multiplier-and-its-inverse.md#two-quotient-sizes-for-one-fixed-unit) · [Smyth's nonreciprocal bound](https://arxiv.org/abs/math/0701397)

## A scalar covering bound when the width doubles

Write $`K_m`$ for the scalar digit cap needed to cover the field using $`1,x,\ldots,x^{m-1}`$. Set $`b=K_n`$ and $`c=K_{2n}`$. Let $`\ell=\ln2`$ and $`a=(\ell-2h)/(\ell-h)`$. Uniformly over primes and multipliers with $`\mathop{\mathrm{ord}}_p x\ge n`$,

~~~math
                   c\ll \sqrt{\ln(4n)}\,(1+2nb)^a .                    \tag{5}
~~~

The implied constant is absolute. For each real $`e<a`$ and each fixed $`D\ge0`$, no bound $`c\ll n^D b^e`$ holds on this class. Thus $`a`$ is the optimal exponent even if an arbitrary fixed power of the width is allowed as a loss. The earlier scalar threshold theorem fixed a particular subexponential cap for $`K_n`$. Here the right side uses the cap of the actual input. [Fixed prescribed cap under width doubling](../2026-12-15/how-doubling-the-width-changes-one-prescribed-digit-alphabet.md)

We have an absolute lower bound $`a\ge a_0>0`$. For example the real root $`\theta`$ of $`T^3-T-1`$ is a nontorsion unit with measure $`\theta<\sqrt2`$. The other two conjugates are a complex pair of modulus $`\theta^{-1/2}`$, and the cubic is positive at $`\sqrt2`$. Hence $`h\le\ln\theta<\ell/2`$. If $`z=\ln c\le C_1\ln\ln(4n)`$ for any fixed absolute $`C_1`$, (5) follows since a fixed power of $`\ln(4n)`$ is $`O(n^{a_0})`$. Finitely many small primes can be absorbed into the constant.

For larger $`z`$ take the scalar inverse (3) with $`j=2n`$ and $`w=z-\tfrac12\ln\ln(4n)-C_0`$. Choose $`C_1`$ sufficiently large that $`\lfloor L/w\rfloor`$ is less than the degree of any possible marked cyclotomic factor. Indeed a marked $`\Phi_r`$ would have $`r\ge\mathop{\mathrm{ord}}_p x\ge n`$, and $`\varphi(r)\gg r/\ln\ln(4r)\gg n/\ln\ln(4n)`$. This also ensures the size hypotheses on $`w`$ and $`\lfloor L/w\rfloor`$ for (3). Let $`P`$ be a primitive irreducible factor of $`F`$ vanishing at $`x`$. Its measure is at most $`M(F)<e^{L/(2n)}\le\sqrt2`$. Thus it is a unit polynomial, by the same endpoint coefficient argument as before, and it is noncyclotomic by the degree bound. Write $`H=\ln M(P)\ge h`$ and $`d=\deg P`$. Equation (3) and $`k\ge d`$ yield

~~~math
  w\le \frac{L-2nH}{d}+2H,\qquad L-2nH>0 .
~~~

Here the second assertion follows from $`w>2H`$. The lower bound for the totient used above is classical. [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)

The scalar native packing argument at width $`n`$ and its covering cap $`b`$ gives $`L\le(n-1)H+d\ln(1+2nb)`$. As $`H\ge h`$ and $`L/n\le\ell`$, one has $`(L-2nH)/(L-nH)\le a`$. This follows since $`(t-2u)/(t-u)`$ decreases with $`u`$ and increases with $`t`$ for $`0\le u<t`$. It follows that $`w\le a\ln(1+2nb)+2H`$. We have $`2H<\ell`$, and restoring $`z-w`$ and exponentiating proves (5).

For sharpness take a fixed unit with $`H`$ arbitrarily close to $`h`$ from above, allowing equality at an attained infimum. It can be chosen to have $`2H<\ell`$ and $`(\ell-2H)/(\ell-H)>e`$. On a positive proportion of primes it has an eligible reduction. There $`\ln b=(L-nH)/d+O_P(\ln n)`$ by the fixed-source estimate. The same scalar native packing lower bound at width $`2n`$ gives $`\ln c\ge (L-2nH)/d-O_P(\ln n)`$. Thus $`\ln(c/(n^D b^e))`$ grows at least linearly with $`n`$ along those primes. In particular their exclusion is impossible using a density-zero exceptional set.
