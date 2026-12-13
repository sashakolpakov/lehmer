# Recovering a slow multiplier from the affine shape of its original support

Write $`S_n(x)=\{\sum_{j=0}^{n-1}e_jx^j:e_j\in\{0,1\}\}`$. Fix $`0<\delta<1/2`$. Outside $`X^{2\delta+o(1)}`$ primes in each dyad $`(X,2X]`$, put $`n=\lfloor\log_2 p\rfloor`$. For **every** $`x\in\mathbb F_p^\times`$ of order greater than $`(\log_2p)^2`$ with $`K=|S_n(x)|\le p^\delta`$, and for **every** $`y\in\mathbb F_p^\times`$,

```math
 S_n(y)=a+cS_n(x)\text{ for some } a\in\mathbb F_p,\ c\in\mathbb F_p^\times
 \quad\Longleftrightarrow\quad y\in\{x,-x,x^{-1},-x^{-1}\}.
```

The affine stabilizer of $`S_n(x)`$ consists exactly of the identity and the complement map $`z\mapsto\sum_{j<n}x^j-z`$. Thus an additional affine symmetry of a single high-order support implies $`K>p^\delta`$. Along one set of primes of relative density one this gives $`K\ge p^{1/2-o(1)}`$ uniformly for all such inputs with an additional symmetry. The theorem uses the unweighted set of occupied residues. Knowing which binary words coincide, without knowing their occupied residues, gives less information.

## Edge directions in characteristic zero

Let $`u`$ be a nontorsion algebraic unit, $`v`$ any algebraic unit, and $`n\ge2`$. Put $`A=S_n(u)`$, $`B=S_n(v)`$. Suppose $`B=a+cA`$, where $`a,c\in\mathbb C`$ and $`c\ne0`$. Since $`0,1\in A`$, both $`a`$ and $`a+c`$ are in $`B`$. In particular the parameters lie in $`L=\mathbb Q(u,v)`$. Choose a rational basis of $`L`$ and take coordinate vectors in its real scalar extension. Multiplication by $`c`$ is an invertible real-linear map there. The convex hull of $`A`$ is the Minkowski sum of the segments $`[0,u^j]`$ for $`0\le j<n`$, since it is the linear image of the unit cube. The same holds for $`B`$.

The $`n`$ source segments have distinct directions. If the rational coordinate vectors of $`u^i`$ and $`u^j`$ are proportional over the reals, the ratio of one pair of nonzero coordinates makes the proportionality factor rational. Thus $`u^{i-j}`$ is a rational algebraic unit, hence $`\pm1`$. Distinct exponents contradict the nontorsion hypothesis. A face maximizing a linear functional on a sum of segments is the sum of their maximizing faces. In the span of the generators, for each generator direction there is a covector annihilating that direction and no other, by avoiding a finite union of proper subspaces in its annihilator. This exposes an edge; the source span has dimension at least two because $`u\notin\mathbb Q`$. Conversely, every edge is parallel to a generator: all the segments annihilated by its exposing covector must be parallel. Thus the source has precisely $`n`$ edge directions, with edge vectors $`\pm u^j`$.

The target must have just as many directions. It has only $`n`$ generating segments, so they too have pairwise distinct directions and the edge vectors there are exactly $`\pm v^j`$. There are signs $`\epsilon_i`$ and a permutation $`\pi`$ of $`\{0,\ldots,n-1\}`$ with

```math
 c u^i=\epsilon_i v^{\pi(i)}\qquad(0\le i\lt n).
```

Taking two consecutive exponents shows $`u=\pm v^{\pi(i+1)-\pi(i)}`$. This excludes a torsion target. Comparing consecutive differences shows they are all equal, since a nonzero power of $`v`$ cannot be $`\pm1`$. An arithmetic progression permuting these $`n`$ indices has step $`1`$ or $`-1`$. Hence $`v\in\{u,-u,u^{-1},-u^{-1}\}`$. Conversely, flipping all odd bits gives $`S_n(-u)=S_n(u)-\sum_{j<n,\,j\text{ odd}}u^j`$, and reversing the powers gives $`S_n(u^{-1})=u^{1-n}S_n(u)`$. These identities work in every field. If $`v=u`$, reversal of directions would imply $`u^2=\pm1`$. With the identity permutation, $`c=\pm1`$. A nonempty finite subset of a characteristic-zero field has at most one translating intercept for a prescribed slope, as is also seen by taking the sum over its elements. This proves the native stabilizer assertion.

## Simultaneous lifting of the dilation and the translation

Fix one possible width $`n`$ in the dyad. We use the exact binary-partition census for exponent $`\delta`$. Outside $`X^{2\delta+o(1)}`$ primes, every $`x`$ with $`|S_n(x)|\le p^\delta`$ has a lift $`u`$ on a common catalogue of algebraic units of degree below $`n`$ and Mahler measure bounded by a constant depending only on $`\delta`$. Reduction gives a bijection from the occupied endpoints $`S_n(u)`$ to $`S_n(x)`$. For high-order $`x`$ these lifts are nontorsion. To include arbitrary partners $`y`$, retain cyclotomic factors in the preliminary inverse, which applies to all nonzero marks before the order restriction. Their measure is one, and the pairwise endpoint norm tests used for exactness apply to these factors as well. The catalogue, counting every conjugate, has size $`X^{o(1)}`$. At each prime take one reduction place in the algebraic closure. Factoring every candidate polynomial into linear factors before reduction makes all its possible modular roots available at this same place. [Exact census and catalogue size](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group) · [Preliminary inverse over all nonzero marks](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

For each ordered pair of catalogue roots retain its two native supports $`A,B`$ if their sizes agree and satisfy $`2\le K=|A|=|B|\le(2X)^\delta`$. Put $`T_u=\sum_{j=0}^{n-1}u^j`$ and form the centered sets of algebraic integers

```math
 A_0=2A-T_u,\qquad B_0=2B-T_v.
```

Each centered point is a sum of the powers with coefficients $`\pm1`$. Flipping all bits proves $`A=T_u-A`$, hence $`2\sum_{z\in A}z=KT_u`$, and likewise for $`B`$. Take a nonzero point $`s\in A_0`$ and discard the primes dividing its norm. If $`B=a+cA`$ after reduction, summing the affine map on the distinct endpoints and using $`K<p`$ gives $`T_v=2a+cT_u`$ modulo the chosen place. Thus $`B_0=cA_0`$ there and the modular scalar must be $`b/s`$ for some $`b\in B_0`$ with nonzero reduction.

For each native candidate $`b\ne0`$, if $`b A_0\ne s B_0`$ choose one $`w\in A_0`$ with $`bw\notin sB_0`$. Such a witness exists because the two sets have the same cardinality. Discard primes dividing any of the $`K`$ nonzero norms of $`bw-st`$ with $`t\in B_0`$. At a surviving prime the scalar corresponding to this candidate cannot induce an equivalence. For every genuine candidate, $`c_*=b/s`$ and $`a_*=(T_v-c_*T_u)/2`$ give a native affine map from $`A`$ onto $`B`$. Its parameters reduce to the observed scalar and intercept, since $`2`$ and $`s`$ are invertible at the chosen place. This proves that every finite alignment lifts, including each particular self-alignment.

There are at most $`1+K^2`$ tests per ordered pair. The norms can all be taken in $`\mathbb Q(u,v)`$, of degree at most $`n^2`$. At each embedding, every centered endpoint has modulus at most $`n M_0^{n-1}`$ for the common Mahler cap $`M_0`$. Thus each test has log absolute norm $`O_\delta(n^3)`$, and contributes at most polynomially many primes in the dyad. The total is $`X^{2\delta+o(1)}`$, including all root pairs and the boundedly many widths. Apply the native classification and self-alignment result and then reduce the four explicit identities. This proves the theorem.

For the simultaneous $`p^{1/2-o(1)}`$ consequence, take fixed $`\delta_j\uparrow1/2`$. In each sufficiently large dyad the union of the first $`j`$ exceptional sets has relative prime proportion at most $`1/j`$. Let $`j`$ increase stepwise with the dyad index so that this bound holds. The retained primes have relative density one, and every extra symmetry there forces $`K>p^{\delta_j}`$.

## Explicit tests for a fixed source

For a pair of algebraic units $`u,v`$ with $`u`$ nontorsion, let $`L=\mathbb Q(u,v)`$, $`D=[L:\mathbb Q]`$, $`d_u=[\mathbb Q(u):\mathbb Q]`$ and $`d_v=[\mathbb Q(v):\mathbb Q]`$. At any odd prime $`p`$ with scalar reductions of both at a common place, put $`n=\lfloor\log_2p\rfloor\ge2`$. All affine alignments between the reduced supports lift whenever

```math
 (2n^2)^D\big(M(u)^{D/d_u}M(v)^{D/d_v}\big)^{n-1}\lt p.
```

Indeed the left side bounds the absolute norm of every test $`bw-st`$. At an embedding $`\sigma`$, products of two centered points, one at each input, have modulus at most $`n^2\max(1,|\sigma u|)^{n-1}\max(1,|\sigma v|)^{n-1}`$. The same norm bound covers individual nonzero anchors and binary differences at either input, making both supports injective. Also $`K\le 2^n<p`$ for odd $`p`$, so summing the affine map determines its intercept. In particular, **at every sufficiently large prime**, every scalar reduction of every fixed nontorsion $`u`$ with $`M(u)<\sqrt2`$ has exactly the two specified self-maps. This includes Lehmer’s degree-ten Salem number. Another instance is a pair generating the same field and satisfying $`M(u)M(v)<2`$. The bound involves the degree of the compositum when the two fields differ.

For a fixed nontorsion unit $`u`$ with a real conjugate and $`M(u)<2`$, only $`O_u(1)`$ primes per dyad can give an extra self-symmetry at a scalar reduction, hence at most $`O_u(\log X)`$ primes up to $`X`$. For all sufficiently large primes every nonzero original binary difference survives reduction because its norm has magnitude at most $`n^{d_u}M(u)^{n-1}<p`$. At each width form one algebraic integer, using distinct centered endpoints with unit weights,

```math
 Q_n(u)=\sum_{a\in 2S_n(u)-T_u}a^2.
```

At the real embedding it is positive because at least one centered point is nonzero. At every embedding its modulus is at most $`2^n n^2\max(1,|\sigma u|)^{2(n-1)}`$. Its nonzero norm has log absolute value $`O_u(n)`$, so only $`O_u(1)`$ prime divisors can lie in the dyad. At every other prime, injectivity gives the exact reduced quadratic moment. A centered scalar symmetry $`c`$ preserves it and therefore satisfies $`c^2=1`$. This handles the entire range $`M(u)<2`$ for these fixed sources, with the stated exceptional count.

## One Fourier modulus of the uniform law on occupied residues

Give each **distinct** endpoint equal probability, and put $`U_A(h)=|A|^{-1}\sum_{a\in A}\exp(2\pi i h a/p)`$. At every odd prime, suppose $`A,B\subset\mathbb F_p`$ are nonempty, proper and centrally symmetric. For nonzero frequencies $`s,t`$,

```math
 |U_A(s)|=|U_B(t)|\quad\Longleftrightarrow\quad sA\text{ is a translate of }tB.
```

To see this, subtract the center of symmetry of each scaled set. The Fourier sums of the resulting sets $`A',B'`$ are real at frequency one. For rational coefficients $`f_j`$, the identity $`\sum_{j=0}^{p-1} f_j\exp(2\pi i j/p)=0`$ says that all $`f_j`$ are equal, by the minimal polynomial $`1+T+\cdots+T^{p-1}`$. With the same sign of the Fourier sums, apply this to the difference of the two normalized indicators. Its total is zero, so the indicators coincide. With opposite signs, their sum would be constant with value $`2/p`$. This would force $`|A'|,|B'|\ge p/2`$ pointwise on their supports. Since $`p`$ is odd both sizes would exceed $`p/2`$, and at a common point the sum would be greater than $`2/p`$ since both sets are proper. Translates preserve Fourier moduli, proving the converse.

Consequently a single nonconstant singular value of convolution by the uniform law on $`S_n(x)`$ identifies a high-order $`x`$ with $`|S_n(x)|\le p^\delta`$ up to the four choices above, against every competing multiplier at the primes of the theorem. The converse holds for the spectra as sets. Properness is automatic because $`2^n<p`$. For one $`x`$ all its nonconstant moduli have multiplicity exactly two, from opposite frequencies. In field terms $`|U_{S_n(x)}(1)|^2`$ generates $`\mathbb Q(\zeta_p+\zeta_p^{-1})`$, because its Galois conjugates indexed by sign classes of frequencies are distinct. The earlier all-prime spectral recognition result uses the law of fair binary words, weighting an endpoint by its number of representing words. [Recognition for the word-weighted law](../../solved-conjectures/research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md)
