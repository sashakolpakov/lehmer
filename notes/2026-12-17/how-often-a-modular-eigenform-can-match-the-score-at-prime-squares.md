# How often a modular eigenform can match the score at prime squares

Let $`G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1`$, where $`P`$ ranges over minimal polynomials of nontorsion algebraic units, $`P^{[j]}`$ raises its roots to the $`j`$th power with multiplicity, and the norm sums absolute coefficients. Write $`\tau_0`$ for the degree-ten Lehmer number. A **drop** means that some nontorsion algebraic unit has Mahler measure smaller than $`\tau_0`$. Define the bits and their series by

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 S(q)=\sum_{\substack{m\ge1\\m\ {\rm odd}}}c_m q^{m^2}.
~~~

Consider a fixed normalized cuspidal newform or normalized holomorphic Eisenstein eigenform $`f`$ of integral weight $`k\ge2`$, finite level $`N`$ and nebentypus $`\varepsilon`$. Fix a prime above two in its coefficient field and write $`a_j`$ for its reduced positive-index Fourier coefficients in a finite field $`\mathbb F_Q`$ of characteristic two. Agreement at an index means equality in this field, using the natural copy of $`\mathbb F_2`$ for the bits. A good prime in this note satisfies $`p\nmid 2N\cdot31`$. Densities are natural densities among primes.

**Theorem.** If a drop occurs, the greatest prime-square agreement density attainable by one fixed $`f`$ is exactly $`2/3`$. This maximum is attained separately in the cuspidal and Eisenstein classes, in both cases at weight two. If the benchmark has least measure, the maximum is one, attained by the weight-twelve discriminant $`\Delta`$. Thus an agreement of upper density strictly greater than $`2/3`$ for any one fixed comparison form rules out a drop.

The score input is that $`c_{hm}\le c_m`$ for positive $`h,m`$. At the benchmark $`c_m=\mathbf1_{31\nmid m}`$. After a drop the bits have finite support. For $`31\nmid m`$ and $`m\ge2`$, a one certifies equality of the minimum with the benchmark score at width $`64m^6`$. These facts follow from the integral parity and the persistence of a strict score improvement under multiplication of the index. [Score comparison and the seeded parity bits](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

On the benchmark branch the entire $`S`$, including all square indices divisible by $`31^2`$, equals the reduction of the weight-twelve cusp form $`\Delta(z)+\Delta(961z)`$. Indeed the second term removes exactly the odd squares whose square roots are divisible by $`31`$. On the drop branch $`S`$ is a finite polynomial with first coefficient one.

## Counting prime-square zeros

At a good prime let $`t=a_p`$ and let $`d`$ be the nonzero reduction of $`\varepsilon(p)p^{k-1}`$. The Hecke recurrence gives $`a_{p^2}=t^2+d`$. The residual Galois representation has Frobenius characteristic polynomial $`X^2-tX+d`$. For Eisenstein eigenforms the representation is the direct sum of the two reduced inducing characters, including the cyclotomic twist on the second. Write $`H\subseteq {\rm PGL}_2(\mathbb F_Q)`$ for the projective image, enlarging the finite field when necessary. [Modular Galois representations](https://math.stanford.edu/~conrad/modseminar/pdf/L01.pdf#page=3) · [Eisenstein eigenvalues](https://wstein.org/books/modform/modform/eisenstein.html)

Let $`\alpha,\beta`$ be the two nonzero eigenvalues in a splitting field. For unequal roots, setting $`z=\alpha/\beta`$ gives $`a_{p^2}=\beta^2(z^2+z+1)`$, zero precisely when $`z`$ has order three. This is also the order of projective Frobenius in that case. For equal roots the coefficient equals $`d\ne0`$ and the projective order divides two. Therefore the density of prime-square zeros is exactly

~~~math
       \frac{\#\{g\in H:g\ {\rm has\ order}\ 3\}}{|H|}.
~~~

This uses Chebotarev for the finite Galois extension cut out by the projective representation. [Chebotarev density theorem](https://math.uni.lu/wiese/notes/GalRep.pdf#page=11)

The ambient projective group has order $`Q(Q-1)(Q+1)`$. Its cyclic split torus of order $`Q-1`$ comes from diagonal matrices, and its cyclic nonsplit torus of order $`Q+1`$ comes from multiplication by $`\mathbb F_{Q^2}^{\times}`$ modulo scalars. Exactly one of $`Q-1,Q+1`$ is divisible by three, so the corresponding torus contains a full Sylow $`3`$-subgroup of the ambient group. It follows that the Sylow $`3`$-subgroups of $`H`$ are cyclic. If $`3\mid |H|`$, each Sylow subgroup $`P`$ has two elements of order three and at most $`|H|/|P|`$ conjugates. Hence the count is at most $`2|H|/|P|\le 2|H|/3`$. If $`3\nmid|H|`$, the count is zero. After a drop the target coefficient $`c_p`$ vanishes for every sufficiently large prime, proving the upper bound.

## Forms attaining the bound

For a cuspidal example, take the elliptic curve $`E:y^2=x^3-3x+1`$ over $`\mathbb Q`$. Its three nonzero two-torsion points have $`y=0`$. The cubic has neither $`1`$ nor $`-1`$ as a root and has discriminant $`81`$. Its splitting field is therefore cyclic of degree three, with Galois group acting faithfully on those three points. The associated normalized weight-two cuspidal newform has this mod-two Galois representation. At good primes the cubic either splits completely or stays irreducible. The split case has density $`1/3`$ and gives $`a_{p^2}=1`$. The irreducible case has density $`2/3`$ and gives $`a_{p^2}=0`$. Indeed the residue field for the coefficients is $`\mathbb F_2`$, and only the nonidentity elements of the cyclic image have order three. Thus this same curve has agreement density $`1/3`$ at the benchmark and $`2/3`$ after a drop. [Modularity of elliptic curves over the rationals](https://math.stanford.edu/~conrad/papers/tswfinal.pdf#page=1)

For an Eisenstein example choose an order-three Dirichlet character $`\chi`$ modulo seven. Both $`\chi`$ and $`\chi^{-1}`$ are primitive and even. They define the normalized weight-two Eisenstein eigenform of level $`49`$ with those inducing characters. At primes away from two and seven its reduced eigenvalue ratio is $`\bar\chi(p)^2`$, since $`p=1`$ in the residue field. A primitive cube root retains order three in characteristic two. Four of the six invertible classes modulo seven have nontrivial ratio, so the form attains the same $`2/3`$ after a drop. At the benchmark $`\bar\Delta=\sum_{m\ {\rm odd},\,m\ge1}q^{m^2}`$ supplies agreement at every good prime square. [Normalized character Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Nicolas and Serre on the discriminant modulo two](https://arxiv.org/abs/1204.1036)

## Two coefficients at one prime

Fix a good prime $`p`$. For an odd prime exponent parameter $`r`$, the same Hecke recurrence gives

~~~math
 a_{p^{r-1}}=
 \begin{cases}
 (\alpha^r-\beta^r)/(\alpha-\beta), & \alpha\ne\beta,
 \\ r\alpha^{r-1}, & \alpha=\beta.
 \end{cases}
~~~

For distinct roots this is zero exactly when their ratio has order $`r`$. For equal roots it is nonzero. Consequently at most one odd prime $`r`$ can give a zero, for this fixed $`f,p`$. After a drop, the corresponding coefficients of $`S`$ are eventually zero, so infinitely many agreements as $`r`$ runs over odd primes exclude a drop. The discriminant attains all these agreements at the benchmark.

There is also a finite implication. Let $`r<s`$ be odd primes, and suppose $`f`$ agrees with $`S`$ at both $`p^{r-1}`$ and $`p^{s-1}`$. If $`c_{p^{(r-1)/2}}=0`$, multiplicative persistence gives $`c_{p^{(s-1)/2}}=0`$ too. Agreement would then require two vanishing Hecke coefficients, which is impossible. In particular matching $`p^2`$ and $`p^4`$ certifies $`c_p=1`$.

In general the resulting bit certifies the benchmark score at ordinary width $`j=64p^{3(r-1)}`$, hence $`G_j\ge\tau_0^j`$. For any prime $`\ell`$, set $`n=\lceil\log_2\ell\rceil`$ and take any $`x\in\mathbb F_\ell^\times`$ of order at least $`n`$. The single-width comparison gives

~~~math
 \#\left\{\sum_{i=0}^{n-1} e_i x^i:\ e_i\in\{0,1\}\right\}
     >e^{n/55}\qquad\text{whenever}\qquad n\le 2048p^{3(r-1)} .
~~~

Indeed the comparison covers $`n\le32j`$. The multiplier and field prime here may be chosen independently of the eigenform and its tested prime. Extending the finite bound to every width requires a proof that the actual score supplies agreements at unbounded indices. [Growth from one certified score width](ordinary-subset-growth-far-beyond-one-certified-score-width.md)
