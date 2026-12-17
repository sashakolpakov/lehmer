# How many ternary affine subspaces can describe the ordinary collisions?

Take $`p>3`$ prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$. Write $`Y`$ for the number of subset sums of $`1,x,\ldots,x^{n-1}`$. Use the centered representative $`[t]\in\{-1,0,1\}`$ for $`t\in\mathbb F_3`$ and put

~~~math
 f(v)=\sum_{j=0}^{n-1}x^j[v_j]\pmod p,\qquad R=f^{-1}(0).
~~~

The elements of $`R`$ are exactly the differences of binary words with equal endpoints. An affine flat is a translate of an $`\mathbb F_3`$-linear subspace. Let $`s`$ be the smallest number of occupied positions in a nonzero member of $`R`$. If $`R=\{0\}`$, then $`Y=2^n`$ and no test is necessary.

**Exact covers.** If $`R`$ is the union of $`K`$ affine flats contained in $`R`$, then

~~~math
         \ln Y\ge n\ln2-\frac ns\ln(1+2^{1-s})-\ln K .               \tag{1}
~~~

At $`\mathrm{ord}_p(x)\ge n`$, any $`s\le4`$ already gives $`Y>e^{n/55}`$. Thus every family admitting exact covers with $`K\le e^{\kappa n}`$ has a uniform positive exponent whenever $`\kappa<\ln2-\ln(17/16)/5`$. One can take the lesser of $`1/55`$ and the difference between this threshold and $`\kappa`$. [Growth from a signed relation of coefficient cost at most four](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

**Covers allowing errors.** Let $`b`$ be the largest size of a subset of the positions with all its binary sums distinct. Let $`D`$ be the difference of two independent uniform binary words. Suppose $`K`$ flats together capture at least a fraction $`\eta>0`$ of the probability of $`D\in R`$. Require each flat to have at least a fraction $`\delta>0`$ of its points in $`R`$, in the uniform measure on the flat. There is an absolute $`C`$ such that

~~~math
 \ln Y\ge \frac{n\ln2}{2}-\ln(K/\eta)
                    -C\frac nb\ln(1/\delta).                           \tag{2}
~~~

At all sufficiently large primes of multiplier order at least $`n`$ one has $`b\gg n(\ln\ln n)^2/(\ln n)^3`$. Thus for any fixed $`\epsilon>0`$, the bounds $`K/\eta\le e^{((\ln2)/2-\epsilon)n}`$ and $`\ln(1/\delta)=o(n(\ln\ln n)^2/(\ln n)^3)`$ imply $`Y\ge e^{(\epsilon-o(1))n}`$. The flats may contain a vanishing fraction of correct returns.

## The coordinates of an exact flat

Write a flat in a fiber of $`f`$ as the image of an affine injection from $`\mathbb F_3^d`$. Group its nonconstant coordinates according to proportionality of their linear functionals. In a given group the coordinates have the form $`\varepsilon_i(L(t)+c_i)`$ for one nonzero linear functional $`L`$, signs $`\varepsilon_i=\pm1`$, and offsets $`c_i\in\mathbb F_3`$. Average the constant endpoint on each hyperplane $`L(t)=u`$, taking averages in $`\mathbb F_p`$. Every nonproportional functional is uniform there. Therefore this group's own contribution is constant as $`u`$ varies. Write $`A_j=\sum_{i:c_i=j}\varepsilon_i x^i`$ within the group. The three values of $`\sum_j A_j[u+j]`$ have mean zero. Equality of the values, and $`p>3`$, give $`A_0=A_1=A_2`$.

If the common value is zero, any occupied offset class supports a signed relation. If it is nonzero, subtract the sums of two offset classes to get one. Hence each group has size at least $`s`$. In particular $`d\le n/s`$. This argument applies to arbitrary lists of nonzero residues with their own shortest signed relation.

Under $`D`$ each coordinate is zero with probability $`1/2`$ and each sign with probability $`1/4`$. A point has mass $`2^{-n}2^{-|\mathrm{supp}(v)|}`$. Choose $`d`$ groups giving a basis of the functionals and discard the penalties for nonzero entries outside those groups. On a group of size $`m`$, summing its penalties over its three values gives $`2^{-m}(2^{m_0}+2^{m_1}+2^{m_2})`$, where $`m_i`$ are the offset counts. Convexity bounds this by $`1+2^{1-m}`$. The basis values vary independently over the flat. Its mass is thus at most $`2^{-n}(1+2^{1-s})^{n/s}`$. Finally $`\Pr(D\in R)\ge1/Y`$ by Cauchy–Schwarz on the binary endpoint probabilities. Summing over the cover proves (1).

## Flats containing only a fraction of true relations

In fact for every affine flat $`U`$ of dimension $`d`$ and every residue $`y`$, there is an absolute $`c>0`$ such that

~~~math
 \frac{|U\cap f^{-1}(y)|}{|U|}
       \le \exp\!\left(-c\,\frac bn(2d-n)_+\right).                 \tag{3}
~~~

Choose $`d`$ positions $`I`$ whose coordinates parametrize the flat. Write $`V`$ for its direction space and let $`W`$ be the vectors in $`V`$ vanishing outside $`I`$. Its dimension $`h`$ is at least $`(2d-n)_+`$. For independent uniform $`t\in U`$ and $`v\in W`$, the points $`t,t+v`$ are conditionally independent and uniform in their common coset of $`W`$. If $`\delta_y`$ is the left side of (3), Jensen's inequality applied to the density of that fiber within the coset gives $`\delta_y^2\le\Pr(f(t+v)=f(t))`$.

Fix $`v`$ and let $`T`$ be its support. The coordinates of $`t`$ on $`I`$ are uniform and independent. At $`j\in T`$, the difference of centered lifts after adding $`v_j`$ is $`[v_j](1-3B_j)`$, with independent Bernoulli variables $`B_j`$ of parameter $`1/3`$. A largest dissociated set of $`b`$ power positions has an integer translate meeting $`T`$ in at least $`b|T|/(2n)`$ positions, by averaging over the $`2n-1`$ possible shifts of intersecting pairs. Its common shift multiplies every generator by the same nonzero scalar. Signing individual generators also preserves distinctness of binary sums by complementing the corresponding bits. Conditional on the other bits, an equality of the two endpoints therefore has probability at most $`(2/3)^{b|T|/(2n)}`$.

Choose $`h`$ independent coordinate functionals on $`W`$. For uniform $`v`$ their nonzero count is binomial with parameters $`h,2/3`$ and is at most $`|T|`$. Consequently

~~~math
 \delta_y^2\le
 \left(\tfrac13+\tfrac23(2/3)^{b/(2n)}\right)^h .
~~~

Since $`b/n\le1`$, this implies (3) with an absolute constant. In particular a flat containing a fraction $`\delta`$ of true returns has dimension at most $`n/2+C'(n/b)\ln(1/\delta)`$. The $`D`$-mass of any flat of dimension $`d`$ is at most $`2^{-(n-d)}`$: condition on the $`d`$ parametrizing coordinates, then each remaining independent coordinate must take one prescribed value. Sum over the $`K`$ flats and use their captured mass $`\eta\,\Pr(D\in R)\ge\eta/Y`$ to obtain (2).

For the uniform lower bound on $`b`$, the all-prime estimate gives $`(\ln Y)/n\gg(\ln\ln n/\ln n)^3`$ at eligible multipliers. Also $`Y\le\sum_{j\le b}\binom nj\le(en/b)^b`$. For the first inequality, choose the lexicographically first representative for each binary sum. A shattered set of coordinates must be dissociated, since a larger pattern representing the same sum as a smaller one on those coordinates could be replaced. Apply the Sauer–Shelah lemma. Inverting $`t\ln(e/t)`$ for $`t=b/n`$ gives the asserted estimate. [All-prime lower bound and its arithmetic input](how-accurately-a-fixed-elliptic-point-measures-the-original-cyclic-growth-rate.md#counting-the-corrections-to-sign-digits) · [Shattering argument for the binary support](../2026-12-15/disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-lower-bound-for-every-list)

In particular, the ternary linear span $`V_R`$ of **all** true relations has codimension at most $`\log_2 Y`$, since $`1/Y\le\Pr(D\in V_R)\le 2^{-\mathrm{codim}(V_R)}`$. At every eligible multiplier with $`Y\le 2^{n/4}`$, formula (3) gives

~~~math
     \frac{|R|}{|V_R|}\le e^{-cb/2}
       \le \exp\!\left(-c' n\frac{(\ln\ln n)^2}{(\ln n)^3}\right)
~~~

for all sufficiently large primes. Thus the linear span accepts a vanishing fraction of genuine collisions among the vectors it accepts, even though it contains every genuine one.

## Exact count when the whole relation set is linear

Suppose $`R`$ is an $`\mathbb F_3`$-linear subspace. A primitive relation is a nonzero signed relation with inclusion-minimal support. If $`u,w\in R`$, reducing their sum coordinatewise to centered representatives subtracts three times the sign on those occupied coordinates where they agree. Because $`u,w,u+w`$ all have endpoint zero and $`p>3`$, these equal-sign coordinates, in their original signs, form a relation. Apply this also to $`u,-w`$. If $`u`$ is primitive and $`w`$ meets its support, then $`w`$ agrees with $`u`$ on its entire support up to a common sign. Thus distinct primitive supports are disjoint. Subtracting primitive relations decomposes every relation into such disjoint blocks, with independent signs.

For consecutive powers, translate any primitive relation left until its first position is zero. The relation stays primitive because any relation on a smaller support could be translated back. All such normalized primitives therefore coincide up to a global sign, since they meet at zero. Write $`\ell`$ for the last occupied position of the normalized primitive and $`s`$ for its support size. All $`n-\ell`$ fitting translates are primitive and disjoint, and they exhaust the possibilities. On each such block exactly two complementary binary patterns coincide and every other pattern gives its own sum. The other positions are free. Distinct choices of the local endpoint classes give distinct global sums, by the decomposition of every relation. Hence

~~~math
             Y=2^{n-(n-\ell)s}(2^s-1)^{n-\ell}.
~~~

In particular $`Y\ge3^{n/2}`$, since $`s\ge2`$ and $`(2^s-1)^{1/s}\ge\sqrt3`$. The general positive-growth problem would require ruling out slower inputs outside these descriptions. Neither the linearity of $`R`$ nor a sufficiently economical cover follows from its definition.
