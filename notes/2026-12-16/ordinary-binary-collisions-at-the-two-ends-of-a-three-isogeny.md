# Ordinary binary collisions at the two ends of a three-isogeny

Let $`p>3`$ be prime, $`x,y\in\mathbb F_p^\times`$, and suppose
$`\Phi_3(x^{-1},y^{-1})=0`$ for the classical modular polynomial. Thus the
reciprocal multipliers are the invariants of two elliptic curves joined
over the algebraic closure by a cyclic three-isogeny. For $`z\in\mathbb F_p`$
write $`Y_m(z)`$ for the number of distinct sums of subsets of
$`1,z,\ldots,z^{m-1}`$. Write $`K_m(z)`$ for the reciprocal of the probability
that two independent fair binary sums agree, so $`Y_m(z)\ge K_m(z)`$.
Neither endpoint needs a lower bound on its multiplicative order.

* **At every prime**, if $`73(r-1)(s-1)\le\log_2 p`$, then
  $`Y_r(x)=2^r`$ or $`Y_s(y)=2^s`$. At equal widths this gives full
  dissociation at one endpoint through
  $`1+\lfloor\sqrt{(\log_2 p)/73}\rfloor`$.
* With $`n=\lceil\log_2p\rceil`$ and $`a=\lfloor\log_2 n\rfloor`$,
  at one endpoint at most $`e^4p/2^{a-1}`$ frequencies have an exponential
  sum of modulus at least $`a-1`$, for every sufficiently large prime.
* For any fixed $`\omega(n)\to\infty`$, at a set of primes of relative
  density one **every** such pair satisfies
  $`K_n(x)K_n(y)\ge p/(n^2\omega(n))`$. In particular one endpoint has at
  least $`\sqrt p/(n\sqrt{\omega(n)})`$ distinct ordinary subset sums.

The general fixed-curve estimate allows a finite set of algebraic source
pairs and assumes both orders are at least $`n`$ for its bound at this
precision. On the three-isogeny curve there are **no simultaneous
characteristic-zero binary collisions**, even for roots of unity. This
also gives the all-prime width bound. [General fixed-curve estimate](finitely-many-source-pairs-for-slow-ordinary-binary-words-on-a-fixed-curve.md#a-bound-within-a-factor-of-the-square-of-the-width)

## An integral obstruction at both endpoints

There are no nonzero algebraic integers $`u,v`$ with $`\Phi_3(u,v)=0`$ for
which every conjugate of both coordinates has modulus at most two.
To prove this, write $`c_{ij}=[X^iY^j]\Phi_3(X,Y)`$ and
$`c=c_{10}=c_{01}=1855425871872000000000`$. The coefficient table gives

~~~math
 \begin{aligned}
 \sum_{i+j\ne1}|c_{ij}|2^{i+j}
    &=3087150189598510912< c/600,\\[2pt]
 \sum_{i,j}|c_{ij}|2^{i+j}
    &=7424790637677598510912<2^{73},\\[2pt]
 \Phi_3(T,-T)
    &=T^2(T^4+2590058000T^2+771751936000000000).
 \end{aligned}
~~~

At each embedding of $`\mathbb Q(u,v)`$ the equation gives
$`|u+v|<1/600`$. Its integer norm forces $`u+v=0`$. But
$`2^4+2590058000\cdot2^2<771751936000000000`$, so the last polynomial
cannot vanish for $`0<|T|\le2`$. This proves the obstruction.
The table records one coefficient for each symmetric pair of monomials.
[Sutherland's classical level-three coefficient table](https://math.mit.edu/~drew/modpolys/jfiles/phi_j_3.txt)

For two nonzero differences of binary words, trim any initial monomials
and change the overall signs so the resulting polynomials $`F,G`$ are
monic with unit constant terms. Every complex root $`\alpha`$ is an
algebraic unit with $`|\alpha|,|\alpha^{-1}|<2`$. Indeed the leading term
strictly exceeds the sum of the absolute values of the other terms
whenever $`|\alpha|\ge2`$. Apply the same argument to the reversal.
Consequently

~~~math
 R(F,G)=\prod_{F(\alpha)=0}\ \prod_{G(\beta)=0}
            \Phi_3(\alpha^{-1},\beta^{-1})
 \quad\text{satisfies}\quad
 1\le |R(F,G)|<2^{73(\deg F)(\deg G)}
~~~

for positive degrees, with roots counted with multiplicity. Each factor
is nonzero by the obstruction, and their product is a Galois-invariant
algebraic integer. When either normalized word is constant, the empty
product equals one and that word has no nonzero modular root. If
$`F(x)=G(y)=0`$ in $`\mathbb F_p`$, reduction of the two complete root lists
at any prime above $`p`$ gives the full modular root lists, including $`x,y`$.
The corresponding factor vanishes, so $`p\mid R(F,G)`$. The two collision
degrees are at most $`r-1,s-1`$, proving the asserted width bound.

There is a linear width at the original multiplier for edges with
$`y=g(x)`$, where $`g(T)`$ is any one of $`T,-T,T^{-1},-T^{-1}`$. For a
nonconstant normalized word $`F`$ replace the double product by
$`\prod_{F(\alpha)=0}\Phi_3(\alpha^{-1},g(\alpha)^{-1})`$. Each term again
has both coordinates and all their conjugates of modulus less than two.
This nonzero integer has absolute value less than $`2^{73\deg F}`$,
and a collision at $`x`$ makes it divisible by $`p`$. Thus
$`Y_m(x)=2^m`$ through $`m=1+\lfloor(\log_2p)/73\rfloor`$, and
$`Y_n(x)\ge p^{1/73}`$. For example $`j=8000`$ is a loop of this graph at
every prime $`p>5`$, as $`\Phi_3(8000,8000)=0`$.

## The near-maximal frequency bound

For $`e(t)=\exp(2\pi i t)`$ put

~~~math
 N_p(z)=\#\left\{\xi\in\mathbb F_p:
        \left|\sum_{j=0}^{a-1}e(\xi z^j/p)\right|\ge a-1\right\}.
~~~

For large $`p`$ the equal-width bound applies at $`m=a-1\ge2`$. At an endpoint
with $`Y_m(z)=2^m`$ one has $`z\ne1`$. For a counted frequency write
$`z_j=e(\xi z^j/p)`$ and let $`w`$ be the unit complex number pointing in the
direction of their sum. Then $`\sum|z_j-w|^2\le2`$ and hence
$`\sum_{j<m}|z_{j+1}-z_j|^2\le8`$. Also $`|z_{j+1}+z_j|\ge1`$, since the
other $`a-2`$ terms have sum of modulus at most $`a-2`$. Thus
$`q_j=|z_{j+1}+z_j|^2/4`$ lies in $`[1/4,1]`$ and $`\sum(1-q_j)\le2`$.
The inequality $`\ln q\ge-2(1-q)`$ there gives $`\prod q_j\ge e^{-4}`$.
This product is the squared modulus of the characteristic function of
the fair width-$`m`$ sum evaluated at $`(z-1)\xi`$. Its average over all
frequencies is the fair collision probability by orthogonality. Here
that probability is exactly $`2^{-m}`$, proving $`N_p(z)\le e^4p/2^{a-1}`$.
[Adjacent-difference frequency estimate](the-near-maximal-frequency-count-after-a-modular-transformation-of-the-multiplier.md#the-sharp-unconditional-bound-for-two-adjacent-multipliers)

## The full-width product on density-one primes

For each prime $`2^{n-1}<p\le2^n`$ admitting an edge, choose a pair
$`(x_p,y_p)`$ with the largest product of its two fair collision
probabilities. Draw two independent differences of fair width-$`n`$
binary words. Unless one draw is identically zero, all primes at which
both differences vanish on the chosen pair divide the same nonzero
integer $`R(F,G)`$. By the bound above there are at most $`73(n-1)`$ such
primes. The probability of at least one zero draw is at most $`2^{1-n}`$,
and its contribution to the expected prime count is at most two.
Independence therefore gives

~~~math
  \sum_{2^{n-1}< p\le2^n\, :\, p\text{ admits an edge}}
       \frac{1}{K_n(x_p)K_n(y_p)}\le 73(n-1)+2 .
~~~

At most $`O(2^n/(n\omega(n)))`$ primes in that dyad can have an edge
with $`K_n(x)K_n(y)<p/(n^2\omega(n))`$. The prime number theorem makes
this an $`o(1)`$ fraction of its primes, proving the density-one assertion.
On the four signed self or inverse loci the single-word product above
has log size less than $`73(n-1)\ln2`$, so each nonzero draw hits at most
73 dyadic primes for each fixed $`g`$. A zero draw costs at most one in
expectation. Choosing the worst $`x_p`$ for each $`g`$ gives
$`\sum_p 1/K_n(x_p)\le74`$ for that locus. Taking the union of the four
exceptional prime sets proves $`K_n(x)\ge p/(n\omega(n))`$ on density-one
primes at every one of these multipliers.

These estimates distinguish the two ends of an edge. A bound at one
specified arbitrary multiplier still requires a way to control its
companion.

## A Fourier coefficient at one end controls both ordinary words at every prime

Fix $`k\ge1`$ and $`e>0`$. Suppose $`x`$ has order at least $`(\log_2p)\log_2\log_2\log_2p`$ and some degree-$`k`$ polynomial phase of the fair width-$`n`$ sum at $`x`$ has modulus at least $`1-p^{-2e}`$. At every sufficiently large prime, for **every** endpoint $`y`$ of a three-isogeny as above, the following hold:

* At $`x`$ the whole binary partition is that of a nontorsion unit of degree $`d<1/e`$ and measure less than two. In particular it has at least $`\exp(c_{k,e}n)`$ distinct sums.
* At $`y`$ all binary sums are distinct through width $`1+\lfloor e\log_2(p)/73\rfloor`$ (or the full width if shorter). Moreover for the fair sum $`Z_y`$ at width $`n`$ one has $`\max_{t\ne0}|\mathbb E e_p(t Z_y)|\le1-c'_{k,e}`$ for a fixed $`c'_{k,e}>0`$.

The first assertion is the [polynomial-phase recovery theorem](fourier-bias-of-a-power-of-one-ordinary-subset-sum.md#recovering-all-the-ordinary-subset-sum-equalities). Its fixed finite list of marked polynomials $`P`$ has $`k\log_2 M(P)+ed\le1`$. Every root $`\alpha`$ is a unit, and $`\alpha`$ and its inverse have all conjugates of modulus less than two. Thus $`R(P,G)`$ in the integral obstruction above is nonzero for every normalized signed word $`G`$, even though $`P`$ itself need not be signed. A collision at $`y`$ would force $`p\mid R(P,G)`$, giving the stated injective width.

For the Fourier bound, the possible $`y`$ reduce from a fixed finite set of nonzero algebraic numbers $`\beta`$. Indeed, eliminate $`U`$ from $`P(U)`$ and the ordinary polynomial obtained by clearing denominators in $`\Phi_3(U^{-1},V^{-1})`$. Its nonzero roots are precisely the candidate neighbors. The polynomial is nonzero since $`\Phi_3`$ is monic in its second argument; finitely many exceptional leading coefficients or contents can be excluded. Each candidate has Mahler measure at least two. Otherwise it would be a unit (its primitive polynomial's leading and constant coefficients have modulus at most its measure), and $`\beta^{-1}`$ and $`\alpha^{-1}`$ would contradict the integral obstruction.

Here is a trace bound including nonunits, needed because a neighboring invariant may have denominators. Fix one $`\beta`$ with primitive irreducible polynomial $`Q`$ and positive leading coefficient $`b`$. Write $`D=\deg Q`$ and $`J_s=\sum_{i<s}\mathbb Z\beta^i`$ in $`K=\mathbb Q(\beta)`$. For $`s\ge D`$ its covolume in embedding space is $`\mathrm{covol}(J_D)b^{-(s-D)}`$. In fact adjoining $`\beta^s`$ gives a quotient of order exactly $`b`$, by Gauss's lemma and the shift of $`Q`$ of degree $`s`$. For all sufficiently large reducing primes, reduction on $`J_s`$ at $`y`$ is defined, and its kernel $`I_s`$ has index $`p`$. Denote the full ring of integers by $`O_K`$.

Suppose all phases $`t y^i/p`$ at $`0\le i<n`$ have centered readings of magnitude at most $`v<1/\|Q\|_1`$, with $`t\ne0`$. Their recurrence $`Q`$ holds over the reals because each integer carry has magnitude less than one. They are therefore $`\mathrm{Tr}(\gamma\beta^i)`$ for some nonzero $`\gamma\in K`$, since the first $`D`$ rational readings specify a rational trace functional on a basis. This functional takes integer values on $`I_n`$. Fix an integer $`A>0`$ with $`A O_K\subseteq J_D`$ and an integer $`B>0`$ with $`B O_K^\vee\subseteq O_K`$, where the dual uses the field trace. For $`s=n-D+1`$, one has $`A O_K I_s\subseteq I_n`$ by multiplication and reduction. Thus $`AB\gamma I_s\subseteq O_K`$. Comparing covolumes and using the displayed index formula gives $`|N\gamma|\gg_Q b^n/p`$. Inverting the fixed Vandermonde matrix on the first and last $`D`$ readings gives $`|\sigma\gamma|\ll_Q v/\max(1,|\sigma\beta|^{n-1})`$. Multiplication over the embeddings proves $`v^D\gg_Q M(Q)^n/p`$.

If the fair Fourier coefficient has modulus at least $`1-L`$, each of its cosine factors has modulus at least $`1-L`$, so every centered reading is $`O(\sqrt L)`$. For each candidate neighbor $`M(Q)^n\ge2^n\ge p`$. Thus sufficiently small $`L`$ contradicts the trace bound. Taking the minimum over the finite list gives the claimed uniform separation from one, with no order hypothesis on $`y`$.
