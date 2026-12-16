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

## Isogenies between powers of the prescribed multiplier

Let $p>3$ be prime, $n=\lceil\log_2p\rceil$, $\operatorname{ord}_p(x)\ge n$, and $g=(\ln Y_n(x))/n$. If $\Phi_3(x^a,x^b)=0$ for some integers $1\le |a|,|b|\le n$, then
~~~math
                       Y_n(x)>\exp(n/128).
~~~
The same bound holds for arbitrary nonzero $a,b$ whenever the difference between the largest and smallest exponents of $\Phi_3(T^a,T^b)$ is at most $14n$. Both ends may be powers different from $x$. No prime averaging is needed.

On a set of primes of relative density one, both exponents may grow to $p^\delta$ for every fixed $0<\delta<1/3$. In that range even one edge forces $Y_n(x)\ge e^{c_\delta n}$ with $c_\delta>0$. The proof below also covers a prescribed list of exponent pairs and other curves.

### Intersecting a curve with its image under inversion

For a fixed integer polynomial $F(U,V)$, suppose its zero locus in the two-dimensional torus has no curve component in common with $F(U^{-1},V^{-1})=0$ over the complex numbers. Let $a,b$ be nonzero integers and let $S$ be the exponent span of $F(T^a,T^b)$. This Laurent polynomial cannot vanish identically, since the parametrized subtorus is invariant under inversion. Suppose $F(x^a,x^b)=0$ in the prime field. Then along any eligible sequence with $g\to0$,
~~~math
                           gS/n\ \ge\ \ln2-o(1).                     \tag{1}
~~~
Thus every such fixed curve, with $|a|+|b|\le Cn$ for fixed $C$, forces a positive exponential rate at the original multiplier.

To prove this, the all-prime inverse theorem supplies a nontorsion unit $\alpha$ whose minimal polynomial vanishes at $x$. With $d=[\mathbb Q(\alpha):\mathbb Q]$ and $H=\ln M(\alpha)$ it gives, for an absolute $C_0$ and all sufficiently small $g$,
~~~math
 H+(d/n)L\le g+C_0g^3,\qquad
 L=\ln(1/g)-\ln\ln(1/g)-C_0.
~~~
In particular $H\to0$, and Smyth's theorem makes $\alpha^{-1}$ a conjugate of $\alpha$. [Measured inverse estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

If $F(\alpha^a,\alpha^b)=0$, the point $(\alpha^a,\alpha^b)$ is in the intersection with the inverse curve by conjugation. Bézout gives a uniform degree bound on each coordinate, since all its conjugate pairs belong to that finite intersection. To pass the bound back through a possibly large power, put $K=\mathbb Q(\alpha^a)$ and $\gamma=\operatorname{Norm}_{\mathbb Q(\alpha)/K}\alpha$. Then $\gamma$ is a unit with $\gamma^a=(\alpha^a)^{[\mathbb Q(\alpha):K]}$, so it has infinite order. Multiplying the conjugates fiber by fiber gives $\ln M(\gamma)\le H$. Indeed $\log^+|z_1\cdots z_r|\le\sum_i\log^+|z_i|$ at each embedding of $K$, and each conjugate of $\gamma$ occurs at least once. Thus $K$ would contain a bounded-degree nontorsion unit of log measure at most $H$, contradicting the degree-dependent height bound for small $g$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Consequently $F(\alpha^a,\alpha^b)$ has nonzero integer norm divisible by $p$ for all sufficiently small $g$. Multiplication by a power of $\alpha$ preserves its absolute norm. Removing the lowest power of $T$ in the specialization gives
~~~math
           \ln p\le d\ln\|F\|_1+SH
           \le n(g+C_0g^3)\max\{\ln\|F\|_1/L,S/n\},
                                                         \tag{2}
~~~
where $\|F\|_1$ sums absolute coefficients. The inequality follows at each embedding from the coefficient sum and the degree $S$ of the shifted polynomial. Since $\ln p/n\to\ln2$, (1) follows.

### Explicit bound at three

The level-three correspondence is irreducible over the complex numbers, since it is the image of the connected modular curve $X_0(3)$. The table above shows that $F=\Phi_3$ and $F^*=U^4V^4 F(U^{-1},V^{-1})$ are distinct. Their $U^4$ coefficients are both one, whereas their $U^3V^3$ coefficients are $-1$ and $-770845966336000000$, respectively. They have no monomial factors. Thus their torus curves have finite intersection. The two total degrees are at most eight, so each coordinate has degree at most $64$. [Complex modular curves and modular polynomials, Elkies](https://people.math.harvard.edu/~elkies/xisog.pdf) · [Level-three coefficients](https://math.mit.edu/~drew/modpolys/jfiles/phi_j_3.txt)

Assume $g\le1/128$. For $n<256$ the successive two-point additions give $Y_n\ge n+1>e^{n/128}$, so take $n\ge256$. The fixed-scale inverse at $g\le1/55$ gives a marked unit of degree $d<n$ satisfying
~~~math
       \ln Y_n(\alpha)\le n(g+10^{-7}),\qquad
       (1-e^{-2H})/2\le g+10^{-7}.
~~~
Its first $d$ powers are rationally independent, giving $d\ln2\le n(g+10^{-7})$. Also $H<1/125$, since $1-e^{-2/125}\ge 2/125-(2/125)^2/2>2(1/128+10^{-7})$. The unit is reciprocal by Smyth. A native zero would yield the above nontorsion $\gamma$ with degree at most $64$ and log measure at most $H$. Its degree is at least two since rational units are torsion. Voutier gives $\ln M(\gamma)>2/\ln^3(192)>1/125$. Thus the norm in (2) is nonzero. [Fixed-scale inverse and estimate for native support](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

The coefficient table above gives $\|\Phi_3\|_1<2^{73}$. For $S\le14n$ the first inequality of (2) would give
~~~math
    (\ln p)/n\ <\ 73(1/128+10^{-7})+14/125
        \ <\ 11/16\ <\ (255/256)\ln2 .
~~~
This contradicts $\ln p>(n-1)\ln2$. For the original range of strides the bidegree gives $S\le4(|a|+|b|)\le8n$.

### Both exponents on a power scale

Fix the curve $F$ of (1) and $0<\delta<1/3$. There is a set of primes of relative density one on which all eligible $x$ satisfying $F(x^a,x^b)=0$ for some $1\le|a|,|b|\le p^\delta$ satisfy $g>t$, for some $t=t(F,\delta)>0$. As $\delta$ increases to $1/3$, one can take any fixed multiple strictly smaller than two of
~~~math
       \sqrt{(1-3\delta)\ln2\,\ln(1/(1-3\delta))}.
~~~
For a fixed $\delta$, the prime set and the chosen lower bound work simultaneously over the entire exponent box.

Indeed, on the dyad $2^{n-1}<p\le X=2^n$ the inverse theorem gives a common list of marked polynomials for all eligible $x$ with $g\le t$. For sufficiently small fixed $t$, its size for large $n$ is at most
~~~math
      \exp\left[\left(\tfrac18+o_{t\downarrow0}(1)\right)
                      nt^2/\ln(1/t)\right].
~~~
Each mark has degree at most $n$ and $H\le t+O(t^3)$. For sufficiently small $t$ depending on $F$, reciprocity and the bounded-degree norm argument above exclude native equalities for every exponent pair. For a fixed polynomial on this list choose one root $\alpha$. Every modular hit contributes a prime factor to the nonzero norm of $F(\alpha^a,\alpha^b)$, even when the choice of modular root varies. If $T=\lfloor X^\delta\rfloor$, the log of each norm is $O_F(n+T)$ uniformly and there are at most $4T^2$ pairs with nonzero exponents. Hence for each polynomial there are $O_F(T^2(n+T)/n)$ possible dyadic primes. Multiplication by the list bound gives $o(X/n)$ such primes whenever
~~~math
       (\tfrac18+o_{t\downarrow0}(1))t^2/\ln(1/t)
                     <(1-3\delta)\ln2 .
~~~
Summing the exceptional prime counts by dyads proves the density assertion. Substitution of the stated square-root quantity times any constant below two verifies the inequality as $\delta\uparrow1/3$. [All-prime catalogue bound, equation (3)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

More generally, let a list of exponent pairs be prescribed for each dyad. One can replace $T^2(n+T)$ in this proof by the sum of $n+S$ over its pairs, up to a constant depending on $F$. Thus a rectangle $|a|\le p^u$, $|b|\le p^v$ with $u,v>0$ suffices whenever $u+v+\max(u,v)<1$. A list of $O(T)$ pairs with strides at most $T=p^\delta$ suffices for every $\delta<1/2$. These bounds concern every multiplier meeting the prescribed curve. Whether the multipliers avoiding all the tested pairs have uniform positive ordinary growth remains open.
