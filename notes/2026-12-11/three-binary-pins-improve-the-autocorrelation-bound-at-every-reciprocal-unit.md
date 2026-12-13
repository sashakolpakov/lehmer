# Three binary pins give dimension-independent bounds for one autocorrelation value

Let $`\alpha`$ be a nontorsion reciprocal algebraic unit, let $`K=\mathbb Q(\alpha)`$, and let $`\iota`$ be the automorphism sending $`\alpha`$ to $`\alpha^{-1}`$. Its fixed field is $`F=\mathbb Q(\alpha+\alpha^{-1})`$. For a binary word $`P(T)=\sum_{i=0}^{n-1}b_iT^i`$, write

```math
 S_n(x)=\{P(x)\},\qquad D_n(x)=\{P(x)P(x^{-1})\}.
```

All comparisons below use the original width. The constants are absolute, independently of the degree, height, signature and width in the native estimates. For every $`n\ge2`$,

```math
 |D_n(\alpha)|\gg |S_n(\alpha)|^{6/11}.
 \qquad
 |D_n(\alpha)|\gg |S_n(\alpha)|^{7/12}
 \quad\text{if }F\text{ has a real embedding}.                 \tag{1}
```

The sharper estimate covers every Salem number, every reciprocal unit with a real conjugate, and every reciprocal unit with a conjugate on the unit circle. The earlier norm-fiber estimate gives a finer answer when the width is sufficiently large relative to the degree. [Earlier norm-fiber and formal-autocorrelation bounds](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md)

## Three translations inside one binary cube

Take an embedding of $`K`$ in $`\mathbb C`$ and write $`c`$ for the image of $`\alpha`$. Reserve sites 0 and 1. A tail $`P`$ with these sites zero gives the point $`(u,v)=(P(c),P(c^{-1}))`$. The full word can put any of the four pins

```math
             0,\quad (1,1),\quad(c,c^{-1}),\quad(1+c,1+c^{-1})
```

on this point before multiplying its two coordinates. For the first three pins the measurements are

```math
 X=uv,\qquad Y=(u+1)(v+1),\qquad Z=(u+c)(v+c^{-1}).             \tag{2}
```

Any three of the four pins have the same form after translating their common corner to zero and multiplying both coordinates by the same sign. This may replace $`c`$ by $`-c`$. Both choices are nontorsion algebraic units.

The three measurements recover the point. Indeed $`s=Y-X-1=u+v`$ and $`t=Z-X-1=c^{-1}u+cv`$. Since $`c\ne\pm1`$, this is an invertible linear system for $`u,v`$. The full image is the irreducible quadric

```math
       (cs-t)(t-c^{-1}s)-(c-c^{-1})^2X=0.                         \tag{3}
```

In the coordinates $`(X,s,t)`$ this is a polynomial graph over the entire plane.

If only two pins are measured, the number of points over each pair of measurements is at most two. After translating one pin to zero, call the difference $`(h,k)`$. Both components are nonzero for all six pairs of the four pins. Thus $`ku+hv`$ and $`uv`$ are known. Substitution yields a quadratic with nonzero leading coefficient in $`u`$.

## The quadric satisfies the incidence hypotheses

Write $`J_{ij}`$ for the Jacobian determinant of the indicated two measurements with respect to $`(u,v)`$. They are

```math
 J_{XY}=v-u, \qquad J_{YZ}=(1-c^{-1})u+(c-1)v+c-c^{-1},
 \qquad J_{ZX}=c^{-1}u-cv .
```

In particular any two measurements are algebraically independent, so (3) depends on all three coordinates. For the additive exceptional case there would exist a local identity $`a(X)+b(Y)+d(Z)=0`$ on a nonempty open piece of the surface, with locally invertible analytic functions. Differentiating and taking Jacobians gives $`J_{YZ}/J_{ZX}=a'(X)/b'(Y)`$. Hence its logarithmic mixed derivative in $`(X,Y)`$ would vanish identically as a rational function. This can be tested without choosing a logarithm. Invert the Jacobian of $`(X,Y)`$ to obtain

```math
 D_X=\frac{(u+1)\partial_u-(v+1)\partial_v}{v-u},
 \qquad D_Y=\frac{-u\partial_u+v\partial_v}{v-u}.
```

For $`R=J_{YZ}/J_{ZX}`$, differentiation at $`(u,v)=(0,1)`$ gives

```math
 D_X\left(\frac{D_YR}{R}\right)
 =-\frac{2(c+1)(4c^3+3c^2+3c+1)}{c^2(2c+1)^2}.                   \tag{4}
```

The cubic is primitive irreducible over $`\mathbb Q`$ by the rational-root test, and its leading coefficient is four. None of its roots is an algebraic integer. Thus (4) is defined and nonzero for every allowed $`c`$.

Let $`a\le b\le d`$ be the sizes of sets of admissible readings of the three pins, in increasing order. The ordering can permute the three coordinate names. Write $`I`$ for the number of points whose three readings meet these restrictions. Every tuple in the image has a unique preimage.

* In arbitrary signature the complex incidence theorem gives $`I\ll d^{1/2}(ab)^{2/3}+d+bd^{1/2}`$, on using its permutation with the largest set distinguished. For equal sizes $`L`$ this is $`O(L^{11/6})`$. [Raz, Sharir and de Zeeuw, Theorems 1.1 and 1.2](https://arxiv.org/pdf/1504.05012#page=2)
* If $`F`$ has a real embedding, extend it to $`K`$. All actual readings are real because they belong to $`F`$, including when $`c`$ is nonreal. The real incidence theorem gives $`I\ll (abd)^{4/7}+bd^{1/2}`$ for these points. For equal sizes $`L`$ this is $`O(L^{12/7})`$. [Solymosi and Zahl, Theorem 1.4](https://arxiv.org/pdf/2211.13294#page=2)

All incidence constants depend only on degree two. Each tail endpoint identifies a point since $`P(\alpha^{-1})=\iota(P(\alpha))`$. All pin readings belong to $`D_n(\alpha)`$ and the number of tails is at least $`|S_n(\alpha)|/4`$. This proves (1). At an embedding on the unit circle the three readings are ordinary squared Euclidean distances to three noncollinear points. In this case the real exponent also follows directly from the three-distance theorem. [Solymosi and Zahl, section 1.1](https://arxiv.org/pdf/2211.13294#page=3)

## A distributional estimate for the same scalar

Give the tail endpoint $`U=P(\alpha)`$ any probability law. Take the first two bits independently fair and independent of $`U`$. Let $`V`$ be the resulting full endpoint, and $`N=V\iota(V)`$ its one scalar autocorrelation. With Shannon entropy $`H`$ in nats,

```math
 H(N)\ge \gamma H(V)-O(\ln(2+H(V))),
 \qquad
 \gamma=\begin{cases}7/12& F\text{ has a real embedding},\\
                       6/11& \text{in every signature}.
         \end{cases}                                                \tag{5}
```

In particular this applies to the ordinary fair binary word at its original width.

For all four pins let $`a\le b\le d\le e`$ be the sorted bin sizes. Use the incidence theorem on the three smallest bins and the pair-fiber estimate $`I\le2ab`$. Then the number of tail endpoints meeting all four restrictions satisfies

```math
             I\ll(abde)^\beta,\qquad
 \beta=\begin{cases}3/7& F\text{ has a real embedding},\\
                     11/24& \text{in every signature}.
        \end{cases}                                                  \tag{6}
```

For the real leading term, $`(abd)^{4/7}\le(abde)^{3/7}`$ since $`abd\le e^3`$. For the complex leading term, write the logarithms of the four sizes as $`A\le B\le D\le E`$. The required inequality is $`5(A+B)+D\le11E`$, which holds. The linear error $`\min(ab,d)`$ raised to the seventh power is at most $`(abde)^3`$, since $`\min(ab,d)\le(ab)^{3/7}d^{4/7}`$ and $`d\le e`$. The remaining error is bounded by $`\min(ab,b\sqrt d)\le(abde)^{3/7}`$. If $`a\le\sqrt d`$ this amounts to $`(ab)^4\le(de)^3`$, which follows from $`a^4b^4\le d^6`$. If $`a\ge\sqrt d`$, it amounts to $`b^4\sqrt d\le a^3e^3`$, since both extreme bounds meet at $`d^{9/2}`$. This proves (6).

Let $`Z_i`$ be the four individual pin readings. For each pin bin an outcome $`z`$ by the integer $`L_i=\lceil-\ln\Pr(Z_i=z)\rceil`$. Its bin contains at most $`e^{L_i}`$ possible readings. Conditioning $`U`$ on the four bin numbers leaves a set of at most $`C\exp(\beta\sum_i L_i)`$ possible tail endpoints by (6). Also $`\mathbb E L_i\le H(Z_i)+1`$. A nonnegative integer variable of mean $`m`$ has entropy at most $`1+\ln(1+m)`$, by comparison with the geometric distribution of mean $`m`$ (constant if $`m=0`$). Since each $`Z_i`$ is a function of $`U`$, the entropy of the bin numbers is $`O(\ln(2+H(U)))`$. The chain rule yields

```math
           H(U)\le \beta\sum_{i=1}^{4}H(Z_i)+O(\ln(2+H(U))).
```

Conditioning on the random pin gives $`H(N)\ge\tfrac14\sum_{i=1}^4 H(Z_i)`$. Since $`H(U)\le H(V)\le H(U)+\ln4`$, this proves (5) with $`\gamma=1/(4\beta)`$.

There is also a direct concentration statement. If a scalar set of size $`L`$ carries $`1-\varepsilon`$ or more of the mass of $`N`$, with $`0\le\varepsilon<1/2`$, the expected number of missed pins at a random tail is at most $`4\varepsilon`$. With probability at least $`1-2\varepsilon`$, at least three pins land in the scalar set. The union of the four corresponding triple incidences contains at most $`O(L^{11/6})`$ tail endpoints, or $`O(L^{12/7})`$ when $`F`$ has a real embedding. It therefore contains at least $`1-2\varepsilon`$ of the tail law. Translating by all four pins gives the same order of support for a set carrying this much of the full endpoint law.

## Four free bits remove the logarithmic entropy error

For the fair binary word one has the stronger estimate

```math
                      H(N)\ge\gamma H(V)-O(1).                           \tag{9}
```

More generally, choose any four distinct sites to have independent fair bits, independent of the rest. The other sites may have any joint law. For widths less than four, (9) follows by increasing the absolute constant.

There are sixteen readings of the tail point, one for every way to fill the four sites. On each two-dimensional face, translate by its constant pin and rescale the coordinates by $`(c^{-i},c^i)`$, where $`i`$ is the smaller free exponent of this face. This preserves the product and gives exactly the four pins already used, with parameter $`c^{j-i}`$ when $`j`$ is the other free exponent. Every such parameter is a nontorsion unit.

Put $`s=1/\gamma`$ and $`b=s/16`$. For nonempty finite sets of admissible readings $`A_v`$, indexed by vertices of the four-cube, write $`l_v=\ln|A_v|`$. Let $`I`$ count the tail points with all sixteen readings in their prescribed sets. There is an absolute $`\eta>0`$ such that

```math
   I\ll \exp\left(b\sum_v l_v-\eta(\max_v l_v-\min_v l_v)\right).       \tag{10}
```

To prove this, on each of the 24 square faces use exactly the incidence estimates proving (6), before bounding the individual terms by the common monomial. Taking logarithms of the monomial bounds gives a continuous piecewise-linear exponent $`B_F`$ in the four face levels, with a common absolute multiplicative constant in $`I\ll\exp(B_F)`$. Use the minimum of the pair bound and the maximum of the incidence terms, absorbing their finite number in the constant. Then $`B_F\le(s/4)\sum_{v\in F}l_v`$. In complex signature, equality requires all four levels equal. Indeed equality in $`5(A+B)+D\le11E`$ requires this, and the error exponents are bounded by the strictly smaller $`3/7`$ times the face level sum unless all levels vanish. In the real case equality is possible only when the levels are all equal or when the sorted levels are $`(t/2,t,t,t)`$ with $`t>0`$. This follows from the equality conditions of the two elementary inequalities for $`\min(ab,b\sqrt d)`$ above and from $`abd\le e^3`$ for the main term.

The minimum of the 24 bounds is at most their average upper bound $`b\sum_v l_v`$, because each vertex belongs to six faces. Equality forces all face sums to agree and every face to be of an equality type. If one face is constant, any face sharing an edge with it is also constant. An unequal adjacent face would share two high vertices of level $`t`$ but have sum $`7t/2`$ in place of $`4t`$. Propagation over the connected square faces gives constant levels throughout. If every face is unequal, their common sum fixes $`t`$ and every face contains exactly one low vertex. Counting incidences with the 24 faces gives four low vertices. Any two have Hamming distance at least three since vertices at distance one or two belong to a common face. Four disjoint Hamming balls of radius one would contain 20 vertices in the 16-vertex cube, a contradiction.

The nonnegative difference $`b\sum_v l_v-\min_F B_F`$ is continuous and linear on each of finitely many polyhedral cones in the nonnegative orthant. Its zero set consists precisely of constant vectors. To obtain (10), refine those cones by the order of the levels. On any resulting cone the range is linear as well. On each of its finitely many extreme rays with positive range the ratio of the difference to the range is positive. Taking the minimum of these ratios works on all cones by nonnegative linear combination of the rays. A constant ray contributes zero range.

Here is the interpolation step, including the endpoint. Equation (10) gives $`I\ll\prod_v|A_v|^{b+t_v}`$ whenever $`\sum_v t_v=0`$ and $`\sum_v|t_v|\le\eta`$. Choose the perturbations small enough that $`b+t_v\ge1/16`$, possible since $`s>1`$. Write $`f_v`$ for arbitrary nonnegative functions on the readings, with $`\sum_z f_v(z)^{1/b}=1`$. For $`k\ge0`$, bin their values by $`2^{-k-1}\lt f_v(z)\le2^{-k}`$, and put $`m_{v,k}=2^{-k/b}|A_{v,k}|`$ for the resulting bin. We have $`\sum_k m_{v,k}\le2^{1/b}`$. Bins of zero values do not contribute. For a tuple of nonempty bins in the sum over tail points, the bound for that tuple is

```math
     C\prod_v m_{v,k_v}^{b+t_v}\cdot
                     2^{(1/b)\sum_v t_v k_v}.
```

Choose $`t_v`$ negative at a largest $`k_v`$ and positive by the same fixed amount at a smallest, or all zero if the bins coincide. This gives exponential decay in the range of the $`k_v`$. The product of the $`m`$ powers is at most an absolute constant times $`\prod_v m_{v,k_v}^{1/16}`$, using their uniform bound. For fixed offsets from the smallest index, summation over that index is bounded by Hölder's inequality and the bounds on $`\sum_k m_{v,k}`$. The number of offset vectors of range $`r`$ is at most $`(r+1)^{16}`$. Thus exponential decay makes the full sum converge to an absolute constant. We have proved

```math
                         \sum_U\prod_v f_v(Z_v(U))\ll1.                \tag{11}
```

Take $`f_v(z)=\Pr(Z_v=z)^b`$. The entropy variational inequality, or Jensen applied to the product in (11) divided by the probability of each tail endpoint, gives $`H(U)\le b\sum_v H(Z_v)+O(1)`$. Conditioning the scalar norm on its uniformly chosen pin and using $`H(V)\le H(U)+\ln16`$ proves (9).

The four-free-bit hypothesis alone has a sharp distinction between Shannon and higher Rényi orders. Give the tail equal probability on the single-bit words with one at a site among the remaining $`n-4`$ sites. The full endpoint has largest atom at most $`1/(n-4)`$ because the distinct tail values are powers of a nontorsion unit and adding an independent pin cannot increase the largest atom. With probability $`1/16`$ the pin is zero, when the scalar norm is identically one. Therefore every fixed Rényi entropy of order $`q>1`$ of the scalar stays at most $`q\ln(16)/(q-1)`$ while even the min-entropy of the full endpoint diverges. The scalar Shannon entropy in this example is at most $`(15/16)\ln(n-4)+\ln16`$ by conditioning on the pin. The example also works in the prime field whenever $`x`$ has order at least $`n`$.

## Uniform reduction with varying degree and bounded Mahler measure

Fix $`B,C>1`$. There is a density-one set of primes on which the following conclusions hold simultaneously for every nontorsion reciprocal unit $`\alpha`$ with monic irreducible polynomial $`f`$ of degree at most $`Cn`$ and Mahler measure at most $`B`$, and for every root $`x`$ of $`f`$ modulo $`p`$. Here $`n=\lfloor\log_2p\rfloor`$. With $`\rho=6/11`$ in every signature and $`\rho=7/12`$ when $`F`$ has a real embedding, one has

```math
                     |D_n(x)|\gg |S_n(x)|^\rho.                       \tag{7}
```

Moreover for some $`A=A(B,C)`$ put $`L_n=\lfloor 2^{n/2}e^{-An/\ln(2n)}\rfloor`$. Whenever $`|S_n(x)|\lt L_n`$, the ordinary endpoint partitions agree exactly at $`x`$ and $`\alpha`$, and the same holds for the two autocorrelation partitions. Therefore (5) and the concentration statement transfer at every such marked point. The conclusion concerns all binary words simultaneously.

Here is the reduction estimate. In the dyad $`[2^n,2^{n+1})`$ the number of possible $`f`$ is $`\exp(O_{B,C}(n/\ln(2n)))`$. [Squarefree bounded-Mahler census](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each $`f`$ and for each of the two observables (endpoint or autocorrelation), choose one word per distinct native value, up to a truncation $`r`$ fixed below. Writing $`h`$ for the difference polynomial of two such representatives, clear the negative powers in the autocorrelation by multiplying by $`T^{n-1}`$. In both cases $`h`$ has degree at most $`2n`$ and coefficient $`\ell^1`$ norm at most $`2n^2`$. The resultant is a nonzero integer satisfying

```math
        \ln|\mathop{\mathrm{Res}}(f,h)|
           \le \deg(f)\ln(2n^2)+2n\ln B=O_{B,C}(n\ln(2n)).
```

Each pair collides at some root of $`f`$ modulo $`p`$ for only $`O_{B,C}(\ln(2n))`$ dyadic primes. This counts primes over all marks together.

First truncate at $`L_n`$. The union of the exceptional primes over the catalogue and all pairs is $`o(2^n/n)`$ for $`A`$ sufficiently large. Reduction maps native readings to their modular images because $`\alpha`$ is a unit. For each observable, the modular size is at least the lesser of its native size and $`L_n`$. A modular endpoint size below $`L_n`$ therefore gives exact endpoint partitions. Native reciprocity implies that the native scalar support is no larger than the native endpoint support. Thus the entire scalar partition is also preserved under this hypothesis.

For (7), take instead $`r=\min(\text{native size},M_n)`$, where $`M_n=\lfloor2^ne^{-An/\ln(2n)}\rfloor`$. If $`r`$ representatives take fewer than $`(1-1/n)r`$ values at even one mark, at least $`r/n`$ distinct pairs collide there. Summing the pair bound gives $`O_{B,C}(nr\ln(2n))`$ exceptional dyadic primes per polynomial and observable. Their union over the catalogue again has size $`o(2^n/n)`$ when $`A`$ is sufficiently large. Hence the modular scalar size is at least $`(1-1/n)\min(|D_n(\alpha)|,M_n)`$. Use (1), $`|S_n(x)|\le|S_n(\alpha)|`$ and $`|S_n(x)|\le p<2^{n+1}`$. For either exponent, $`p^\rho=o(M_n)`$, proving (7). Summation over dyads yields prime density one.

For (7) alone, at most $`X^{\rho+o_{B,C}(1)}`$ primes up to $`X`$ can violate the claim for any eligible mark or polynomial. Indeed in each dyad truncate instead at $`\lceil 2^{\rho(n+1)}\rceil`$ and allow loss of a factor two in the number of distinct representatives. Then every exceptional prime costs at least $`r/2`$ pairs, yielding the stated dyadic bound after summing the catalogue. Similarly, for any fixed $`0<\sigma<1/2`$, at most $`X^{2\sigma+o_{B,C}(1)}`$ primes up to $`X`$ can lose either exact partition at a mark with $`|S_n(x)|\le p^\sigma`$. Use the pair union bound with truncation $`1+\lceil 2^{\sigma(n+1)}\rceil`$. In either assertion the dyadic power bounds sum geometrically up to a subpower factor.

## Exact entropy exponent at every marked root in the catalogue

For fair binary words, uniformly in every labelled mark of (7), the density-one prime conclusion is

```math
             H\big(P(x)P(x^{-1})\big)\ge\gamma H(P(x))-O(1).           \tag{8}
```

The coefficient and the additive constant are independent of $`B,C`$. One may also prescribe any one word law per catalogue member before testing the dyadic primes, provided four sites are independently fair and independent of the remaining sites. The density-one prime set can depend on the prescribed laws. Encoding the full word takes at most $`n`$ bits, while the following argument only needs accurate reduction of coincidences below a fixed fraction of this entropy.

First note that the strong inequality (11) also holds with exponents $`b_i`$ in a fixed neighborhood of $`b`$ subject to $`\sum_i b_i=16b`$. In its probability-weight formulation it reads

```math
                  \sum_U\prod_i w_i(Z_i(U))^{b_i}\ll1,
        \qquad \sum_z w_i(z)=1.                                        \tag{12}
```

Indeed apply the dyadic proof to the probability weights $`w_i`$ themselves, with bins $`2^{-k_i-1}\lt w_i\le2^{-k_i}`$ and masses $`m_{i,k_i}=2^{-k_i}|A_{i,k_i}|`$. Small further perturbations $`t_i`$ with sum zero are available from (10), giving the factor $`2^{\sum_i t_i k_i}`$. Choose the neighborhood and these perturbations so that every $`b_i+t_i\ge1/16`$. The same Hölder sum proves (12).

Write $`m=16`$, $`Q=2^n`$ and $`L=\lambda\ln Q`$. There is an absolute $`\lambda<1`$, which can be chosen positive and arbitrarily close to one, such that (12) implies

```math
       \sum_U\prod_{i=1}^m \max(w_i(Z_i(U)),e^{-L})^b\ll1 .            \tag{13}
```

Restrict $`U`$ here to the actual binary tails. The tail set and each scalar reading set have at most $`Q`$ elements. Expand the bound given by replacing each maximum to the power $`b`$ by the sum of its two candidate terms. For a set of $`r`$ floor terms, their contribution is $`e^{-rbL}`$ times $`\sum_U\prod_{j\notin I}w_j(Z_j(U))^b`$, where $`I`$ indexes the floor terms. At $`r=0`$ use (12). At $`r=m`$, use $`Qe^{-mbL}\le1`$ for $`\lambda\ge1/(mb)`$.

For $`1\le r\lt m`$, use exponents $`b-\delta`$ on $`I`$, and $`b+d_r`$ on its complement, where $`d_r=r\delta/(m-r)`$ and $`\delta>0`$ is sufficiently small for (12). Use uniform probability weights on the actual reading sets for the indices in $`I`$. Their cardinality bound $`Q`$ gives

```math
        \sum_U\prod_{j\notin I} w_j(Z_j(U))^{b+d_r}
                            \ll Q^{r(b-\delta)}.
```

Let $`\tau=b/(b+d_r)`$. Hölder with the counting measure on at most $`Q`$ tails bounds the analogous expression with exponent $`b`$ by $`O(Q^{r(b-\delta)\tau+1-\tau})`$. The per-index exponent is strictly less than $`b`$. Explicitly,

```math
 b-\big((b-\delta)\tau+(1-\tau)/r\big)
           =\frac{\delta(mb-1)}{(m-r)(b+d_r)}>0 .
```

Choose $`\lambda<1`$ so that $`b\lambda`$ exceeds all these finitely many per-index exponents and $`mb\lambda>1`$. This proves (13). All parameters only involve the absolute incidence exponents and constants.

In (13), put $`w_i=\nu`$ for every pin, where $`\nu`$ is the distribution of the full native scalar norm. Jensen's entropy argument now gives

```math
   H(P(\alpha))\le mb\, \mathbb E_{z\sim\nu}\min(-\ln\nu(z),L)+O(1),     \tag{14}
```

since the pin is uniform and releasing the four bits costs at most $`\ln16`$ in endpoint entropy.

For reduction $`\pi_x`$ put $`C_{p,x}=\sum_{u\ne v}\nu(u)\nu(v){\bf1}_{\pi_xu=\pi_xv}`$. The same pair resultants as in (7) give $`\sum_p\max_x C_{p,x}\ll_{B,C}\ln(2n)`$ for each catalogue member. Thus $`C_{p,x}\le e^{-L}/n`$ simultaneously outside $`O_{B,C}(ne^L\ln(2n))`$ exceptional dyadic primes per member. Their union is $`o(2^n/n)`$ because the catalogue is subexponential and $`\lambda<1`$ is fixed.

For a native value $`u`$, let $`w(u)`$ be the mass of the other values reducing to $`\pi_xu`$. Its modular atom satisfies

```math
 (\pi_x)_*\nu(\pi_xu)=\nu(u)+w(u)
             \le\max(\nu(u),e^{-L})(1+e^Lw(u)).
```

Taking the native expectation of the negative logarithm and applying Jensen bounds the modular entropy below by $`\mathbb E_\nu\min(-\ln\nu(u),L)-\ln(1+e^LC_{p,x})`$. The last term is $`o(1)`$ on the selected primes. Combine this with (14), $`1/(mb)=\gamma`$, and $`H(P(x))\le H(P(\alpha))`$ to prove (8).

In particular at most $`X^{\lambda+o_{B,C}(1)}`$ primes up to $`X`$ can violate (8) for any eligible labelled mark. More generally, the capped-entropy proof works for any dyadic catalogue with pair resultants supported on $`2^{o(n)}`$ dyadic primes and at most $`2^{\xi n}`$ labels for fixed $`\xi<1-\lambda`$. The resulting number of exceptional primes in the dyad is at most $`2^{(\xi+\lambda+o(1))n}`$.

## Every sufficiently small original support or scalar support

For each fixed $`\kappa>0`$ there exists $`\delta_\kappa>0`$ such that on a density-one set of primes, simultaneously for all $`x`$ with $`\mathop{\mathrm{ord}}_p(x)\ge\kappa n`$, the conclusions (1), (5) and the concentration estimate hold at $`x`$ with the all-signature constants whenever

```math
                  \min(|S_n(x)|,|D_n(x)|)\le e^{\delta_\kappa n}.
```

In this statement the scalar of a modular word is evaluated directly as $`P(x)P(x^{-1})`$. Whenever the lifted reciprocal trace field has a real embedding the sharper constants also apply.

Indeed the first two pins recover $`P(x)`$ for each tail with at most two possibilities for a prescribed pair of readings, using only that $`x\ne0`$. Freeing a single pin already gives $`|S_n(x)|\le4|D_n(x)|^2`$, by fixing just site zero. Thus the ordinary support, and hence the reciprocal of the largest ordinary atom, is at most $`4e^{2\delta_\kappa n}`$. The slow-multiplier inverse estimate supplies a marked nontorsion unit with $`\deg f=O_\kappa(n)`$ and $`\log M(f)=O_\kappa(\delta_\kappa)`$. Choose $`\delta_\kappa`$ sufficiently small. Smyth's nonreciprocal gap makes the factor reciprocal, and the ordinary support is below the exact partition cutoff in (7) for large $`n`$. This transfers the entire cube law. [Marked-factor inverse bound](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

The estimates give an implication from ordinary binary growth to growth of a scalar relative norm, and a quantitative converse to concentration of that scalar. A uniform positive exponential lower bound for the original support still requires another argument.
