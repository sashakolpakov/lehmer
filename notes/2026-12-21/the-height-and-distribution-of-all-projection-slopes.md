# The height and distribution of all projection slopes

At a prime of small ordinary growth consider the two sums of the same bits at $x,x^{-1}$. We determine the entropy of **every** scalar projection at every width from one number per slope. We then count the slopes below each threshold. This extends the [shifted reflection formula](the-size-of-every-shifted-reflection-of-one-random-mask.md#the-scalar-projection-formula).

## Recovering all widths from a single width

Let $p$ have bit length $n$, and $x$ have order at least $n$. Let $s$ be the log number of binary sums on the first $n$ powers divided by $n$. Assume $s\to0$, $`s/h_n\to1`$, with $`h_n`$ the least positive log Mahler measure of units through degree $n$. Assume the [lift](one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime) can be taken with $d\ln n=o(n)$ for its degree $d$. This holds at **all** original minimizing pairs outside a set of dyadic indices of density zero under failure of uniform growth, by [the degree estimate for the minimizing units](the-full-random-subset-transition-around-the-prime-orbit.md#selecting-primes-for-wrapped-intervals) and [equality of the minimizing partitions](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set). In that case use a minimizing unit reducing to the prescribed pair.

Put $\lambda=\ln p$, $M=\lfloor\lambda/s\rfloor$. Use positions $`0\le i<m`$. For $`z\in\mathbb F_p^\times`$ put

~~~math
 \begin{aligned}
    C_m(z)&=\left\{\sum_{i\lt m} b_i(x^i+z x^{m-1-i}):
                    b_i\in\{0,1\}\right\},
    \\ h_p(z)&=\frac{2\ln |C_M(z)|}{\lambda}-1 ,
                \qquad t=ms/\lambda.
 \end{aligned}
~~~

The parameter $z$ compares the word and its reversal. In terms of the two readings it gives the slope $x^{m-1}z$. With $`h_p(z)`$ known, uniformly in $z$ and $m\ge n$,

~~~math
   \boxed{\displaystyle
    \frac{\ln|C_m(z)|}{\lambda}
        =\min\left\{t,\frac{t+h_p(z)}2,1\right\}+o(1).}                \tag{1}
~~~

With probability tending to one the left side can also be replaced by **any** Rényi entropy from log support through negative log largest atom, divided by $\lambda$, for uniform independent bits after retaining the sites with independent marks at most $q$. This holds for the same marks simultaneously at all $m,z$ and all $q\ge s/\ln2$.

The number of slopes in each fixed interval of exponents is determined on the logarithmic scale. For every $`0<c<1`$,

~~~math
     \boxed{\displaystyle
       \#\{z:h_p(z)\le c\}=p^{c+o(1)} .}                               \tag{2}
~~~

In particular the exponent is still $c$ if one also requires $`h_p(z)>c'`$ for any fixed $`c'<c`$. The proof gives this count using only slopes on which some nonzero binary sum of a shorter word projects to zero. Here nonzero means a nonzero two-coordinate value before projection.

## The intrinsic quantity

Write $\beta$ for the unit, $H=\ln M(\beta)\sim s$, $K=\mathbb Q(\beta)$, and $\iota$ for the automorphism sending $\beta$ to $\beta^{-1}$. The reduction to $x$ defines a prime of the field of residue degree one. Indeed the discriminant of the minimal polynomial has absolute value at most $d^d\exp(2dH)=\exp(o(n))$ by the Vandermonde determinant and Hadamard. Thus $p$ does not divide the index of $\mathbb Z[\beta]$ in the ring of integers, and the reduction extends there. Write $\mathfrak p$ for this prime and $\mathfrak p'=\iota\mathfrak p$ for the prime at $x^{-1}$. They are distinct since $x^2\ne1$ for large $n$.

For $u\in K^\times$ put

~~~math
       \mathcal H(u)=N\mathfrak b
                       \prod_{\sigma:K\to\mathbb C}\max(1,|\sigma u|),
             \qquad (u)=\mathfrak a/\mathfrak b
~~~

using coprime integral ideals of the ring of integers and absolute ideal norm $N$. This is the multiplicative height relative to $K$. Define

~~~math
  c_p(z)=\min\left(1,\ \inf_{u}\frac{\ln\mathcal H(u)}{\lambda}\right),
     \qquad
    u\iota(u)=1,\quad u\bmod\mathfrak p=z .
~~~

An empty infimum is infinite. Reduction to a nonzero residue requires a local unit. Such a $u$ is also a unit at $\mathfrak p'$ and reduces there to $z^{-1}$. We will prove (1) first with $`c_p`$ on the right. At $m=M$ this says $`h_p=c_p+o(1)`$ uniformly. In particular the choice of lift affects the inferred quantity by $o(1)$ at most.

## Two volume bounds

Write $`A_m`$ for the native binary sums. We first take $m\le 2M$ and use the radii $`R_\sigma=\max(1,|\sigma\beta|^{m-1})`$. Then every $`a\in A_m`$ and its reversal $`a^*=\beta^{m-1}\iota(a)`$ satisfy $`|\sigma a|,|\sigma a^*|\le m R_\sigma`$. The same holds for differences. We have $d\ln m=o(\lambda)$ since $M=O(n^2)$ and $`\prod R_\sigma=\exp((m-1)H)=p^{t+o(1)}`$.

For any fractional ideal $J$ the number of elements with moduli at most $`D_\sigma`$ at each embedding, with positive equal radii at conjugate embeddings, is at most

~~~math
             C^d\max\left(1,\frac{\prod_\sigma D_\sigma}{NJ}\right)
~~~

for an absolute $C$. Scale each coordinate to unit radius. A nonzero difference has absolute norm at least $NJ$, so the separation in maximum norm is at least $`(NJ/\prod D_\sigma)^{1/d}`$, giving the count by packing. This is the upper bound in the [projective scalar estimate](../2026-12-13/projective-height-and-the-number-of-common-scalars-in-a-binary-difference-set.md#counting-scalars-with-varying-denominators) with the degree dependence explicit.

If $u$ is admissible and $`c_u=\ln\mathcal H(u)/\lambda`$, two applications will be used.

* The elements $a+u b$ with $a,b$ integral and moduli bounded by $`C_1m R_\sigma`$ lie in $\mathfrak b^{-1}$ and have moduli at most $`2 C_1 m R_\sigma\max(1,|\sigma u|)`$. There are at most $`p^{t+c_u+o(1)}`$ possibilities.
* The integral $a$ for which $ua$ is integral and **both** have moduli bounded by $`C_1mR_\sigma`$ lie in $\mathfrak b$ with radii $`C_1m R_\sigma/\max(1,|\sigma u|)`$. There are at most $`p^{(t-c_u)_++o(1)}`$ possibilities.

The errors are uniform for fixed $`C_1`$. An extra multiplication by $\beta$ costs at most $e^H$ in each coordinate.

## The slope formula

For the upper bound the caps $t$ and one follow by counting native sums and field elements. If $`c_p(z)<1`$, take an admissible $u$ with $`c_u\le c_p(z)+o(1)`$. The native image $`D=\{a+u a^*:a\in A_m\}`$ belongs to the fixed space of the semilinear involution $v\mapsto u\beta^{m-1}\iota(v)$. The map $(v,w)\mapsto v+\beta w$ on $D^2$ is injective. Indeed applying the involution gives $v+\beta^{-1}w$ as well. The first volume bound applies to every value of this map, so $`|C_m(z)|^2\le |D|^2\le p^{t+c_u+o(1)}`$. For $`c_p(z)=1`$ the two caps suffice.

For the lower bound, take all the distinct native sums projecting to any given value of $`C_m(z)`$. A difference $a$ of two such sums satisfies $`a+z a^*=0`$ after reduction at $\mathfrak p$. Whenever $t\le2-\eta$ for fixed $\eta>0$, a nonzero such difference gives the following admissible element, a local unit at $\mathfrak p$

~~~math
                  u=-a/a^*,\qquad c_u\le t+o(1).
~~~

Indeed if $`a^*`$ vanishes there, $a$ vanishes at both primes, contradicting $`|N_{K/\mathbb Q}(a)|\le p^{t+o(1)}`$. The norm-one property follows by applying $\iota$. The height bound follows since $\mathfrak b$ divides $`(a^*)`$ and $`\prod_\sigma\max(|\sigma a|,|\sigma a^*|)\le p^{t+o(1)}`$. Thus for $`t\le c_p(z)-\eta`$ the projection is injective on native readings.

Now suppose $`t+c_p(z)\le2-\eta`$ and $`c_p(z)<1`$. Choose a lift with $`c_u\le c_p(z)+o(1)`$ as above. For each difference in such a fiber we have

~~~math
                           a+u a^*=0\quad\text{in }K.                \tag{3}
~~~

In fact the left side vanishes at $\mathfrak p$ and also at $\mathfrak p'$ by applying $\iota$ and multiplying by $u\beta^{m-1}$. It lies in $\mathfrak b^{-1}$, with $\mathfrak b$ prime to both. If nonzero its absolute norm times $N\mathfrak b$ would be at least $p^2$ but at most $`p^{t+c_u+o(1)}`$.

Subtract one member from the entire fiber. For any two resulting differences $a,b$, the value $`a^*+\beta b^*`$ determines both differences, since applying the reversal to this value gives $`-u(a^*+\beta^{-1} b^*)`$ by (3). It is integral and its product by $u$ is $-a-\beta b$, also integral. The second volume bound gives a fiber of size at most $`p^{(t-c_p(z))_+/2+o(1)}`$.

By [the paired reading estimate](the-size-of-every-shifted-reflection-of-one-random-mask.md) and its proof, or [the ideal theorem (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) on prefixes, the largest point mass before projection is at most $p^{-t+o(1)}$ with high probability for all $n\le m\le2M$ and $q\ge s/\ln 2$. The same upper bound holds for each native point since it reduces to a single pair. Multiplying by the fiber bound proves the lower bound for negative log peak under $`t+c_p(z)\le2-\eta`$, including $`c_p(z)=1`$ by the injective case.

To extend across the boundary, keep a centered interval, deleting equally many sites at the two ends. Its contribution is a nonzero multiple of the same projection at the shorter width with the **same** $z$. Take the largest width of the same parity with $`t'\le 2-c_p(z)-\eta`$ if shortening is needed. For $`\eta<1/4`$ this width is at least $n$ for large inputs. The preceding lower bound there is at least $1-O(\eta)-o(1)$ in units of $\lambda$. The paired estimate holds on all these subintervals inside $[0,2M)$ by the fixed interval estimate in the proof of (4) of the reflection note and a union bound over $O(M^2)$ intervals. Indeed $nH/\ln n\to\infty$ by the [degree lower bound (3)](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). Adding the other independent sites cannot raise the peak. Send $\eta$ to zero by a diagonal choice.

Finally at $m\ge2M$ the first $2M$ sites already have paired peak at most $p^{-2+o(1)}$. Any nonzero projection has fibers of size $p$ in the plane. This proves the conclusion at all remaining widths on the same event. The unmasked support bounds all these entropies from above, so (1) follows.

## Counting the slopes

First count $u\in K$ with $u\iota(u)=1$ and $\mathcal H(u)\le p^c$, for $0\le c\le1$. The denominator $\mathfrak b$ determines the numerator $\iota(\mathfrak b)$. The number of possible denominators is at most $p^{c+o(1)}$. Indeed with $`s_0=1+1/n`$ the Euler product for the Dedekind zeta function gives

~~~math
     \#\{\mathfrak b:N\mathfrak b\le p^c\}
           \le p^{c s_0}\zeta_K(s_0)
           \le p^{c s_0}\zeta(s_0)^d
           =p^{c+o(1)} .
~~~

Above each rational prime there are at most $d$ prime ideals and each has at least that norm.

With a fixed denominator all ratios are algebraic units. The vectors $`(\ln|\sigma u|)_\sigma`$ have coordinates of absolute value at most $\lambda$, using the involution for the lower bound. Distinct vectors have maximum norm separation at least $n^{-2}$ for large $n$. Indeed a ratio giving distinct vectors is a nontorsion unit, so the sum of the positive log moduli over its embeddings in $K$ is at least $`h_n\gg(\ln\ln n/\ln n)^3`$ by the degree bound. Packing gives $(O(n^3))^d=p^{o(1)}$ vectors. Ratios giving identical vectors are roots of unity by Kronecker, with at most $2d^2$ possibilities since $\varphi(w)\ge\sqrt{w/2}$ for their group order $w$. This gives the upper bound in (2), since $`h_p=c_p+o(1)`$ and the counting estimate is uniform up to height exponent one.

Conversely fix $`0<t_0<1`$ and $`m=\lfloor t_0 M\rfloor`$. There are $`p^{t_0+o(1)}`$ nonzero native binary readings $a$ at this width by the paired estimate and the box bound. The absolute norm of any such $a$ or its reversal is at most $`p^{t_0+o(1)}<p`$. Thus $`-a/a^*`$ defines a nonzero slope $z$ modulo $\mathfrak p$ with $`c_p(z)\le t_0+o(1)`$. For each such slope the number of readings so counted is at most

~~~math
                  p^{(t_0-c_p(z))_+/2+o(1)}
~~~

by the fiber bound for (3), since $`2t_0<2`$. For any fixed $`0<\delta<t_0`$, the slopes with $`c_p(z)\le t_0-\delta`$ account for at most $`p^{t_0-\delta/2+o(1)}`$ readings. Indeed sort the exponents into intervals of length $1/n$, apply the upper bound for the number of slopes at the right endpoint and the fiber bound at the left endpoint, and sum. The other slopes therefore number at least $`p^{t_0-\delta/2-o(1)}`$. Taking $`t_0<c`$ and then sending $\delta\downarrow0$ and $`t_0\uparrow c`$ proves (2).

## A restriction entirely in the prime field

Let $`Z_c=\{z\ne0:h_p(z)\le c\}`$. For $`c<1/4`$ fixed, every equality

~~~math
                   z_1+z_2=z_3+z_4,\qquad z_i\in Z_c
~~~

has the same two unordered pairs or zero common sum, for all sufficiently large inputs. In fact [the joint restriction (7)](the-size-of-every-shifted-reflection-of-one-random-mask.md#a-restriction-on-all-the-projection-sizes) forces the same equality of the inverses, since $`4c<1`$ and its slope function differs from $`h_p`$ by $o(1)$ by sign symmetry. At nonzero common sum this forces the products to be equal. In particular for $`0<c<1/4`$,

~~~math
            |Z_c+Z_c|=p^{2c+o(1)},\qquad
            |Z_c Z_c|=p^{2c+o(1)} .
~~~

The product equality follows from [the product moments (1)](the-product-moments-of-the-small-projection-slopes.md#the-counts), whose proof uses only the height formula and the slope count. For $`0<c<1/3`$ the same three-term argument shows that $`Z_c`$ has no nonconstant three-term arithmetic progression. Under failure these sets must coexist with (1) at every minimizing pair on the stated dyadic scales. We have not ruled out this coexistence.
