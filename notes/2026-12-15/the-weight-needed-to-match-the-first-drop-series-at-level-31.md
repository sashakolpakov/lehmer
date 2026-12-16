# The weight needed to match the first-drop series at level 31

How much modularity would suffice to rule out a first drop? At level 31 one can let the weight tend to infinity. It suffices to match the first $`X`$ coefficients modulo two in weight $`o(X)`$ along any unbounded sequence of precisions. At level one every match already costs weight proportional to $`X`$, unconditionally.

Let $`G_n`$ minimize $`2^{\deg P}L(P^{[n]})`$ over monic irreducible integer polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises the roots to their $`n`$th powers with multiplicity and $`L`$ sums absolute coefficients. Form the bits $`c_m=(G_{64m^6}/1024)\bmod 2`$ with representatives zero and one. The following series over $`\mathbb F_2`$ comes from logarithmic differentiation of their Euler product:

~~~math
F(q)=\sum_{n\ge1}f_nq^n,\qquad
f_n=\begin{cases}\sum_{m\mid n}c_m\pmod2& n\text{ odd},\\
0&n\text{ even}.
\end{cases}
~~~

We use $`c_1=1`$ and $`c_{31m}=0`$. Without a strict drop below the degree-ten benchmark at any dyadic width at least 64, $`c_m=\mathbf1_{31\nmid m}`$. After a drop, if $`M`$ is the first missing index prime to 31, then $`c_m=0`$ for $`m\ge bM`$, where $`b=(17/6)^{1/6}`$. These assertions concern the actual minimum scores. [Score comparison](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Bound on the last active index](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Derivation of the divisor series](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#the-divided-logarithmic-derivative)

For integers $`N,X\ge1`$ write $`w_N(X)`$ for the least positive integral weight of a holomorphic modular form on $`\Gamma_0(N)`$ with trivial character, rational Fourier coefficients integral at two, and reduction agreeing with $`F`$ through $`q^X`$, including the constant term. Then

~~~math
\begin{array}{ll}
w_{31}(X)\le12 &\text{if there is no drop},\\[2pt]
\displaystyle\frac{X}{32bM}<w_{31}(X)\le12\lceil X/32\rceil+48
  &\text{if a first drop occurs},\\[4pt]
\displaystyle\frac{3X}{248}<w_1(X)\le12X &\text{in either case}.
\end{array}                                                        \tag{1}
~~~

Thus proving $`\liminf_{X\to\infty}w_{31}(X)/X=0`$ would establish the sharp benchmark bound. The form may change completely at each precision. The theorem does not give the required sublinear-weight construction.

## An obstruction from one good prime

For an odd prime $`\ell\nmid N`$ define $`U(\sum a_nq^n)=\sum a_{\ell n}q^n`$ and $`Vg(q)=g(q^\ell)`$. Suppose that every active odd divisor $`m`$ has $`v_\ell(m)\le h`$. Then

~~~math
U^{h+1}F=U^hF.
~~~

Indeed an odd $`m`$ with this valuation bound divides $`\ell^{h+1}n`$ precisely when it divides $`\ell^h n`$, and the even coefficients are zero. This holds without any drop at $`\ell=31`$, $`h=0`$. Put $`I_N=[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)]`$. Any weight-$`k`$ match as above satisfies

~~~math
X<\ell^{h+1}\left\lfloor\frac{k(\ell+1)I_N}{12}\right\rfloor.     \tag{2}
~~~

To prove it let $`S`$ be the space of reduced weight-$`k`$ forms at level $`N`$ with the indicated coefficient condition. It is finite dimensional over $`\mathbb F_2`$ by Sturm's theorem. The usual good-prime Hecke operator acts on $`S`$ as $`T=U+V`$, since $`\ell^{k-1}`$ reduces to one. The space $`W=S+VS`$ is a subspace of the reduced weight-$`k`$ forms at level $`N\ell`$. On a presentation $`g+Vf`$, the map $`U`$ acts by

~~~math
U(g+Vf)=Tg+f+Vg .
~~~

The pair map $`(g,f)\mapsto(Tg+f,g)`$ is invertible on $`S\oplus S`$. Its induced map on $`W`$ is therefore surjective, hence invertible. This argument allows relations between the two images in $`W`$. [Hecke operators and level-raising maps, Diamond and Im](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf) · [Sturm's congruence theorem](https://wstein.org/books/modform/modform/newforms.html)

If (2) failed, the match through $`X`$ would force $`(U^{h+1}-U^h)g`$ to vanish through the Sturm bound at level $`N\ell`$, since $`I_{N\ell}=(\ell+1)I_N`$. This element of $`W`$ would vanish identically. Invertibility on $`W`$ would give $`Ug=g`$. It follows that $`Vg=Tg+g\in S`$. Inductively, for $`a\ge1`$ with $`V^ag\in S`$,

~~~math
T(V^ag)=V^{a-1}g+V^{a+1}g .
~~~

This puts every $`V^ag`$ in $`S`$. Their leading powers $`q^{\ell^a}`$ are distinct because $`g`$ agrees with $`F=q+O(q^2)`$. This contradicts finite dimensionality and proves (2).

## Applying the bound and attaining the linear order

In the drop case take $`N=31`$, $`\ell=3`$, and let $`h`$ be the largest $`3`$-adic valuation of an active odd divisor. Then $`3^h<bM`$. Since $`I_{31}=32`$, (2) yields $`X<32bM k`$. For $`N=1`$, use $`\ell=31`$ and $`h=0`$ in either case. This gives $`X<31\lfloor32k/12\rfloor\le248k/3`$. More generally being coprime to 31 forces a linear weight bound at every fixed level by the same argument.

In the no-drop case $`F`$ is the reduction of $`\Delta(z)+\Delta(31z)`$, of weight twelve. Indeed its odd support consists of odd squares and 31 times odd squares, by the divisor count and the classical identity for $`\Delta`$ modulo two. For the upper bound at level one, the integral cusp forms $`\Delta^j E_4^{3(X-j)}`$ for $`1\le j\le X`$ all have weight $`12X`$, zero constant term, and leading term $`q^j`$. Successively matching coefficients modulo two expresses every prescribed prefix with zero constant term in this space. [Discriminant modulo two](https://arxiv.org/abs/1204.1036) · [Level-one modular forms](https://wstein.org/books/modform/modform/level_one.html)

At level 31 use the benchmark unit $`H=(\eta(z)/\eta(31z))^4`$. It has order $`-5`$ at infinity and $`5`$ at zero by Fricke inversion. These are the two cusps. The form $`\Delta(z)`$ has orders 1 and 31 there, respectively, by the cusp widths. Put $`v=\lceil X/32\rceil+4`$. For each $`1\le j\le X`$ take $`r`$ from $`v-4,\dots,v`$ congruent to $`j`$ modulo 5, and put $`u=(j-r)/5`$. The form

~~~math
\Delta(z)^r E_4(z)^{3(v-r)} H(z)^{-u}
~~~

has weight $`12v`$ and leading term $`q^j`$. At zero its order is at least $`31r-5u=32r-j\ge0`$, and it is holomorphic on the upper half-plane. Its Fourier coefficients are integral by the product for $`H`$ and its inverse. The same successive matching gives the stated weight bound at level 31 and finishes (1). The leading constant $`3/8`$ is optimal for interpolation of arbitrary prefixes there. A prefix with first term $`q^X`$ forces weight at least $`12X/I_{31}=3X/8`$ by Sturm. [The level-31 unit and its Fricke transformation](the-boundary-slope-and-winding-of-the-first-drop-euler-product.md#the-first-order-term-on-the-fricke-semicircle)

The available weight-twelve approximations to all prefixes at *varying* levels come from a sum of dilations of the discriminant. Their levels can include the good prime used in (2). Constructing sublinear-weight approximations at the single level 31 would supply additional arithmetic information about the minimum over polynomials. [Existing varying-level expansion](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#what-is-modular-before-taking-the-minimum)
