# A weight-twelve cusp form test at primes and their squares

Let $`G_n`$ be the minimum of $`2^{\deg P}L(P^{[n]})`$ over monic irreducible nontorsion integer unit polynomials. Here $`P^{[n]}`$ raises the roots to their $`n`$th powers with multiplicity and $`L`$ is the sum of absolute coefficients. Put $`c_m=(G_{64m^6}/1024)\bmod 2`$, represented by zero or one. We use three proved properties. The initial bit is $`c_1=1`$, we have $`c_{hm}\le c_m`$ and $`c_{31m}=0`$, and there are two alternatives. If the benchmark degree-ten polynomial attains the minimum Mahler measure, then $`c_m=\mathbf 1_{31\nmid m}`$ everywhere. If a smaller measure exists, the bits have finite support. The latter alternative is equivalent to a first dyadic Graeffe drop below the benchmark. [Seeded parities and persistence](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

We extract a series $`F`$ from the Euler product of the **actual minimum**. It satisfies $`U_2 F=0`$ and $`U_{31}F=F`$ unconditionally. In the no-drop case it is the reduction of an explicit weight-twelve cusp form on $`\Gamma_0(31)`$. The Hecke relation at a prime and its square gives a test for the minimum even if one only asks for agreement at an infinite set of primes of density zero.

## The divided logarithmic derivative

For $`V=q^{-30}\prod_{m\ge1}(1-q^m)^{24c_m}`$ take

~~~math
 S(q)=-\frac{qV'(q)/V(q)+30}{24}\pmod2,\qquad F(q)=S(q)+S(q)^2.
~~~

The division is performed over the integers before reducing. Logarithmic differentiation gives $`S(q)=\sum_{n\ge1}s_n q^n`$ with $`s_n=\sum_{m\mid n}m c_m\pmod2`$. Only odd divisors contribute, so $`s_{2n}=s_n`$. The coefficient $`f_n=[q^n]F`$ is zero at even $`n`$ and equals $`s_n`$ at odd $`n`$. Moreover $`s_{31n}=s_n`$ because every contributing divisor is prime to $`31`$. This proves the two operator identities, where $`U_p`$ takes the coefficient at $`pn`$ as its new coefficient at $`n`$.

In the no-drop case and at odd $`n=31^a b`$ with $`31\nmid b`$, the coefficient $`f_n`$ is the parity of the number of divisors of $`b`$. It is one precisely when $`b`$ is a square. Equivalently $`n`$ is an odd square or $`31`$ times an odd square. The two cases are disjoint. Consequently in $`\mathbb F_2[[q]]`$,

~~~math
                    F(q)=\bar\Delta(q)+\bar\Delta(q^{31}).
~~~

Here $`\bar\Delta(q)=\sum_{k\ge1,\ k\text{ odd}}q^{k^2}`$ is the reduction of the weight-twelve discriminant. Both terms lift to cusp forms on $`\Gamma_0(31)`$. [Discriminant modulo two, Nicolas and Serre](https://arxiv.org/abs/1204.1036)

## What is modular before taking the minimum

There is an unconditional expansion of the actual $`F`$ into discriminant series at different levels. Let $`\mu`$ be the Möbius function. For odd $`a`$ put $`w_a=\sum_{b\mid a}\mu(b)c_{a/b}\pmod2`$. Then

~~~math
                       F(q)=\sum_{a\ \mathrm{odd}}w_a\bar\Delta(q^a).
~~~

Every coefficient uses a finite sum. Indeed Möbius inversion gives $`c_m=\sum_{a\mid m}w_a`$ on the odd integers. For odd $`n`$, the coefficient $`f_n=\sum_{m\mid n}c_m`$ therefore counts $`w_a`$ with multiplicity the number of divisors of $`n/a`$. Modulo two these are exactly the $`a`$ with $`n/a`$ a square. The even coefficients on both sides vanish. The expansion is unique since $`\bar\Delta(q^a)`$ has leading term $`q^a`$.

For comparison, apply the same definition to the score-length parity of any **one fixed integer unit polynomial** $`P`$, using the same widths $`64m^6`$. The parity of $`L(P^{[64m^6]})`$ is zero precisely when a root order $`r`$ of $`\bar P`$ divides $`64m^6`$. Every order is odd, so this is equivalent to $`r'\mid m`$, where $`r'=\prod_{\ell\mid r}\ell^{\lceil v_\ell(r)/6\rceil}`$. Inclusion-exclusion over the finitely many orders expresses the resulting bits as a finite integer linear combination of divisibility indicators. Their Möbius transform is supported on the least common multiples of subsets of the $`r'`$. It follows that **every single-polynomial series obtained this way is a genuine cusp form modulo two of weight twelve**, independent of the polynomial's degree. Its level divides the least common multiple of the reduced orders. [Root-order calculation for one polynomial](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

For the unrestricted minimum the no-drop expansion has just $`w_1=w_{31}=1`$. In the drop case choose $`M`$ beyond the support of the bits. Every odd squarefree $`a`$ whose prime factors all exceed $`M`$ then has $`w_a=1`$, since only $`c_1`$ contributes and $`\mu(a)`$ is odd. In particular every sufficiently large prime occurs as its own oldform index. Consequently a restriction on levels need only exclude **infinitely many prime indices** to prove the sharp bound, even when unbounded composite indices are permitted. Finite truncations of the expansion always give modular approximations of weight twelve on a varying level. This approximation property alone places no constraint on the support of the $`w_a`$.

The level needed for approximation has an exact asymptotic dichotomy in this family. For $`N\ge1`$, define $`L_N`$ as the least common multiple of the indices in the cheapest finite discriminant sum agreeing with $`F`$ through $`q^N`$, where cost means the numerical value of that least common multiple. The triangular expansion forces all indices up to $`N`$ and discarding the larger ones preserves agreement. Thus

~~~math
                       L_N=\mathop{\rm lcm}\{a\le N:w_a=1\}.
~~~

Without a drop $`L_N=31`$ for all $`N\ge31`$. With a drop $`L_N`$ contains every prime from $`M+1`$ through $`N`$ once $`M\ge2`$ and divides $`\mathop{\rm lcm}(1,\ldots,N)`$. The prime number theorem, in the equivalent forms $`\sum_{p\le N}\log p\sim N`$ and $`\sum_{p^k\le N}\log p\sim N`$, gives $`\log L_N\sim N`$. In particular any bound $`\log L_N\le (1-\varepsilon)N`$ for a fixed $`\varepsilon>0`$ on an unbounded sequence of precisions would settle the sharp bound. Here $`L_N`$ is the common level supplied by the discriminant indices. We make no claim that every modular form giving the same initial coefficients has level divisible by $`L_N`$.

## How much modular agreement suffices

For every odd prime $`\ell`$, the two coefficients are explicitly

~~~math
 f_\ell=1+c_\ell,\qquad f_{\ell^2}=1+c_\ell+c_{\ell^2}
 \quad\text{in }\mathbb F_2 .
~~~

Thus $`f_{\ell^2}=f_\ell^2+1`$ holds exactly when $`c_{\ell^2}=1`$. In the benchmark case the relation holds at every odd prime except $`31`$. In the drop case all sufficiently large primes have $`(f_\ell,f_{\ell^2})=(1,1)`$. In particular it suffices to prove the displayed coefficient relation on **any infinite set of primes**. More generally, a normalized classical integral-weight eigenform in characteristic two satisfies $`a_{\ell^2}=a_\ell^2+\chi(\ell)`$ at good odd primes, with $`\chi(\ell)\ne0`$. Even over a larger residual coefficient field such a form cannot have the pair $`(1,1)`$ at a good prime. Agreement with the two coefficients at infinitely many good primes suffices. In the benchmark case the discriminant itself gives this agreement. [Hecke operators, Diamond and Im](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=14)

For general normalized eigenforms one still obtains a lower bound on the required level. In the drop case, if an eigenform of level $`D_N`$ reduces to the first $`N`$ coefficients of $`F`$, every sufficiently large odd prime $`\ell\le\sqrt N`$ must divide $`D_N`$. Otherwise the two coefficients at $`\ell`$ and $`\ell^2`$ violate the good-prime recurrence. Thus $`\log D_N\ge(1-o(1))\sqrt N`$ even if the weights and residue fields of the approximants vary. In the no-drop case $`\bar\Delta(q)+\bar\Delta(q^{31})`$ itself is a normalized characteristic-two eigenform at level $`31`$. Away from $`31`$ both summands have the eigenvalues of $`\bar\Delta`$, and at $`31`$ the identity $`U_{31}F=F`$ applies.

There is a quantitative version using prime coefficients alone. Suppose $`\rho:G_{\mathbb Q}\to\mathrm{GL}_2(\mathbb F_2)`$ is a single continuous representation. If $`f_\ell=\mathop{\mathrm{tr}}\rho(\mathop{\mathrm{Frob}}_\ell)`$ on a set of unramified primes of upper relative density **greater than two thirds**, there is no first drop. Conversely, without a drop the trivial two-dimensional representation has agreement of density one.

Indeed $`\mathrm{GL}_2(\mathbb F_2)`$ acts faithfully on the three nonzero vectors and equals $`S_3`$. Its elements of trace one are the two elements of order three. In a subgroup the fraction of such elements is zero, one third or two thirds. Chebotarev gives this fraction as the density of trace-one Frobenius primes. In the drop case $`f_\ell=1`$ at all sufficiently large primes, which proves the assertion. The threshold is sharp for this test: a cyclic cubic extension, for instance $`\mathbb Q(\zeta_7)^+`$, gives image of order three and equality at density exactly two thirds in the drop alternative. [Chebotarev density theorem, MIT lecture notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

## A local generating function at a single prime

Fix any odd $`\ell\ne31`$. The numbers $`c_{\ell^j}`$ equal one on an initial interval starting with $`j=0`$. Let $`e`$ be its last index, allowing $`e=\infty`$. The preceding divisor formula also gives

~~~math
       \sum_{j\ge0} f_{\ell^j}t^j=\frac1{1-t}\sum_{h=0}^{e} t^h
       \qquad\text{over }\mathbb F_2 .
~~~

In the no-drop case this is $`(1-t)^{-2}`$. In the drop case its reduced denominator is either $`1`$ or $`1-t`$, depending on the parity of $`e+1`$. Thus the order of the pole at $`t=1`$ distinguishes the alternatives for a **single fixed good prime**. At $`31`$ the local series always equals $`(1-t)^{-1}`$. A finite initial segment at a good prime can agree with the double-pole expansion for as long as the bits there remain one. The bounded-level modular comparison, the two unconditional operator identities and this pole computation do not establish the unknown good-prime Hecke relation for the minimum.

## A dimension bound without the eigenform hypothesis

The behavior of the same local series at infinity gives a test that permits varying levels and weights. Fix an odd prime $`\ell\ne31`$. Suppose that through precision $`q^N`$ the series $`F`$ agrees with a characteristic-two integral-weight modular form $`g`$ at level prime to $`\ell`$. It suffices even to have agreement at the indices $`1,\ell,\ldots,\ell^J`$, where $`J=\lfloor\log N/\log\ell\rfloor`$. Consider any finite-dimensional space containing $`g`$ that is invariant under $`T_\ell`$ and the diamond operator $`D=\langle\ell\rangle`$ on that weight and level. Write $`h`$ for its dimension. The operator $`D`$ is invertible on this space. In the drop case one necessarily has

~~~math
                             2h\ge J+1-e.
~~~

Here $`e`$ is determined by the actual bits along this single fixed prime and is independent of the approximant. In particular spaces of dimension $`o(\log N)`$ along unbounded precisions would suffice for no drop, even if only the $`\ell`$-power coefficients were approximated.

Indeed, take $`\lambda`$ to be the coefficient at $`q^1`$. The good-prime operator recurrence and $`\lambda(T_m g)=[q^m]g`$ give the rational identity

~~~math
      A_g(t)=\sum_{j\ge0}[q^{\ell^j}]g\ t^j
             =\lambda\big((I-tT_\ell+t^2D)^{-1}g\big).
~~~

The factor $`\ell^{k-1}`$ accompanying $`D`$ in weight $`k`$ reduces to one. Writing the matrix inverse by its adjugate gives $`A_g=P/Q`$, where $`Q(0)=1`$, $`\deg Q=2h`$ because $`D`$ is invertible, and $`\deg P\le2h-2`$. Thus $`A_g`$ vanishes to order at least two at infinity. In the drop case the local series of $`F`$ grows like $`t^{e-1}`$ there, so the rational functions differ even when $`e=0`$. If they agree through degree $`J`$ at zero, the nonzero polynomial

~~~math
                 Q(t)(1+t+\cdots+t^e)-(1-t)P(t)
~~~

has order at least $`J+1`$ at zero and degree at most $`2h+e`$. This proves the claim. In the benchmark case the local series $`(1-t)^{-2}`$ is realized on the single line spanned by $`\bar\Delta(q)+\bar\Delta(q^{31})`$. The dimension bound concerns good-prime Hecke spaces; the earlier discriminant truncations can have levels divisible by $`\ell`$.
