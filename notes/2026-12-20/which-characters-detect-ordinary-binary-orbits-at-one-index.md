# Which characters detect ordinary binary orbits at one index?

One character per multiplier detects every pair of nonzero binary readings whose quotient is multiplicatively dependent with the multiplier. This holds after averaging over primes, with no averaging over the order of the character. A bounded number of twists isolates the ratios that are ordinary integer powers of a fixed primitive unit. The resulting spectrum approaches the Poisson kernel at every sufficiently large width, uniformly in the frequency.

## A finite character criterion

Put $X=2^n$, $u=(\ln 2)/68$, and let $q$ be the first prime at least $X^{1/1024}$. Use primes $p\in(X/2,X]$ with $p\equiv1\bmod q$. For $x\in\mathbb F_p^\times$ outside $(\mathbb F_p^\times)^q$ there is a unique character $\chi_x$ of order $q$ with $\chi_x(x)=e_q(1)$, where $e_q(j)=\exp(2\pi i j/q)$. Indeed $x$ generates the quotient of order $q$. Write

~~~math
 S_\ell(x)=\left\{\sum_{i=0}^{\ell-1}a_i x^i:a_i\in\{0,1\}\right\},
 \qquad S_\ell^*(x)=S_\ell(x)\setminus\{0\},
 \qquad V_{\ell,k}(x)=
 \frac{\left|\sum_{v\in S_\ell^*(x)}\chi_x^k(v)\right|^2}{|S_\ell^*(x)|}.
~~~

All readings are counted once. The denominator is positive since $`1\in S_\ell^*(x)`$ for $\ell\ge1$. For $0<a\le u$ take

~~~math
 \mathcal X_p(a)=\{x\in\mathbb F_p^\times\setminus(\mathbb F_p^\times)^q:
               \mathop{\mathrm{ord}}(x)\ge n,\quad \ln|S_n(x)|\lt an\},
 \qquad k=\lfloor\sqrt n\rfloor ! .
~~~

In particular $k=X^{o(1)}<q$ for large $n$. Average over all the selected pairs $(p,x)$, giving equal weight to each pair. Set the statistic to zero when there are no pairs.

~~~math
 \mathcal V_n(a)=
 \frac{\sum_p\sum_{x\in\mathcal X_p(a)} n^{-1}\sum_{\ell=1}^n V_{\ell,k}(x)}
      {\sum_p|\mathcal X_p(a)|}.
~~~

**Theorem 1.** Let $h$ be the infimum of $H(\beta)=\ln M(\beta)$ over nontorsion algebraic units. If $h\ge a$, every list is empty by the [all-prime lower bound (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). If $h<a$, there are pairs for all sufficiently large $n$ and

~~~math
                 \boxed{\displaystyle
                 \liminf_{n\to\infty}\mathcal V_n(a)\ge
                      \frac{1+e^{-a}}{1-e^{-a}}=\coth(a/2).}           \tag{1}
~~~

Thus a strict upper bound on this liminf below $\coth(a/2)$ for even one such $a$ would prove $h\ge a$. For example $o(1/a)$ as $a\downarrow0$ would suffice. Establishing such cancellation in the finite statistic remains open.

## What the character counts

Let $\mathcal P_n(a)$ consist of the monic irreducible polynomials over $\mathbb Z$ of nontorsion units $\beta$ of degree $d\le n$ with $H(\beta)<u$ and $\ln|A_n|<an$, where $A_\ell=S_\ell(\beta)$ in $K=\mathbb Q(\beta)$. Let $`A_\ell^*=A_\ell\setminus\{0\}`$ and $`b_\ell=|A_\ell^*|`$. For each polynomial $P$ choose one root and put

~~~math
 W_\ell(P)=\frac1{b_\ell}\#\{(v_1,v_2)\in (A_\ell^*)^2:
          (v_1/v_2)^r=\beta^s\text{ for some }r\ge1,\ s\in\mathbb Z\}.
~~~

This includes torsion ratios. Write $\mathbb E_p$ for the uniform mean over the indicated primes, including those with empty lists. We will show uniformly for $1\le\ell\le n$ and $0<a\le u$ that

~~~math
 \begin{aligned}
 \mathbb E_p|\mathcal X_p(a)|&=(1-1/q)|\mathcal P_n(a)|+O(X^{-1/1200}),
 \\ \mathbb E_p\sum_{x\in\mathcal X_p(a)}V_{\ell,k}(x)
     &=(1-1/q)\sum_{P\in\mathcal P_n(a)}W_\ell(P)+O(X^{-1/1200}).
 \end{aligned}                                                        \tag{2}
~~~

The [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $X^{o(1)}$ possible polynomials even without the support condition. The all-prime bound therefore gives $X^{o(1)}$ multipliers in the list at **every** prime. By [simultaneous preservation of low rates](the-algebraic-list-at-one-prescribed-prime-power.md#simultaneous-preservation-of-low-rates), outside at most $e^{0.47n}$ primes, the scalar reductions of $\mathcal P_n(a)$ give exactly the slow multipliers before imposing the nonpower condition. They are disjoint across polynomials and preserve the full supports at every $\ell\le n$, by padding words with zeros. Also exclude divisors of polynomial discriminants, at cost $X^{o(1)}$ by Hadamard. Each scalar root now corresponds to one prime ideal of $K$ of absolute residue degree one, since the power order has index coprime to $p$.

## Splitting counts and independent ratios

We use the [prime ideal estimate (1)](prime-ideal-counts-at-exponential-degrees.md), based on [Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3). For a Galois extension $E/K$ containing $\mu_q$, with $[E:\mathbb Q]$ and $\ln|\Delta_E|$ at most $X^{1/150}$, it gives

~~~math
 \frac{\#\{\mathfrak p\text{ of absolute degree one above the indicated }p
                    \text{ splitting completely in }E/K\}}
      {\#\{p\}}
  =\frac{q-1}{[E:K]}\left(1+O(X^{-1/50})\right).                        \tag{3}
~~~

Indeed count degree-one primes of $E$ and divide by $[E:K]$. For the denominator do the same with $\mathbb Q(\mu_q)/\mathbb Q$, giving $`\#\{p\}\asymp X/(q\ln X)`$. Discarding ramified primes and the preceding exceptional set changes each degree-one count by at most $O(X^{1/150}(X^{1/150}+e^{0.47 n}+X^{o(1)}))$, negligible here. In (2) the exceptional primes likewise have negligible weight even with $V_{\ell,k}\le X^{1/68}$.

One has $[K(\mu_q):K]=q-1$ for large $n$. The root discriminant of $K$ is at most $d e^{2u}$ by the Vandermonde determinant and Hadamard. Every nontrivial subfield of $\mathbb Q(\mu_q)$ is tamely totally ramified at $q$, with root discriminant at least $\sqrt q$. Root discriminants are nondecreasing up a tower.

For $z=v_1/v_2$ with $`v_i\in A_n^*`$, the absolute logarithmic height satisfies

~~~math
     h_{\rm abs}(z)\le\ln n+nH(\beta)/d,\qquad
     h_{\rm abs}(\beta)=H(\beta)/d.                                    \tag{4}
~~~

Use the integral projective coordinates $(v_1,v_2)$ and the geometric sum estimate at every embedding. By [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4), every nontorsion member of $K^\times$ has height $\gg1/(d\ln^3(3d))$. Thus $\beta$ is no $`q`$th power in $K$. If $z$ and $\beta$ are multiplicatively independent, their classes are independent modulo $`q`$th powers in $K$. Otherwise the kernel in $\mathbb F_q^2$ contains a line, hence a nonzero vector with lifts $|i|,|j|\le3\sqrt q$ by placing its $q$ points in fewer than $q$ equal boxes. Then $\beta^i z^j=y^q$ with $y\in K^\times$ nontorsion of height $O(n/\sqrt q)$, impossible. These conclusions persist in any extension of degree prime to $q$ by taking norms.

Use $B=K(\mu_q)$, or a Galois extension $B/K$ containing that field of bounded additional degree as specified below. Splitting in $K(\mu_q)$ and failing to split in $K(\mu_q,\beta^{1/q})$ gives the nonpower condition on $x=\bar\beta$. The normalized mass by (3) is $1-1/q+O(X^{-1/50})$, proving the first part of (2) upon summation.

For independent $z$ and $\beta$, impose splitting in $B$, the nonpower condition on $x$, and $\chi_x(\bar z)=e_q(j)$ for $0\le j<q$. This counts the difference of the two splitting sets for

~~~math
       B((z\beta^{-j})^{1/q}), \qquad B(z^{1/q},\beta^{1/q}).
~~~

Indeed on the first set $\bar z x^{-j}$ is a $`q`$th power, and the second removes exactly the cases where $x$ is also one. We exclude primes dividing either reading to ensure nonzero reductions. The relative degrees over $B$ are $q$ and $q^2$ by Kummer theory. Explicitly the radical Galois group acts by multiplication by roots of unity, and a proper subgroup would fix a nontrivial monomial modulo $q$, contradicting independence. By (3) the normalized mass is

~~~math
          \frac{q-1}{[B:K]}\left(\frac1q-\frac1{q^2}
                                   +O(X^{-1/50}/q)\right).
~~~

Multiply by $e_q(kj)$ and sum in $j$. The main term vanishes for **every** $k\not\equiv0\bmod q$, leaving $O(X^{-1/50})$.

Here all fields for (3) have degree $O(nq^3)$ over $\mathbb Q$. To check their discriminants, use integral generators $\beta$, roots of unity and radicals. Multiply $(z\beta^{-j})^{1/q}$ by $v_2$ to make it integral, with $`q`$th power $v_1v_2^{q-1}\beta^{-j}$. Its conjugate moduli are at most $\exp(O(n))$ since $\beta$ and its inverse have conjugates bounded by $e^{H(\beta)}$. The same applies to the separate radicals and the bounded-order radicals below, clearing denominators in the same way. Take a rational basis from the spanning monomials with exponents below the successive degree bounds, using $d$ for $\beta$, $q$ for $\mu_q$ and each $`q`$th radical, and bounded exponents for the other generators. Hadamard on the embedding matrix gives $\ln|\Delta_E|\ll nq[E:\mathbb Q]$ since the discriminant of the integral basis of the full ring divides that of these independent integers. Both bounds fit (3) since $4/1024<1/150$.

## Dependent ratios and the growth criterion

If $z^r=\beta^s$ for $r\ge1$, then $z$ is a unit by finite valuations. In the free abelian group of units of $K$ modulo torsion take a primitive generator of the line of $\beta$. For a representative $\gamma$ write

~~~math
       \beta=\xi\gamma^L,\qquad z=\eta\gamma^m,\qquad
       L>0,\quad m\in\mathbb Z,\quad \xi,\eta\in\mu(K).
~~~

By (4) and the height lower bound, $L\ll\ln^3(3n)$ and $|m|\ll n\ln^4(3n)$. Also $|\mu(K)|\le2n^2$ since $\varphi(j)\ge\sqrt{j/2}$. There are only polynomially many possible ratios and each occurs at most $b_\ell$ times at width $\ell$. Thus $W_\ell(P)$ grows at most polynomially. For large $n$, $L\mid k$ and $\chi_x$ kills all the reduced torsion, so

~~~math
              \chi_x^k(\bar z)=e_q(km/L)=1+O(X^{-1/1024+o(1)}).
~~~

Expanding the square, independent pairs contribute in total $O(X^{-1/50} b_\ell)$ per polynomial after normalization. The dependent pairs give $(1-1/q)W_\ell(P)$ up to $O(X^{-1/1024+o(1)})$. Now $b_\ell<X^{1/68}$, and summing over $X^{o(1)}$ polynomials proves (2).

The nonzero readings from the common positions for a shift $m$ give $b_{\ell-m}$ pairs with ratio $\beta^m$, and swapping the entries gives $\beta^{-m}$. These ratios and the diagonal are distinct since $\beta$ is nontorsion. Hence

~~~math
 W_\ell(P)\ge 1+2\sum_{m=1}^{\ell-1}\frac{b_{\ell-m}}{b_\ell},
 \qquad
 \prod_{\ell=m+1}^n\frac{b_{\ell-m}}{b_\ell}
       =\frac{\prod_{i=1}^m b_i}{\prod_{i=n-m+1}^n b_i}
       \ge e^{-anm}.
~~~

For fixed $m$, the arithmetic-geometric mean inequality gives a contribution to $n^{-1}\sum_{\ell=1}^n W_\ell(P)$ of at least $2(1-m/n)\exp(-anm/(n-m))$, uniformly in $P$. If $h<a$, choose a fixed unit with $H<a$. The [box estimate](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) gives $|A_n|\ll_\beta n^d e^{nH}$, so its polynomial is on every sufficiently late list. Apply (2), sum over any fixed initial range of shifts, then let that range tend to infinity. This proves (1).

## Isolating ordinary powers at a fixed unit

Fix a nontorsion unit $\beta$ with $0<H=H(\beta)<\tfrac12\ln(49/48)$, primitive in the units of $K=\mathbb Q(\beta)$ modulo torsion. The [stable field construction](one-prime-divisor-samples-all-the-slow-multiplicative-classes.md#one-field-for-every-candidate-on-a-line) supplies such primitive representatives on every line meeting this range. Put $w=|\mu(K)|$ and $`D=\mathop{\mathrm{rad}}(w)`$. Use all pairs $(p,x)$ where $p$ is as above and $x$ is a scalar reduction of $\beta$ satisfying

~~~math
       x\notin(\mathbb F_p^\times)^q,\qquad
       w\mid p-1,\qquad \gcd((p-1)/w,w)=1,\qquad
       x\in(\mathbb F_p^\times)^w.                                    \tag{5}
~~~

The number of these pairs divided by the number of indicated primes is

~~~math
                   \frac{\varphi(w)}{w^2}(1-1/q)+O_\beta(X^{-1/50}).
                                                                         \tag{6}
~~~

Use the uniform mean over the pairs in (5). Define, for $1\le j<q$,

~~~math
 U_n(j)=\mathbb E_{(p,x)}
    \frac{1}{w|S_n^*(x)|}\sum_{\psi^w=1}
       \left|\sum_{v\in S_n^*(x)}\psi(v)\chi_x^j(v)\right|^2,
 \qquad
 c_{n,m}^\pm=\frac{|A_n^*\cap(\pm\beta^m A_n^*)|}{b_n}
              \quad(m\ge0).
~~~

**Theorem 2.** Uniformly in $j$,

~~~math
      \boxed{\displaystyle U_n(j)=
          \sum_{m\in\mathbb Z} c_{n,|m|}^+ e_q(jm)
                                +O_\beta(X^{-1/300}).}                 \tag{7}
~~~

The sum has finite support. If $w=2$, let $U_n^{(i)}(j)$ use just the trivial character for $i=0$ and the quadratic character for $i=1$ in place of the twist average. Then

~~~math
 U_n^{(i)}(j)=
    \sum_{m\in\mathbb Z}
      \left(c_{n,|m|}^+ +(-1)^i c_{n,|m|}^-\right)e_q(jm)
                                       +O_\beta(X^{-1/300}).           \tag{8}
~~~

Thus the half-difference detects negative overlaps separately. If $\beta$ has a positive real conjugate all these negative overlaps vanish, since nonzero binary readings are strictly positive at that embedding.

For some $\delta_\beta>0$ we have

~~~math
    \boxed{\displaystyle
       \max_{1\le j\lt q}\left|U_n(j)-\frac{1-e^{-2H}}
                    {|1-e^{-H}e_q(j)|^2}\right|
                         =O_\beta(n^{-\delta_\beta}).}                 \tag{9}
~~~

In particular for $j_n/q\to t$ the values converge to the Poisson kernel at angle $2\pi t$. For $t=0$ its value is $\coth(H/2)$.

### Counting the extra conditions

For $e\mid D$ use $B_e=K(\mu_q,\mu_{we},\beta^{1/w})$. We claim $[B_e:K]=(q-1)ew$ for large $n$. For each prime $l\mid w$ the extension $K(\mu_{wl})/K$ has degree $l$ since $K$ already contains $\mu_w$ and has no more roots of unity. Their compositum for $l\mid e$ thus has degree $e$, with a unique degree-$`l`$ subfield for each such $l$. The extension $K(\beta^{1/w})/K$ is cyclic of degree $w$ by primitivity. Indeed a proper subgroup of the radical translations would put an $`l`$th root of $\beta$ in $K$ for some $l\mid w$. A nontrivial intersection with $K(\mu_{we})$ would identify $K(\beta^{1/l})$ with $K(\mu_{wl})$ for some $l\mid e$. By the degree-$`l`$ Kummer correspondence this makes $\beta$ a root of unity times an $`l`$th power in $K$, contradicting primitivity. Finally the fixed compositum is disjoint over $\mathbb Q$ from $\mathbb Q(\mu_q)$ for large $q$ by ramification.

At degree-one primes, $w\mid p-1$ holds for large $p$. Splitting in $B_e$ imposes the $`w`$th-power condition and $we\mid p-1$ in addition to $q\mid p-1$. Removing splitting in $B_e(\beta^{1/q})$ imposes the nonpower condition, since $[B_e:K]$ is prime to $q$. Inclusion-exclusion with the Möbius weights $\mu(e)$ gives (6) by (3), using $\sum_{e\mid D}\mu(e)/(ew)=\varphi(w)/w^2$.

### Separating the ratios

For the fixed unit, all supports are preserved for large $n$ at all the indicated primes. A nonzero difference at width $n$ has absolute norm at most $n^d e^{nH}<X/2$. Also $b_n\ll_\beta n^d e^{nH}\le X^{0.015}$ for large $n$. Orthogonality in the twist average retains exactly ratios with $\bar z$ a $`w`$th power. For an independent ratio use the cancellation proof above with $B=B_e(z^{1/w})$ to impose that condition. Its additional degree over $B_e$ divides $w$ and the field is Galois over $K$. For the untwisted average take $B=B_e$. Inclusion-exclusion and division by (6) give total independent contribution $O_\beta(X^{-1/50}b_n)=O_\beta(X^{-1/300})$ in either case.

Every dependent ratio now has the form $\zeta\beta^m$ with $\zeta\in\mu(K)$ by primitivity. Its phase is exactly $e_q(jm)$. The map of $\mu(K)$ to the quotient by $`w`$th powers in $\mathbb F_p^\times$ is injective by (5), since the subgroup of $`w`$th powers has order coprime to $w$. Thus the projected sum keeps precisely $\zeta=1$. Swapping the two readings exchanges $m$ and $-m$ for either sign, proving (7). For $w=2$ the untwisted expression keeps both signs. Twice (7) minus this untwisted expression gives the quadratic twist and proves (8).

### Passing to the Poisson kernel

By the [pointwise overlap law (1)](pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate), including the [hyperbolic case (7)](a-larger-determinant-range-for-triangular-rounding.md#hyperbolic-overlaps-without-an-exact-central-box), the sum for $0\le m\le n$ of the absolute differences between the ordinary overlap ratios including zero and $e^{-mH}$ is $O_\beta(n^{-\delta_\beta})$. Indeed sum the relative errors against the geometric factor. Removing zero costs $O(n/b_n)$ in this sum. Here $b_n\asymp_\beta n^b e^{nH}$ with $b$ the number of unit-circle conjugates, as in that proof.

For $m>n$, (4) forces $m\ll_\beta n$ whenever either overlap is nonempty. For $`v\in A_n^*`$ with $`\pm\beta^m v\in A_n^*`$, its expanding coordinates have radii $O_\beta(|\sigma\beta|^{n-m})$, the contracting ones have bounded radii and the neutral ones have radii $O_\beta(n)$. Their product, counting complex radii twice, is $O_\beta(n^b e^{(n-m)H})$. The nonzero norm of a difference bounds the number of points by $O_\beta(1+n^b e^{(n-m)H})$, by rescaling the box to unit size and packing in the maximum norm. Consequently the sum of either tail is $O_\beta(n e^{-nH})$. Substitute in (7). The sum of the absolute coefficient errors bounds the deviation from $\sum_{m\in\mathbb Z}e^{-|m|H}e_q(jm)$ simultaneously for all $j$. Summing the geometric series gives (9).
