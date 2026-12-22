# One hit in a multiplicative coset forces ordinary growth

## An estimate uniform in the multiplier

Let $X=2^n$, take a prime $`X/2<p<X`$ and a multiplier $x$ of order at least $n$ modulo $p$. Put

~~~math
   Y_l(x)=\sum_{i=0}^{l-1}\{0,x^i\},\qquad S=\ln|Y_n(x)|,\qquad
   B_q=(\mathbb F_p^\times)^q.
~~~

Use any prime $q\mid p-1$ with $X^a\le q\le X^{1/1000}$, where $`0<a<1/1000`$ is fixed. All products below use nonzero values. Let $`W_{k,C}`$ consist of products of at most $k$ elements of $`Y_{Cn}(x)`$ or their inverses, with $k,C$ positive integers.

**Theorem.** There is an absolute $\rho>0$ with the following property. For every $A>0$ omit $`O_{a,A}(X/n^A)`$ primes of $n$ bits. At all remaining primes, simultaneously for all the above choices with $S\le\rho n$,

~~~math
 \boxed{\begin{gathered}
 n\ln^4 n\le |j|\le q/n^{10},\qquad W_{k,C}\cap x^j B_q\ne\varnothing
 \\ \Longrightarrow\qquad
 kCS\ge \ln(q/|j|)-O_{a,A}\left(\frac{S}{\ln(2+S)}+\ln n\right).
 \end{gathered}}                                                     \tag{1}
~~~

For one prescribed integer $j=j(n,q)$ in range, replace $`\ln(q/|j|)`$ by $\ln q$. One may use any prescribed polynomial number of shifts per $n,q$, at the cost of allowing the error constant to depend on that polynomial.

In particular, without any assumption on $S$, if $`0<\tau<1`$ is fixed then outside $`O_{a,\tau}(X^{1-c_1})`$ primes,

~~~math
 \boxed{\begin{gathered}
 n\ln^4 n\le |j|\le q^{1-\tau},\qquad W_{k,C}\cap x^jB_q\ne\varnothing
 \\ \Longrightarrow\qquad
                |Y_n(x)|\ge \exp(c_2 n/(kC))
 \end{gathered}}                                                     \tag{2}
~~~

with $`c_1,c_2>0`$ depending only on $a,\tau$. The location $j$ may be chosen after seeing the input. In the [simple Cayley graph](one-short-path-in-an-expanding-prime-cycle.md#the-finite-graph-and-the-target) this applies to a path of length at most $k$ for $C=1$. No spectral assumption or short-prefix condition is needed.

## Counting all the possible lifts

For sufficiently small $\rho$, outside $O(X^{1/2})$ primes there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with

~~~math
           d=\deg\alpha\le n,\quad H=\ln M(\alpha)\le2S/n,\quad
                      \ln|Y_n(\alpha)|=S.                            \tag{3}
~~~

Indeed use the [lift and first deletion](one-palindromic-collision-without-a-prefix-test.md#lifting-the-two-widths-simultaneously), taking $`10\rho<(\ln2)/2`$ with strict slack. Since the first $d$ powers are independent over $\mathbb Q$, $d\le S/\ln2$. In the field $F=\mathbb Q(\alpha)$ we can assume the chosen prime over $p$ has residue field $`\mathbb F_p`$. To see this, also discard primes dividing the power basis discriminant of any candidate. Its log absolute value is at most $d\ln d+2(d-1)H$ by Hadamard, so the first deletion estimate still suffices. Now $\mathbb Z[\alpha]$ agrees with the full ring of integers locally at $p$, and the reduction of $\alpha$ belongs to $`\mathbb F_p`$.

For a bin of width $1/n$ in $S$ the number of candidate units is at most

~~~math
           \exp\left(O\left(S/\ln(2+S)\right)\right) .               \tag{4}
~~~

Indeed apply the [bounded Mahler measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) up to degree $(S+1)/\ln2$ and allow all roots of each polynomial. Throughout, $S\ge\ln(n+1)$ by adding nonzero powers in characteristic zero.

We need only consider $kCS\le\ln X$ since otherwise (1) is automatic. Thus $kC\le n$ for large $n$. A hit lifts to a product $w$ of at most $k$ nonzero native readings at width $Cn$ or their inverses. By dividing into $C$ consecutive blocks, the number of choices at a given unit is at most

~~~math
                (1+2e^{CS})^k\le\exp(kCS+O(k)).
~~~

The term $k$ in fact fits in the error of (1). The [all-prime degree bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) together with the [lower bound on log measure](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $S\gg n/\ln^3(2n)$, also directly from (3). Hence $k=O(\ln^3 n)=o(S/\ln(2+S))$.

## A prime ideal count for a single target

A hit implies that $u=w\alpha^{-j}$ is a $`q`$th power on reduction. To show this is rare, use height $`H_F`$ equal to $d$ times absolute logarithmic height. As in the [bound for paths beyond the monomials](one-short-path-in-an-expanding-prime-cycle.md#the-missing-interval-beyond-the-monomials),

~~~math
 H_F(w)\le k(CnH+d\ln(Cn))\ll kCS\ln n\ll n\ln n.
~~~

On the other hand $`H_F(\alpha^j)=|j|H\gg n\ln n\,(\ln\ln n)^3`$ by the degree bound and the lower restriction on $`|j|`$. This last bound uses $H\gg(\ln\ln n/\ln n)^3$, valid also at bounded degrees after adjusting the constant. Thus $u$ is nontorsion. If $u$ were a $`q`$th power in $F$, a root would have height relative to $F$ at most

~~~math
           \frac{H_F(w)+|j|H}{q}\ll n^{-10}+n\ln n/q,
~~~

impossible for a nontorsion element of degree at most $n$. For nonunits use $`H_F\ge\ln2`$ from the finite valuations and the product formula.

For $`L=F(\mu_q)`$ the degree over $F$ divides $q-1$, so taking norms preserves the nonpower conclusion. Consequently

~~~math
       E=L(u^{1/q}),\qquad [E:L]=q,\qquad
                  q(q-1)\le[E:\mathbb Q]\le d q^2 .                 \tag{5}
~~~

Indeed the radical extension is nontrivial and Galois with group embedded in the $`q`$th roots of unity. A chosen degree-one place of $F$ giving the hit splits completely in $E/F$. The field contains all the roots of $T^q-u$ and $T^q-1$, and both polynomials have all their roots simple over $`\mathbb F_p`$ at such a place. Their roots lift by Hensel's lemma.

Both the degree and log absolute discriminant of $E$ are at most $X^{1/150}$. For the discriminant write $u=b/c$ using integral products and a unit power. The log positive parts at each embedding are $O(qn^3)$ since $`|j|\le q`$ and $kC\le n$. Use $T^q-1$ and then $T^q-bc^{q-1}$ in the tower. Each relative discriminant divides the corresponding polynomial discriminant, by factoring off the monic minimal polynomial. Thus the log absolute discriminant is at most $dq^2$ times $O(q^3 n^3)+O(n\ln n)$ by the tower formula. Here $q\le X^{1/1000}$ leaves room for all the polynomial factors.

By the [uniform prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md), which uses [Cureton and Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3), $E$ has $O(X/n)$ prime ideals of rational prime norm in $(X/2,X]$. Each hit supplies at least $[E:F]\ge q(q-1)/d$ such ideals. Therefore a fixed choice of $\alpha,w,q,j$ costs at most

~~~math
                          O(dX/(nq^2))                              \tag{6}
~~~

rational primes. This count uses the field of one root. There is no restriction that the whole minimal polynomial split at the prime.

## Summing the exceptions

Split $q$ and $`|j|`$ into dyadic intervals starting at $Q,J$ respectively. For fixed $k,C$, a bin for $S$ and these two intervals, (4)–(6) give at most

~~~math
        X n^{O(1)}\frac{J}{Q}
                       \exp\left(kCS+O(S/\ln(2+S))\right)             \tag{7}
~~~

primes. Indeed there are at most $2Q$ choices of $q$ and $O(J)$ choices of the signed exponent. Moving across the bin in $S$ changes $kCS$ by $O(1)$. A bin where the stated bound (1) fails, with large enough constants, thus costs at most $X n^{-A-B}$ primes for any desired fixed $B$. There are only polynomially many bins, proving (1). For a list of polynomial size use that size in place of $O(J)$, giving the prescribed version.

For (2) use (7) directly and remove bins having a hit with $`kCS< c_2 n`$ and $`|j|\le q^{1-\tau}`$. The factor $J/Q$ is $O(X^{-a\tau})$. Choose $`c_2<\min(\rho,a\tau\ln2/2)`$, so that (3) applies automatically and the resulting count is $O(X^{1-a\tau/3})$ even after summing the bins. This proves (2).

## One binary sum and one fixed target

Fix for example $a=1/10^5$. Uniform growth is equivalent to the following assertion.

> There is a fixed positive integer $C$ such that at arbitrarily large bit lengths, outside a vanishing fraction of the primes, the following holds. If $p-1$ has any prime divisor in $[X^a,X^{1/1000}]$, then for every $x$ of order at least $6n$ there is **some** such divisor $q$ and **one** nonzero sum $y$ of a subset of the first $Cn$ powers of $x$ satisfying
>
> $`y^{(p-1)/q}=x^{\,n^2(p-1)/q}\pmod p`$.

Indeed this asks for a hit at $j=n^2$, with $k=1$. Under uniform growth the [binary plane coverage proof](../2026-12-21/palindromic-sums-and-nonzero-shifts-in-a-prime-cycle.md#full-palindromic-coverage-at-larger-orders) gives $`Y_{Cn}(x)=\mathbb F_p`$ for a fixed $C$ by projecting onto one coordinate and rescaling by $x^{-1}$. Conversely suppose growth fails and fix $C$. By the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) choose a fixed nontorsion unit $\alpha$ with log measure $`H<\min(c_2/(2C),(\ln2)/20)`$, using (2) with $\tau=1/2$.

A positive proportion of primes in every sufficiently large dyadic interval split in its fixed splitting field and have at least one divisor $q$ as requested. To see this, condition on splitting. The first two moments of the number of such divisors are $b+o(1)$ and $b^2+b+o(1)$, where $b=\ln(1/(1000a))$. This is the [cyclotomic counting argument](pointwise-mixing-of-binary-sums-in-prime-quotients.md#retaining-a-large-quotient-at-the-selected-prime), now with relative degrees $q-1$ and $(q-1)(q'-1)$ and the largest conductor at most $X^{2/1000}$. The same uniform prime count applies, since the log discriminant of the compositum with the cyclotomic field of conductor $l$ is $`O_\alpha(l\ln(2l))`$ by the tower formula. Cauchy–Schwarz gives the positive proportion.

At any such prime a reduction $x$ has order greater than $6n$ by the norm of $\alpha^i-1$ through $i=6n$. The [ordinary box count](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $`S\le nH+O_\alpha(\ln n)`$, using just the upper bound by packing. At all sufficiently large retained primes this contradicts (2) for **every** choice of $q$. The argument tolerates the stated deletion. It also works if the test allows any $j$ in (2) in place of $n^2$.

## A collision of reflected sums allows the first shift

Let

~~~math
                 P_m^\pm(x)=\sum_{i=1}^m\{0,x^i\pm x^{-i}\}.
~~~

In (2) there is a variant where the lower cutoff $n\ln^4 n$ drops to **one**. Use $k=1$, and require a collision of distinct pairs of residues in $`P_{Cn}^\sigma(x)\times P_{Cn}^\tau(x)`$ under $(u,v)\mapsto u+zv$ for some $`z\in x^j B_q`$, with either choice of each sign. In this paragraph write $\xi$ for the fixed exponent saving in $`|j|\le q^{1-\xi}`$ to distinguish it from the second sign. The conclusion is $`S\gg_{a,\xi} n/C`$ outside $`O_{a,\xi}(X^{1-c_3})`$ primes for some $`c_3>0`$.

Indeed an alleged violation with $CS$ small compared with $n$ has the same lift (3), reciprocal by [Smyth's bound](../2026-12-21/the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). A collision slope lifts to a quotient $w$ of nonzero differences in the two native sets, with the minus sign incorporated in one difference. Under $\alpha\mapsto\alpha^{-1}$ it goes to $\pm w$. If $w\alpha^{-j}$ were torsion, dividing its involution by itself would make $\alpha^{2j}$ torsion. Thus every $j\ne0$ gives the required nonvanishing. The height of $w$ is polynomial in $n$ since $C\le n$ for an alleged violation. The bound $`|j|\le q^{1-\xi}`$ still excludes a $`q`$th root, and (6) holds unchanged.

After multiplication by $\alpha^{Cn}$ each native difference belongs to $`Y_{2Cn+1}(\alpha)-Y_{2Cn+1}(\alpha)`$. The number of quotients is thus at most $4\exp(4(2C+1)S)$ over all signs, by block decomposition. Substituting this in (7) gives the asserted conclusion after shrinking the constant. In particular, merely finding a collision with $z$ **anywhere in the coset** $`xB_q`$ suffices, in the same range of orders and with the same prime quantifiers as in the preceding test. The forward implication again follows from the plane coverage theorem. No existence assertion for the required hit has been proved.
