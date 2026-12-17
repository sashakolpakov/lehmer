# Quadratic common denominators and differential transcendence at a first drop

Let $`\alpha>1`$ be the degree-ten Lehmer number, $`P_0`$ its minimal polynomial and $`h_0=\ln\alpha`$. For a minimal polynomial $`P`$ of a nontorsion algebraic unit put $`S_r(P)=2^{\deg P}\|P^{[r]}\|_1`$, where the roots are raised to their $`r`$th powers with multiplicity. Set $`G_r=\min_P S_r(P)`$, $`T_r=S_r(P_0)`$, $`u_r=G_r/T_r`$ and $`F(Q)=\sum_{r\ge1}u_r Q^r`$. Write $`\delta=h_0-\inf_P\ln M(P)`$. For positive integer $`X`$ put

~~~math
 L_X=\mathop{\mathrm{lcm}}_{X\lt r\le2X}\mathop{\mathrm{den}}(u_r),
~~~

using positive reduced denominators. If any unit has measure below the benchmark, then $`\delta>0`$ and

~~~math
                    c_\delta X^2\le\ln L_X\le C X^2                 \tag{1}
~~~

for all sufficiently large $`X`$. If the benchmark is optimal then $`L_X=1`$ for $`X\ge4096`$. Thus a subquadratic upper bound along a single unbounded sequence rules out a first drop.

Moreover, **there is no first drop if and only if $`F`$ satisfies a nonzero algebraic differential equation over $`\mathbb C(Q)`$**. Arbitrary nonlinear polynomial relations among $`F`$ and finitely many derivatives are allowed. This extends the earlier criterion for linear differential equations. A finite implication for exponential ordinary subset growth is given below. [Earlier generating-function criteria](modular-and-holonomic-tests-for-the-benchmark-normalized-score-series.md) · [Benchmark equality from width 4096](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## Where a large denominator has prime factors of a prescribed order

Let $`w_1,\ldots,w_4`$ be one root from each neutral conjugate pair of $`\alpha`$. The remaining conjugates are $`\alpha,\alpha^{-1}`$. For $`\eta>0`$ consider the set $`\mathcal A_\eta`$ of positive integers $`r`$ satisfying

~~~math
  \gcd(r,2\cdot3\cdot5\cdot7\cdot11\cdot31)=1,\qquad
  \Re(w_i^r)>0\ (1\le i\le4),\qquad
  r-\varphi(2r)\le\eta r .
~~~

Every sufficiently large block $`(X,2X]`$ contains at least $`a_\eta X`$ members, for some $`a_\eta>0`$. Indeed the four phases are multiplicatively independent modulo torsion. An automorphism of the splitting field can take any selected $`w_i`$ to $`\alpha`$. All the other selected conjugates then still have modulus one, since only $`w_i^{-1}`$ can map to $`\alpha^{-1}`$. Taking absolute values in any torsion relation proves that its exponent at $`i`$ is zero. Geometric summation of each nonconstant character and Weyl's criterion give equidistribution of the four phases on every fixed arithmetic progression. The positive-real-part condition has relative density $`1/16`$ there.

Choose a fixed integer $`y\ge31`$ large enough that $`1/(y\eta)<1/64`$. In the progression $`r\equiv1`$ modulo the product $`W`$ of all primes through $`y`$, the mean on $`(X,2X]`$ of $`\sum_{\ell\mid r,\ell>y,\ \ell\ {\rm prime}}1/\ell`$ is at most $`1/y+o(1)`$. For each such prime $`\ell\le2X`$ count at most $`X/(W\ell)+1`$ terms, use $`\sum_{k>y}1/k^2\le1/y`$, and bound the sum of the error terms by $`1+\ln(2X)`$ before dividing by the progression length. For these odd $`r`$, $`1-\varphi(2r)/r\le\sum_{\ell\mid r}1/\ell`$. Markov's inequality and the phase density give the claimed lower bound. [Independence of the benchmark phases](a-divisor-eisenstein-correction-on-the-whole-circle-for-the-ordinary-scores.md)

Write $`K=\mathbb Q(\alpha)`$, and take $`r\in\mathcal A_\eta`$. All five reciprocal quadratic factors of $`P_0^{[r]}`$ have alternating coefficients with positive magnitudes. Hence

~~~math
  T_r=2^{10}N_{K/\mathbb Q}(1+\alpha^r),\qquad
            N_{K/\mathbb Q}(1+\alpha^r)\ge e^{h_0 r}.
~~~

In fact each neutral pair contributes $`2+2\Re(w_i^r)>2`$. Let $`B_r(Z)=(1+Z^r)/\Phi_{2r}(Z)`$. It is monic of degree $`b=r-\varphi(2r)\le\eta r`$ and all its roots have modulus one. Evaluating its linear factors at all ten conjugates gives

~~~math
 \ln|N_{K/\mathbb Q}B_r(\alpha)|\le (h_0+10\ln2)b .
~~~

Let $`C_r`$ be the positive integer obtained from $`|N_{K/\mathbb Q}\Phi_{2r}(\alpha)|`$ by removing all prime factors dividing $`2r`$, with multiplicity. Then

~~~math
       \ln C_r\ge h_0r-(h_0+10\ln2)\eta r-10\ln(2r).             \tag{2}
~~~

To see the cost of removing these primes, at $`2`$ all reductions of $`\alpha`$ have order $`31`$, and $`31\nmid r`$. Thus $`N(1+\alpha^r)`$ is odd. Any odd prime $`\ell\mid r`$ is at least $`13`$. At a place $`\mathfrak l`$ above it dividing $`\Phi_{2r}(\alpha)`$, put $`\beta=\alpha^{2r/\ell}`$. Reduction gives $`\beta=1`$ in the residue field, since $`\alpha^{2r}=1`$ there in characteristic $`\ell`$. Also $`\Phi_{2r}(Z)`$ divides $`(Z^{2r}-1)/(Z^{2r/\ell}-1)`$ over the integers. With the integer-normalized valuation and $`e=v_{\mathfrak l}(\ell)\le10`$, the sum $`1+\beta+\cdots+\beta^{\ell-1}`$ has valuation exactly $`e`$. Expand in $`\beta-1`$. The constant is $`\ell`$, the intermediate binomial coefficients are divisible by $`\ell`$, and the last term has valuation at least $`\ell-1>e`$. Thus the $`\ell`$-part of the norm has size at most $`\ell^{10}`$ by summing valuations with residue degrees. Multiplying over the primes removed proves (2). [Order 31 at the prime two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

An ordinary rational prime $`\ell`$ divides $`C_r`$ for **at most five distinct indices $`r>1`$**. It is prime to $`2r`$, so a prime ideal above it dividing $`\Phi_{2r}(\alpha)`$ gives a root of $`P_0`$ of exact order $`2r`$ over $`\overline{\mathbb F}_\ell`$. The reciprocal polynomial has the inverse root as well. These two roots are distinct since $`2r>2`$, and both have the same order. Ten roots allow at most five such orders, regardless of their multiplicities.

## Summing the factors that survive the minimum

Set $`b_r=C_r/\gcd(C_r,G_r)`$. Since $`C_r\mid T_r`$, we have $`b_r\mid\mathop{\mathrm{den}}(u_r)`$ and $`\ln b_r\ge\ln C_r-\ln G_r`$. In particular for any nonempty subset $`E`$ of $`\mathcal A_\eta\cap(X,2X]`$,

~~~math
 5\ln\mathop{\mathrm{lcm}}_{r\in E}\mathop{\mathrm{den}}(u_r)
 \ \ge\ \sum_{r\in E}\ln b_r
 \ \ge\ \sum_{r\in E}
 \big[h_0r-(h_0+10\ln2)\eta r-10\ln(2r)-\ln G_r\big].           \tag{3}
~~~

The first inequality sums the at most five contributions at each prime. In the drop case the root limit for $`G_r`$ gives $`\ln G_r=(h_0-\delta)r+o(r)`$. Choose $`(h_0+10\ln2)\eta<\delta/4`$. Then each summand on the right of (3) is at least $`\delta r/2`$ for all sufficiently large $`r`$. The positive density just proved gives the lower estimate in (1). The upper estimate follows by multiplying $`T_r\le4^{10}\exp(h_0r)`$ over the block. [Root limit and benchmark upper bound](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#uniform-control-beyond-the-matched-coefficients)

## A common denominator for solutions of algebraic differential equations

For any rational-coefficient series $`f(Q)=\sum f_n Q^n`$ satisfying a nonzero polynomial differential equation over $`\mathbb C(Q)`$, the coefficients through index $`N`$ have a common denominator of logarithm $`O_f(N\ln^2(2N))`$. This is the unconditional classical denominator estimate in a form where one integer clears the entire prefix. We give the argument because a size bound on the individual denominators alone would not suffice. [Mahler's divisor formula following equation (1.4), as recorded by Krattenthaler and Rivoal](https://rivoal.perso.math.cnrs.fr/articles/popken.pdf#page=4)

Use the Euler derivative $`\theta=Q\,d/dQ`$, clearing powers of $`Q`$ to convert ordinary derivatives. A complex polynomial relation between $`Q,f,\theta f,\ldots,\theta^k f`$ descends to a rational one: its finitely many distinct monomials have rational series as their evaluations. The homogeneous linear kernel for all coefficients is defined by finitely many rational rows spanning the row space. Pick a nonzero rational vector therein. Choose a relation $`P`$ of minimal total degree in the dependent indeterminates. Some partial derivative $`P_i`$ in those indeterminates is nonzero on the series, since a formally nonzero partial has smaller total degree. Write $`\mu`$ for the least order in $`Q`$ of the nonzero evaluated partials.

Take $`t\ge\mu+2`$. Set $`b=\sum_{n<t}f_nQ^n`$ and $`f=b+Q^t g`$. Use $`\theta^i(Q^tg)=Q^t(\theta+t)^i g`$ in the polynomial Taylor expansion about $`b`$, and divide by $`Q^{t+\mu}`$. The linear coefficients $`Q^{-\mu}P_i(Q,b,\theta b,\ldots)`$ are polynomials because replacing $`f`$ by $`b`$ preserves these partials modulo $`Q^t`$. Their constant terms give a nonzero polynomial operator $`A(\theta)`$, a linear combination of the independent powers $`(\theta+t)^i`$. The free term after division is polynomial as well, by the relation and divisibility of all the other terms. A nonlinear monomial of degree $`h\ge2`$ in $`g`$ and its Euler derivatives has a shift in $`Q`$ of at least $`(h-1)t-\mu\ge h`$. In the remaining linear terms the shift is at least one. Clear all fixed rational denominators once, so that $`A`$ and the other coefficients are integral.

At every sufficiently large index $`n`$, the recurrence for $`g_n`$ divides an integer polynomial in earlier coefficients by the nonzero integer $`A(n)`$. In each product the child indices obey $`\sum_i(j_i+1)\le n`$. Let $`a_k=|A(k)|`$ for sufficiently large $`k`$, and take the finitely many initial $`a_k`$ to clear the corresponding $`g_k`$. Then

~~~math
 D_N=\prod_{k=0}^N a_k^{\lfloor (N+1)/(k+1)\rfloor}
~~~

clears $`g_0,\ldots,g_N`$. In the induction step the denominator factors $`D_{j_i}`$ from a product have total exponent for the factor at index $`k`$ at most $`\lfloor n/(k+1)\rfloor`$. All children have index smaller than $`n`$, and the factor with index $`n`$ clears the division by $`A(n)`$. The divisibility $`D_j\mid D_N`$ for $`j\le N`$ then gives a common denominator. Since $`\ln a_k=O_f(\ln(k+2))`$, its logarithm is $`O_f(N\ln^2(2N))`$. Restoring $`b`$ and shifting back by $`t`$ preserves this bound.

If $`\delta>0`$, the bound contradicts (1) for $`F`$ itself. In the other direction, benchmark optimality gives $`F(Q)=Q/(1-Q)`$ up to a polynomial, hence a rational function. This proves the differential criterion. In particular a polynomial differential relation with coefficients in the field generated by $`Q,j,E_2,E_4,E_6`$ would suffice, provided it is nonzero over that field. The Ramanujan differential identities and the expression for $`j`$ make this a differentially algebraic extension of $`\mathbb C(Q)`$. Differential algebraicity is transitive, since adjoining a differentially algebraic element and all its derivatives gives finite ordinary transcendence degree. [Ramanujan's differential identities and the modular invariant](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf)

## Sparse agreement sufficient for an ordinary subset-sum bound

For a prime $`p`$ and $`x\in\mathbb F_p^\times`$ write $`n=\lceil\log_2p\rceil`$ and let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $`Y_n(x)\le e^{n/55}`$. The finite inverse for this input supplies a nontorsion unit of degree $`d<n/316`$ and log measure $`H<3/160`$. Test that unit in the minimum to get $`\ln G_r\le 2d\ln2+rH`$. Thus if $`n\le30X`$ and $`X<r\le2X`$ then

~~~math
  h_0-\frac{\ln G_r}{r}
  >0.162-\frac{60\ln2}{316}-\frac3{160}>\frac1{100}.
~~~

Here $`h_0>0.162`$ follows from the benchmark polynomial. [Inverse theorem at a single prime, including the degree bound](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

Take the fixed parameter $`\eta=1/4096`$. As $`h_0+10\ln2<7.2`$ and $`10\ln(2r)/r<0.0013`$ for $`r\ge100000`$, every summand in (3) at these selected widths exceeds $`r/200`$ when $`X\ge100000`$. Two consequences follow.

- At any $`X\ge100000`$, the strict inequality $`\ln L_X<X|\mathcal A_{1/4096}\cap(X,2X]|/1000`$ guarantees $`Y_n(x)>e^{n/55}`$ at **every** eligible input with $`n\le30X`$. For all sufficiently large $`X`$, the simpler sufficient estimate is $`\ln L_X<2\cdot10^{-7}X^2`$.
- For any fixed differential-algebraic series $`B(Q)=\sum b_r Q^r`$ with rational coefficients, the number of matches $`b_r=u_r`$ on $`\mathcal A_{1/4096}\cap(X,2X]`$ is at most $`C_B\ln^2(2X)`$ if there is a single slow input in that range. Apply (3) just to the matching indices. Each contributes at least $`X/200`$, and their common denominator divides the prefix denominator of $`B`$ through $`2X`$. Thus a number of matches growing faster than $`\ln^2(2X)`$ at these prescribed indices on one unbounded sequence would prove the universal $`e^{n/55}`$ lower bound.

For the numerical density, take $`y=2^{18}`$ and use **all** unit residue classes modulo $`W`$. Each class has the same phase density and the same tail upper bound $`1/y+o(1)`$, since the count at each $`\ell>y`$ still uses the Chinese remainder theorem. Thus the lower limiting fraction of the block in $`\mathcal A_{1/4096}`$ is at least $`(3/64)\varphi(W)/W`$. Here is an elementary lower bound for this Euler product. Independently choose geometric exponents at primes $`\ell\le y`$ with probabilities $`(1-1/\ell)\ell^{-k}`$ for $`k\ge0`$, and let $`V`$ be the product of the chosen prime powers. Then $`\Pr(V=m)=(\varphi(W)/W)/m`$ on the supported integers. Also

~~~math
 \mathbb E\ln V=\sum_{\ell\le y}\frac{\ln\ell}{\ell-1}
 \le 2\sum_{\ell\le y}\frac{\ln\ell}{\ell}
 \le \frac4y\ln(y!)\le4\ln y ,
~~~

where both sums run over primes and $`\lfloor y/\ell\rfloor\ge y/(2\ell)`$. Markov's inequality gives $`\Pr(V\le y^8)\ge1/2`$, while the harmonic sum to $`y^8`$ is at most $`1+8\ln y`$. Hence $`\varphi(W)/W\ge1/(2+16\ln y)>1/202`$. The selected fraction eventually exceeds $`1/4500`$. This proves the stated $`2\cdot10^{-7}`$ bound.

There is also a direct height estimate. Put $`\lambda=\liminf_X X^{-2}\ln L_X`$. Apply (3) with this density and $`\ln G_r=(h_0-\delta)r+o(r)`$. If $`\delta>(h_0+10\ln2)/4096`$, each summand is at least $`(\delta-(h_0+10\ln2)/4096-o(1))X`$. Combining with the complementary case gives

~~~math
 \inf_P M(P)\ge\alpha\,\exp\!\left(-7.2/4096-22500\lambda\right).
~~~

In particular $`\lambda\le2\cdot10^{-7}`$ would give $`\inf_P M(P)>1.168`$. The selected indices depend only on the degree-ten polynomial. Existence of the required matches, or an independent upper bound of the requisite size on the actual common denominators, remains open.

## Every fixed arithmetic progression retains the distinction

Fix a progression $`r\equiv a\bmod b`$ and set $`g=\gcd(a,b)`$, allowing $`a=0`$. Write $`r=g m`$, so $`m\equiv a/g\bmod(b/g)`$. Within this progression impose by the Chinese remainder theorem a single fixed residue class on which $`m`$ is coprime to $`2g`$ and to every prime through $`y`$. This is compatible since the original reduced residue is already a unit modulo $`b/g`$. Include every prime of $`2gb`$ among the primes through $`y`$. The same argument as above, now with phases $`w_i^{gm}`$, gives a positive proportion of these indices in each sufficiently large block for which all four cosines are positive and $`m-\varphi(m)\le\eta m`$.

In the factorization of $`1+Z^{gm}`$ retain the product of the polynomials $`\Phi_{dm}(Z)`$ over $`d\mid2g`$ with $`d\nmid g`$. Their total degree is $`g\varphi(m)`$ because $`\gcd(m,2g)=1`$ and $`\sum_{d\mid2g,\ d\nmid g}\varphi(d)=g`$. Thus the complementary degree is at most $`\eta r`$. Every fixed prime of $`2g`$ eventually misses all the retained norms. In characteristic $`\ell`$, roots of the reduction of $`\Phi_k`$ have exact order $`k/\ell^{v_\ell(k)}`$, by the factorization of $`Z^k-1`$ and the Frobenius identity. At a prime above $`\ell\mid2g`$ this order would be at least $`m`$, but the residue fields are fixed and finite. At primes of $`m`$ the binomial argument costs at most $`10\ln m`$ per retained factor. Removing all factors at primes dividing $`2gm`$ therefore costs $`O_g(\ln m)`$.

For any remaining rational prime $`\ell`$, each prime above it that contributes assigns one order $`dm`$ to the reduction of $`\alpha`$. Removing the prime divisors of $`2g`$ from this order recovers $`m`$ uniquely. The reciprocal root has the same order and is distinct once $`m>2`$. Hence each rational prime contributes to at most five labels $`r`$, precisely the property used in (3). We obtain (1), with a progression-dependent positive lower constant, using only the denominators of $`u_r`$ on the given progression. It follows that a single fixed section $`\sum_{k\ge0}u_{a+bk}Q^k`$ with $`1\le a\le b`$ is differentially algebraic exactly when there is no drop. This includes every one of the 31 residue classes used in the parity comparison. A nonzero fixed rational periodic multiplier of the coefficients gives the same criterion. On a class where the multiplier is nonzero, undoing it costs a single fixed factor in the common denominator.
