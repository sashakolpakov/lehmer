# A measure gap for residual orders supported on finitely many primes

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit, $`d=\deg P`$ and $`H=\ln M(P)`$. At an auxiliary prime $`p`$, count residual roots in $`\overline{\mathbb F}_p`$ with multiplicity. Call $`P`$ stable under powers if no two distinct conjugates have a root of unity as their quotient. Every polynomial $`P^{[n]}`$ of their $`n`$th powers is then squarefree over $`\mathbb Q`$. Minimizers of the powered coefficient score have this property. [Why winning degrees are stable](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

**All power-of-two orders together.** If every residual root at three has order a power of two, every reciprocal $`P`$ satisfies $`H>1/100`$, in every degree. If $`P`$ is also stable under powers and $`d\ge8192`$, then $`M(P)>20/17`$, above the degree-ten benchmark. More generally let $`\delta`$ be the fraction of the degree in all such orders. Along stable reciprocal polynomials as $`d\to\infty`$,

~~~math
                         H\ \ge\ \frac{\ln3}{4}\,\delta-o(1).
~~~

This allows arbitrarily many orders and arbitrary multiplicities. In the modular generating product, the full reciprocal family consists modulo three of products of the eta factors attached to these orders. No individual factor needs to carry a positive fraction of the degree. [Individual eta factors and the benchmark](root-powering-in-the-euler-product-and-an-eta-factor-that-excludes-a-first-drop.md)

**Removing any fixed set of prime factors.** Fix $`p`$, a finite set $`S`$ of primes different from $`p`$, and $`\epsilon>0`$. From each residual order remove every prime power supported on $`S`$. Let $`\delta`$ be the fraction of the degree whose remaining order is at most

~~~math
                   X_d=\frac{\sqrt d}{(\ln d)^{(3|S|+1)/2+\epsilon}} .
~~~

Then, uniformly in stable $`P`$,

~~~math
                  H\ \ge\ \frac{\ln p}{2(|S|+1)}\,\delta-o_{p,S,\epsilon}(1).   \tag{1}
~~~

Thus for any stable sequence of measure tending to one, almost all the residual degree has remaining order above $`X_d`$. If every order is supported on $`S`$, there is a positive gap for all nontorsion units in the class, by descent below. The last section gives a consequence for ordinary subset sums in a prime cycle.

## Two estimates on powered discriminants

For a root $`z`$ of $`\bar P=P\bmod p`$ of multiplicity $`u`$, let $`[z]`$ be its Teichmüller lift, the unique root of unity of order prime to $`p`$ with residue $`z`$. Normalize $`v_p(p)=1`$. Every conjugate $`\alpha_i`$ above $`z`$ satisfies $`v_p(\alpha_i-[z])\ge1/u`$. Indeed pass to a finite unramified extension of $`\mathbb Q_p`$ containing the lifts. Hensel factorization gives a monic local factor above $`z`$ of degree $`u`$, reducing to $`(T-z)^u`$. Translating by $`[z]`$ makes its nonleading coefficients divisible by $`p`$. At a root of positive valuation less than $`1/u`$ the leading term would have strictly smallest valuation.

For every $`n`$ used below the discriminant $`D_n`$ of $`P^{[n]}`$ is a nonzero integer. Hadamard's inequality on the Vandermonde rows $`(1,y,\ldots,y^{d-1})`$ at $`y=\alpha_i^n`$ gives

~~~math
               v_p(D_n)\ln p\ \le\ \ln|D_n|\ \le\ d\ln d+2n(d-1)H .    \tag{2}
~~~


First take $`n`$ prime to $`p`$. Suppose a collection of residual roots is a union of full cosets of the group of $`n`$th roots of unity, with constant multiplicity within each coset. Write $`R`$ for their total multiplicity. A coset of multiplicity $`u`$ contributes $`nu`$ conjugates whose $`n`$th powers are at valuation distance at least $`1/u`$ from one common lift, by multiplicativity of the Teichmüller lift. Its ordered pairs of distinct conjugates contribute at least $`nu(nu-1)/u\ge(n-1)nu`$ to $`v_p(D_n)`$. Thus $`v_p(D_n)\ge(n-1)R`$. [Earlier rotation estimate for squarefree reductions](../2026-12-13/rotations-of-residue-roots-with-many-different-return-times.md)

Second take $`n`$ a power of $`p`$ and choose any $`L`$ distinct residual values with total multiplicity $`R`$. Within one value of multiplicity $`u`$ the initial mutual valuations are at least $`1/u`$. For units $`x,y`$ with $`v_p(x-y)=v>0`$, the binomial theorem gives $`v_p(x^p-y^p)\ge\min(pv,1+v)`$. Iteration gives at least $`\min(n/u,1)`$ after the $`n`$th powers. The contribution to $`v_p(D_n)/n`$ is at least $`u(u-1)\min(1/u,1/n)\ge(1-1/n)u-n/4`$. For $`u\le n`$ the deficit is $`u(1-u/n)\le n/4`$. For $`u\ge n`$ there is no deficit. Hence

~~~math
                        v_p(D_n)/n\ge(1-1/n)R-nL/4 .                    \tag{3}
~~~

In particular if $`L=o(d/\ln d)`$ values carry a fraction $`\gamma`$ of the degree, then $`H\ge\gamma(\ln p)/2-o(1)`$. Use (2) and take $`n`$ within a factor $`p`$ of $`\sqrt{d\ln d/L}`$. This estimate allows arbitrary residual orders.

## The power-of-two family and the explicit cutoff

Take $`p=3`$, $`m=2^a`$ and $`n=3^b`$, both at least two. On the primitive roots of any order $`2^j`$, reciprocity and Frobenius give equal multiplicities since $`-1`$ and $`3`$ generate $`(\mathbb Z/2^j)^\times`$. For $`j\ge3`$ this follows from $`v_2((-3)^{2^k}-1)=k+2`$, and the smaller orders follow directly. If $`2^j>m`$, multiplication by an $`m`$th root of unity preserves exact order. Apply the first estimate with $`m`$ to all those higher layers. Every remaining dyadic order divides $`m`$, so there are at most $`m`$ residue values left. Apply (3) with $`n`$ to these. Adding the two copies of (2) gives

~~~math
 4H\ \ge\ \ln3\left[\left(1-\frac1{\min(m,n)}\right)\delta
                          -\frac{mn}{4d}\right]
                        -\left(\frac1m+\frac1n\right)\ln d .              \tag{4}
~~~

Powers $`m,n`$ within fixed factors of $`(d\ln d)^{1/3}`$ give an error $`O((\ln d)^{2/3}/d^{1/3})`$ in the first assertion.

For $`\delta=1`$ and $`8192\le d\le49152`$ take $`(m,n)=(64,81)`$. The lower bound for $`H`$ exceeds $`0.1638`$ at both endpoints. Its only possible stationary point is a maximum, since the variable part is $`-c/d-b\ln d`$ with $`b,c>0`$. On $`8192\cdot6^h\le d\le8192\cdot6^{h+1}`$ for $`h\ge1`$ take $`(m,n)=(64\cdot2^h,81\cdot3^h)`$. Then $`mn/(4d)\le1296/8192`$ and $`1/\min(m,n)\le1/128`$. The last term subtracted in (4) is at most $`(1/128+1/243)\ln(8192\cdot36)<0.151`$, since the denominators at least double at each step while the logarithm increases by $`\ln6`$. This gives $`H>0.19`$. Both bounds exceed $`\ln(20/17)<0.163`$.

On $`512\le d\le8192`$ use $`(m,n)=(32,27)`$. Both endpoints give $`H>0.042`$ and the same derivative test applies. For $`d<512`$ at most nine distinct dyadic orders occur, since the least sum of the sizes of $`k`$ distinct primitive layers is $`2^{k-1}`$. One full layer therefore has degree fraction at least $`1/9`$. It is a signed binomial power. Equation (1) of the individual eta-factor bound, with $`\rho=1`$, gives $`H>0.0126`$ at that fraction. Its parameters are $`A=\ln3`$, $`B=9\ln6/4-A/4`$, $`j=3`$, giving $`4A^2/(189(A+2(B-3A)))`$. The numerical comparisons in this paragraph and the preceding one follow, for example, from the convergent series $`\ln x=2\sum_{j\ge0}((x-1)/(x+1))^{2j+1}/(2j+1)`$ at $`x=2,3,20/17`$. [Individual binomial estimate](root-powering-in-the-euler-product-and-an-eta-factor-that-excludes-a-first-drop.md#how-much-of-an-eta-factor-is-present-modulo-three)

## Counting the orders outside the rotation cosets

Write an eligible order as $`r=b\prod_{s\in S}s^{w_s}`$ with $`b\le X_d`$, prime to $`p`$ and to $`S`$. Set $`t_b=\mathop{\mathrm{ord}}_b(p)`$, with $`t_1=1`$. Take $`K=\ln d\ln\ln d`$ for sufficiently large $`d`$. For each $`s\in S`$ choose $`n_s=s^{a_s}\in[K,sK)`$, and choose a power $`n_p\in[K,pK)`$ of $`p`$.

For each $`s`$ there is a constant $`c_s`$, depending only on $`p,S`$, such that if

~~~math
                         w_s\ge a_s+c_s+v_s(t_b),                      \tag{5}
~~~

then each Frobenius orbit of exact order $`r`$ is a union of full cosets of the $`n_s`$th roots of unity. On the right $`v_s(t_b)`$ denotes the $`s`$-adic valuation. To see this put $`t=\mathop{\mathrm{ord}}_{r/s^{w_s}}(p)`$ and take $`h=s-1`$ for odd $`s`$, $`h=2`$ for $`s=2`$. The $`s`$-adic valuation of $`t`$ is bounded by the maximum of $`v_s(t_b)`$ and the numbers $`v_s(\ell-1)`$ for $`\ell\in S\setminus\{s\}`$, using the orders of the unit groups modulo $`\ell^a`$. One can take $`c_s=v_s(p^h-1)+\max(\{0\}\cup\{v_s(\ell-1):\ell\in S\setminus\{s\}\})`$.

The element $`p^{ht}`$ fixes the prime-to-$`s`$ part of $`r`$. On the $`s`$-part it generates the subgroup congruent to one modulo $`s^{v_s(p^h-1)+v_s(t)}`$ whenever (5) holds. Indeed raising a unit $`1+s^c u`$ with $`s\nmid u`$ to the $`s`$th power increases its distance valuation from one by exactly one when $`c\ge1`$ for odd $`s`$, or $`c\ge2`$ for $`s=2`$. This follows by binomial expansion and gives the order of the generator at each power. Raising to an exponent prime to $`s`$ preserves this valuation. For a primitive root of order $`r`$, multiplying by any $`n_s`$th root of unity corresponds to an exponent congruent to one modulo $`r/s^{w_s}`$ and modulo $`s^{w_s-a_s}`$. Such an exponent is therefore a power of $`p`$ modulo $`r`$. Multiplicities are constant along its Frobenius orbit.

When (5) fails for every $`s`$, the number of possible *distinct values* at fixed $`b`$ is at most

~~~math
             C_{p,S}\,\varphi(b)\,K^{|S|}(t_b)_S ,
~~~

where $`(u)_S=\prod_{s\in S}s^{v_s(u)}`$. Indeed all their $`s`$-parts lie in groups of sizes at most $`s^{a_s+c_s+v_s(t_b)}`$. The prime-to-$`S`$ part has $`\varphi(b)`$ choices.

We use the elementary estimate

~~~math
       \sum_{\substack{b\le X\\(b,p\prod_{s\in S}s)=1}}(t_b)_S
                     \ll_S X(1+\ln(2X))^{2|S|}.                       \tag{6}
~~~

For $`b>1`$, each $`s`$-part of $`t_b`$ is at most the largest $`s`$-part of $`\ell-1`$ over prime divisors $`\ell`$ of $`b`$, since $`s\nmid b`$. Assign each $`s`$ to such a prime and group those assigned to the same prime into a block $`I`$. For one partition of $`S`$, sum over distinct choices of primes for the blocks. There are at most $`X/\prod_I\ell_I`$ multiples of their product. Dropping the distinctness condition after imposing this bound gives a product of sums $`\sum_{\ell\le X}(\ell-1)_I/\ell`$. Each sum is $`O_I((1+\ln(2X))^{|I|+1})`$. In fact one may sum over all integers $`\ell\ge2`$ and majorize $`(\ell-1)_I`$ by the sum of its divisors. For each $`I`$-smooth divisor $`u\le X`$, the sum of $`1/\ell`$ over $`\ell\equiv1\bmod u`$, $`\ell\ge2`$, is at most $`(1+\ln X)/u`$. There are $`O_I((1+\ln(2X))^{|I|})`$ choices of $`u`$. Summing the finitely many partitions proves (6), including the empty-set case directly.

Assign each order meeting (5) to one qualifying $`s`$ and use its contribution to $`v_p(D_{n_s})`$. The remaining eligible values number at most $`L\ll_{p,S}K^{|S|}X_d^2(1+\ln(2X_d))^{2|S|}`$ by (6) and $`\varphi(b)\le X_d`$. Thus $`n_pL/d=o(1)`$ by the logarithmic saving in $`X_d`$. Use (3) for these remaining values. Add all $`|S|+1`$ inequalities (2), each divided by its own $`nd`$. The loss from the $`\ln d/n`$ terms tends to zero, as does the loss from $`1/n`$ times the assigned masses. This proves (1).

## Descent and ordinary subset sums in a prime cycle

If all residual orders are supported on $`S`$, the positive gap persists without the stability hypothesis. Partition the complex conjugates into classes whose pairwise quotients are roots of unity. Galois symmetry gives a common class size $`k`$. The product of each class is a root of unity times the $`k`$th power of any member, so the different products are distinct and have no torsion quotient. They form the full orbit of a nontorsion algebraic unit. Its Mahler measure is identical to the original one because all members of a class have equal modulus. Its reductions are products of the original reductions, and hence still have orders supported on $`S`$. Inversion preserves the new orbit if the original polynomial was reciprocal. This gives the same explicit $`H>1/100`$ in the reciprocal dyadic family. In general (1) gives a positive gap in all sufficiently large descended degrees, and finiteness at bounded degree and bounded measure gives it in the remaining degrees. For the benchmark comparison in the dyadic family, the cutoff $`8192`$ refers to the descended degree. Any improvement would thus have a representative in the finite list of stable polynomials of degree below $`8192`$ and measure below the benchmark. [Descent by products of torsion classes](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Here is a criterion involving an actual word at a single prime. Fix an auxiliary prime $`p`$, a finite set $`S`$ of other primes, and constants $`C,L`$. At a sufficiently large prime $`q`$, put $`n=\lceil\log_2 q\rceil`$ and take a multiplier $`x`$ of order at least $`n`$. Suppose a nonzero signed relation $`W(x)=0\bmod q`$ is given, with coefficients in $`\{-1,0,1\}`$ and its initial monomial removed. Suppose every root of $`W\bmod p`$ has order supported on $`S`$. Allow a product $`D`$ of cyclotomic polynomials, including $`D=1`$, such that

~~~math
                     \deg(DW)\le Cn,\qquad \|DW\|_1\le L.
~~~

Then the first $`n`$ powers of $`x`$ have at least $`\exp(cn)`$ distinct ordinary binary subset sums, for some $`c=c(p,S,C,L)>0`$. Each fair binary endpoint has probability at most $`\exp(-cn)`$.

Indeed every nontorsion unit factor of $`DW`$ divides $`W`$ and inherits the residual-order hypothesis. The just-proved gap applies uniformly to these factors. The all-prime sparse-relation bound applied to $`DW`$ now gives the assertion. Explicitly, if the normalized negative logarithm of the largest atom tended to zero, its inverse theorem would give a nontorsion unit polynomial $`P`$ vanishing at $`x`$ with $`d=o(n)`$ and $`H=o(1)`$. Unless $`P`$ divides $`DW`$, the resultant is a nonzero multiple of $`q`$ with absolute value at most $`L^d\exp(CnH)=\exp(o(n))`$, a contradiction. Divisibility contradicts the uniform gap. [All-prime inverse theorem and resultant estimate](../2026-12-16/the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation)

The word itself may have unbounded Hamming weight. For example, a signed sum of a fixed number $`k`$ of finite arithmetic progressions of exponents and span $`O(n)`$ has the required multiplier $`D`$ if every stride is $`O(n)`$. Take one factor $`1-T^s`$ per stride, up to sign. The resulting one-norm is at most $`k2^k`$ by the finite geometric-sum identity. The residual-order hypothesis stays on $`W`$ itself. For unrestricted multipliers we still lack a guarantee of a relation meeting these hypotheses, or a comparable bound when the residual orders retain a large part outside $`S`$.
