# Additive doubling of large subsets at every prime

Let $`n=\lceil\log_2 p\rceil`$ at a prime $`p`$. For $`x\in\mathbb F_p^\times`$ of order at least $`n`$, put

~~~math
 S=\left\{\sum_{i=0}^{n-1}e_ix^i:e_i\in\{0,1\}\right\},\qquad Y=|S|,\qquad g=\frac{\ln Y}{n}.
~~~

The elements of $`S`$ are counted once each. Fix an integer $`b_0\ge1`$. For any $`E\subseteq b_0S-b_0S`$ with $`|E|\ge2`$, including every such subset of $`S`$, define

~~~math
 \eta=\min\!\left(1,\frac{\ln |E|}{\ln Y}\right),\qquad D=\frac{|E+E|}{|E|},\qquad
 J=\frac{|E|^3}{|\{(a,b,c,d)\in E^4:a+b=c+d\}|}.
~~~

**Theorem.** Along every sequence of primes tending to infinity and eligible multipliers with $`g\to0`$, uniformly in the choice of $`E`$,

~~~math
 \liminf\frac{\ln((1+\ln Q)/\eta)}{g^{-1/3}\ln(1/g)}
 \ \ge\ c_*:=\frac{(9/4)^{1/3}}3,\qquad Q=D\ \text{or}\ J.                \tag{1}
~~~

In particular a subset of size at least $`Y^\eta`$ for fixed $`\eta>0`$ and bounded doubling forces $`Y\ge e^{cn}`$ at every sufficiently large eligible prime. The same conclusion holds if the subset has at least a fixed positive multiple of $`|E|^3`$ additive quadruples. Previous power-size subset estimates used a density-one set of primes or a condition on $`g\ln n`$. The argument here obtains a characteristic-zero model at the prime in question from the subset's own small doubling. [Earlier doubling and energy estimates](../2026-12-15/additive-doubling-of-every-large-subset-of-the-original-endpoints.md)

## Recovering the pair-sum equalities at the original prime

Here is the intermediate result. Write $`v=\ln(1/g)`$ and $`Z=1+\ln((1+\ln D)/\eta)`$. If

~~~math
                         g v Z^2\longrightarrow0,                         \tag{2}
~~~

then at every sufficiently late pair $`(p,x)`$ there is a monic irreducible unit polynomial $`P`$, of a nontorsion algebraic number $`\alpha`$, marked by $`P(x)=0\bmod p`$. For every fixed $`b,C\ge1`$, all congruences $`W(x)=0`$ with integer coefficients bounded by $`b`$ and degree at most $`Cn`$ satisfy $`W(\alpha)=0`$, for sufficiently late pairs. The converse holds by reduction. Its degree $`d`$ and log measure $`H=\ln M(\alpha)`$ satisfy $`d\le n`$ and $`H\le(1+o(1))g`$.

First suppose $`g\ln n/v\le (\ln2)/2`$. Use the known all-prime marked unit with $`H\le(1+o(1))g`$ and $`d/n\le(1+o(1))g/v`$. For each proposed nonzero $`W`$, a nonzero resultant with $`P`$ has logarithmic absolute value at most $`d\ln(b(Cn+1))+CnH<\ln p`$. Since the common reduction root makes the resultant divisible by $`p`$, it must vanish. This proves the intermediate result in this range. [All-prime inverse bounds, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

It remains to treat indices with $`\ln n>(\ln2)v/(2g)`$. Here $`1/g=n^{o(1)}`$, and (2) implies $`\exp(O(Z))=n^{o(1)}`$. By Sanders' Bogolyubov–Ruzsa lemma, $`2E-2E`$ contains a proper symmetric coset progression of rank $`r\le C_0(1+\ln D)^6`$ and log size at least

~~~math
          \ln|E|-C_0(1+\ln D)^6\ln(2+\ln D).
~~~

The loss is $`n^{o(1)}`$, while $`\ln|E|\ge\eta ng=n^{1-o(1)}`$. The subgroup in the progression is trivial because $`2E-2E`$ is contained in a translate of $`8b_0 S`$, of size at most $`Y^{\lceil\log_2(8b_0+1)\rceil}<p`$ by binary digit planes. Thus its longest coordinate gives an arithmetic progression of nonzero step and length $`L`$ with $`\ln L\ge\eta ng/(2r)`$ and $`r\ge1`$. [Sanders, Theorem 1.1](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf#page=2)

Choose an integer $`k\ge2`$ with $`3a/k\le\eta/(4r)`$, where $`a=\lceil\log_2(8b_0k+1)\rceil`$. We can take $`k=\lceil(C_1 r/\eta)^2\rceil`$ with a constant $`C_1`$ depending only on $`b_0`$, so $`\ln(2k)=O(Z)`$ and $`k=n^{o(1)}`$. Retain a subprogression $`I`$ of length $`U=\lceil\exp(3ang/k)\rceil\le L`$. Set $`B=\ln(kU)`$. Uniformly over these choices,

~~~math
        B\ll ng\ln(2k)/k,\qquad kB=o(n).                                \tag{3}
~~~

Here $`ng/k=n^{1-o(1)}`$ absorbs the rounding and the factor $`k`$ inside the logarithm.

For each integer $`s`$ with $`1\le s\le n/k`$, consider $`I+x^s I+\cdots+x^{(k-1)s}I`$. Each shifted progression comes from a dilation of $`2E-2E\subseteq4b_0 S-4b_0 S`$. Thus the whole sum is represented on at most $`2n`$ positions with digits in $`[-4b_0k,4b_0k]`$. Translate the digits to $`[0,8b_0k]`$, split into two consecutive blocks of length $`n`$, and use $`a`$ binary planes on each. This gives at most $`Y^{2a}`$ distinct sums. There are $`U^k>Y^{2a}`$ choices of summands. Subtracting two with the same endpoint and canceling the common progression step yields an integer polynomial

~~~math
        0\ne W_s,\qquad \deg W_s\lt k,\qquad
        \ln\|W_s\|_1\le B,\qquad W_s(x^s)=0\pmod p.                     \tag{4}
~~~

The two parameter tuples are different, so some coefficient is nonzero. Every coefficient is smaller than $`p`$ in absolute value by (3).

Factor $`W_1`$ over the integers and take an irreducible primitive factor $`P`$ marked at $`x`$. No nonzero integer content of $`W_1`$ is divisible by $`p`$. Its root $`\alpha`$ is nonzero, $`d=\deg P<k`$, and $`H=\ln M(P)\le B`$ by multiplicativity and the coefficient bound for Mahler measure. In the next step $`P`$ can still have a nonunit leading coefficient.

**Choice of stride.** At most $`\log_2 d`$ primes $`\ell`$ satisfy $`[\mathbb Q(\alpha^\ell):\mathbb Q]<d`$. For each such $`\ell`$, the map from the conjugates of $`\alpha`$ to their $`\ell`$th powers has constant fiber size at least two. Starting with one conjugate, process any finite list of these distinct primes. At a prime $`\ell`$, every conjugate reached so far has at least two choices in its coset of the $`\ell`$th roots of unity. The cosets from different starting conjugates at this stage are disjoint because ratios of the starting conjugates belong to the roots of unity of order dividing the product of the preceding primes. Thus after $`j`$ primes there are at least $`2^j`$ conjugates.

Put $`T=n/(16k\max(1,H))`$. By (3) we have $`T\gg1/(g\ln(2k))`$. It follows that $`T\to\infty`$ and $`T/\ln T\gg 1/(g\ln(2k)v)`$. Condition (2) makes this last bound an unbounded multiple of $`\ln(2k)`$. The prime number theorem on $`[T/2,T]`$ therefore supplies a prime $`\ell`$ in this interval with $`[\mathbb Q(\alpha^\ell):\mathbb Q]=d`$. The polynomial $`W_\ell(T_0^\ell)`$ in the indeterminate $`T_0`$ and $`P(T_0)`$ share the root $`x`$ modulo $`p`$. Their resultant, if nonzero, satisfies

~~~math
 \ln|\mathrm{Res}(P(T_0),W_\ell(T_0^\ell))|
        \le dB+(k-1)\ell H\le o(n)+n/16<\ln p .
~~~

The resultant bound includes the leading coefficient of $`P`$ in $`M(P)`$. Thus $`W_\ell(\alpha^\ell)=0`$. The absolute logarithmic height multiplies by $`\ell`$ under powering. Since this stride preserves degree, $`\ln M(\alpha^\ell)=\ell H`$. Divisibility by the primitive minimal polynomial gives $`\ell H\le B`$, even for a nonmonic polynomial. Consequently

~~~math
          H\ll (kB/n)\max(1,H)=o(1)\max(1,H).
~~~

This forces $`H=o(1)`$. Eventually $`M(P)<2`$, so both its leading and its nonzero constant coefficient have absolute value one. Normalize $`P`$ to be monic. If $`\alpha`$ were a root of unity of order $`m`$, then $`\varphi(m)=d`$ gives $`m\le2d^2`$ (by the prime-power formula for $`\varphi`$), and $`\mathop{\mathrm{ord}}_p(x)\mid m`$. This is impossible since $`d\le k=n^{o(1)}`$.

We now have $`d\ln n=o(n)`$ and $`H=o(1)`$. For every fixed coefficient cap and width multiple, the same resultant estimate as in the first range lifts every relation at once. In particular, the number of native binary endpoints is exactly $`Y`$. The small-height bound on the collision probability of a fair binary word at any width gives $`g\ge H(1-Ce^{-c/H})`$. This proves $`H\le(1+o(1))g`$ and completes the recovery. [Fair collision estimate, equation (3) with retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

## From a faithful model to the doubling bound

Put $`V(g)=g^{-1/3}\ln(1/g)`$. If (1) failed for $`Q=D`$, there would be a sequence and $`\theta<c_*`$ with $`(1+\ln D)/\eta\le e^{\theta V(g)}`$. Then $`Z=O(1+V(g))`$ satisfies (2), since $`g v V(g)^2=g^{1/3}v^3\to0`$. Use the model just proved. Each member of $`E`$ lifts uniquely as a value of a word with coefficients in $`[-b_0,b_0]`$, and the lift has the same doubling. Indeed for any two representations of the same residue the difference has coefficient cap $`2b_0`$, and for equality of pair sums it has cap $`4b_0`$. Both kinds of congruence lift by the intermediate result.

The weak polynomial Freiman–Ruzsa theorem in the lattice $`\mathbb Z[\alpha]\simeq\mathbb Z^d`$ gives a subset of the lift of size at least $`|E|(2D)^{-C}`$ contained in a rational affine subspace of dimension $`s\le C\ln(2D)`$, for an absolute $`C`$. Scale each embedding coordinate by $`\max(1,|\sigma\alpha|)^{-(n-1)}`$ and use the maximum norm in the resulting real Minkowski space. Distinct algebraic integers have scaled separation at least $`u=e^{-(n-1)H/d}`$ because their nonzero difference has absolute field norm at least one. Each lifted endpoint has scaled norm at most $`b_0 n`$. Balls of radius $`u/2`$ around the selected points, within their affine span, are disjoint in their interiors. Comparing with a ball of radius $`2b_0n+u/2`$ about any selected point gives

~~~math
 |E|(2D)^{-C}\le(1+4b_0 n/u)^s,\qquad
 \frac{1+\ln D}{\eta}\gg_{b_0}\frac{ng}{\ln(2n)+nH/d}
          \gg_{b_0}\min\!\left(d,\frac{ng}{\ln(2n)}\right).
~~~

This also covers $`s=0`$. [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2) · [Packing at the conjugates](../2026-12-15/additive-doubling-of-every-large-subset-of-the-original-endpoints.md#packing-a-subset-of-small-additive-doubling)

We have $`d\to\infty`$ by bounded-degree finiteness, since $`H\to0`$ for nontorsion units. Louboutin's improvement of the Dobrowolski bound gives $`H\ge(9/4-o(1))(\ln\ln d/\ln d)^3`$. With $`H\le(1+o(1))g`$ this yields $`\ln d\ge(c_*-o(1))V(g)`$. Indeed, first $`\ln\ln d\ge v/3-O(1)`$, then substitute back. Since $`d\le n`$, $`\ln n\ge(c_*-o(1))V(g)`$ as well and $`v+\ln\ln(2n)=o(\ln n)`$. Thus the logarithm of both terms in the last minimum is at least $`(c_*-o(1))V(g)`$. This contradicts the choice of $`\theta`$. [Louboutin's constant, recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

For $`Q=J`$, suppose that $`(1+\ln J)/\eta\le e^{\theta V(g)}`$ with $`\theta<c_*`$. The known all-prime source of degree at most $`n`$ and log measure at most $`(1+o(1))g`$ gives the same lower bound on $`\ln n`$ independently of (2). Therefore $`1+\ln J=o(\eta ng)`$. The Balog–Szemerédi–Gowers theorem gives a subset $`E'\subseteq E`$ of size at least $`|E|(2J)^{-C}`$ with difference-set ratio at most $`(2J)^C`$. The sum-difference inequality gives doubling at most $`(2J)^{3C}`$. For $`E'`$ the new value of $`\eta`$ is at least $`(1-o(1))\eta`$. Applying the doubling result just proved contradicts $`\theta<c_*`$. [Reiher and Schoen, quantitative Balog–Szemerédi–Gowers theorem](https://arxiv.org/abs/2308.10245) · [Sum-difference passage](../2026-12-15/additive-doubling-of-every-large-subset-of-the-original-endpoints.md#packing-a-subset-of-small-additive-doubling)

## Two consequences in the prime field

* Let $`L`$ be the largest length of an arithmetic progression of nonzero step contained in $`b_0S-b_0S`$. Along any slow sequence, $`\ln L/\ln Y\le\exp(-(c_*-o(1))V(g))`$. Apply (1) to the progression, whose doubling is at most two. In particular this controls even progressions containing a vanishing fraction of the distinct endpoints.
* If $`|E|\ge Y^{\eta_0}`$ for a fixed $`\eta_0>0`$, every nonempty $`F\subseteq\mathbb F_p`$ satisfies $`|E+F|/\sqrt{|E||F|}\ge\sqrt D`$. Indeed Plünnecke's inequality with base $`F`$ gives $`|E+E|\le |E+F|^2/|F|`$. Thus the growing doubling bound also applies, on the double logarithmic scale, to adding arbitrary nonzero dilates of another selected endpoint set. Taking sets from consecutive blocks tests the ordinary binary word itself. [Petridis, Plünnecke's inequality](https://arxiv.org/abs/1101.3507)

For the ternary sums on every fifth power with $`j=\lfloor n/5\rfloor`$ sites, their distinct endpoints belong to $`2S`$. If their number is $`K`$, then $`Y\le16K^5`$ by splitting the binary word into five residue classes and at most four remaining bits. Hence any subset of size at least $`K^{\delta}`$ for fixed $`\delta>0`$ has size at least $`Y^{\delta/5-o(1)}`$. All the doubling and energy conclusions apply to this row at the original prime, with the rate $`g`$ still measured on the original binary word. [Fifth-power rows and binary counts](the-support-gain-from-wide-digit-sums-on-a-fifth-power-row.md)

The general exponential lower bound for $`Y`$ remains open. A vanishing exponent would now require the expansion in (1) for every power-sized subset at each such prime.
