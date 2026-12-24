# One binary polynomial constant on the lifts of a residue

Let $p$ be an $n$-bit prime, $`x\in\mathbb F_p^\times`$ with order greater than $p^{1/3}$, and $z$ any integer representing $x$. Use ordinary bits, starting at exponent zero. The following single target is equivalent to uniform exponential growth of ordinary subset sums.

**Question.** Is there an absolute integer $C$ such that at every sufficiently large prime and every such $x$ there is a polynomial $F$ of degree below $Cn$, with coefficients zero or one, satisfying

~~~math
             \boxed{F(z+jp)\equiv p\pmod{p^2}
                            \quad\text{for all }0\le j\lt p?}             \tag{1}
~~~

Equivalently $F(z)\equiv p\bmod p^2$ and $F'(z)\equiv0\bmod p$. The same bits must work for every lift. We prove (1) unconditionally with length

~~~math
                    O\left(n\left(\frac{\ln n}{\ln\ln n}\right)^3\right).
                                                                         \tag{2}
~~~

The missing step is to make the length linear.

## One new value suffices

Write $`A_m(y;M)=\sum_{i=0}^{m-1}\{0,y^i\}\bmod M`$. Even the following weaker test is equivalent. For some fixed $C$, along an unbounded sequence of $n$, at a fraction tending to one of the $n$-bit primes, for every eligible $x$ and **each** lift $y$ modulo $p^2$ one has

~~~math
              \boxed{|A_{Cn}(y;p^2)|>|A_{Cn}(x;p)|.}                 \tag{3}
~~~

This asks for a single collision modulo $p$ that separates at the given lift. It follows from (1) by comparison with the empty word.

Here is an elementary observation about (3). If the binary sums at $x$ on $m$ positions cover $`\mathbb F_p`$, then for each lift there is even a zero-one word on $3m$ positions giving zero modulo $p$ and a nonzero value modulo $p^2$. Otherwise take one representative of each residue in each of three consecutive disjoint blocks of length $m$, using the empty word for zero. Each block covers since the shift multiplies by a unit. The resulting sections $`s_i:\mathbb F_p\to\mathbb Z/p^2`$ would satisfy

~~~math
                 s_1(u)+s_2(v)+s_3(-u-v)=0
~~~

for all $u,v$. Taking $u$ or $v$ zero makes $`s_1=s_2`$ additive, impossible since any preimage of one has additive order $p^2$.

To prove the reverse implication suppose uniform growth fails. Use the [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) to choose a nontorsion unit $\alpha$ of degree $d$ with minimal polynomial $P$ and $`H=\ln M(P)<(\ln2)/(4C)`$. For every sufficiently large bit length a fixed positive fraction of the primes admit a simple root $x$ of $P$ of order above $p^{1/3}$, by [splitting and excluding the small orders](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#a-lift-passing-all-the-initial-tests). Take the lift $y$ satisfying $P(y)=0\bmod p^2$. Every signed difference $G$ on $Cn$ positions with $G(x)=0\bmod p$ satisfies $G(\alpha)=0$, because otherwise its absolute norm is divisible by $p$ but

~~~math
       \ln|\mathop{\mathrm{Norm}}(G(\alpha))|\le CnH+d\ln(Cn)<\ln p .
~~~

Then $P\mid G$ and $G(y)=0\bmod p^2$. Thus at this lift the entire partition stays unchanged, contradicting (3). This proves that (3) implies uniform growth.

## Binary coverage of a finite local ring

For the forward direction we prove a general estimate. Let $R$ be a finite commutative local ring with identity generated over the integers by a unit $z$. Its residue field is $`\mathbb F_p`$, and $x$ is the image of $z$ there. Write $`r=\mathop{\mathrm{ord}}_p(x)`$ and $`B=\ln|R|`$. Put $\lambda=10^{-6}$, $`D_0=\lceil B/\lambda\rceil`$ and let $`h_{D_0}`$ be the smallest positive log measure of an algebraic unit of degree at most $`D_0`$. Suppose

~~~math
                            \varphi(r)>D_0 .
~~~

Then for some absolute $`C_0`$,

~~~math
             \sum_{i=0}^{m-1}\{0,z^i\}=R
             \quad\text{if}\quad
             m\ge C_0 B\max(1,1/h_{D_0}).                            \tag{4}
~~~

The power basis here only needs to generate additively. The initial $1+\lfloor B/\ln2\rfloor$ powers suffice. Until the whole group is generated each new power at least doubles the size of the subgroup. Indeed a first failure to increase makes the subgroup invariant under multiplication by $z$.

For width $v$ let $`\Lambda_v`$ be the integral coefficient vectors evaluating to zero in $R$. Among its sublattices minimize

~~~math
               \ln\det M+\lambda(v-\mathop{\mathrm{rank}}M)
~~~

using covolumes in real spans and greatest rank at ties. Take a sufficiently small absolute $\delta>0$, then $`C_0`$ sufficiently large. Throughout $[\delta m,2\delta m]$ the full lattice costs $B$, so the minimizing codimension is at most $`D_0<\delta m/10`$. The same holds on all translates of these intervals because $z$ is a unit.

As in the [short interval argument](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-short-interval-for-the-integer-correction), both translates of the minimizer lie in the next minimizer by determinant submodularity. Both endpoint coordinates are active, since otherwise the minimizer and its one-step translate within the interval would contradict uniqueness. Hence codimensions do not increase. Take consecutive widths $w,w+1$ of equal codimension $D$ in this range.

If $D>0$, by [growth by one under the shift](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#moving-backwards-from-the-original-width) the rational minimizing span at $w$ consists of fitting multiples of a primitive polynomial $F$ of degree $D$. Its integer points are the integral multiples by Gauss's lemma. The optimizing lattice is their intersection with $`\Lambda_w`$ by saturation inside $`\Lambda_w`$. Orthogonalizing the successive shifts of $F$ gives lengths at least $M(F)$ by Jensen and Parseval, hence

~~~math
          (w-D)\ln M(F)+\ln|F(z)R|+\lambda D\le B.                   \tag{5}
~~~

Indeed the index term is the cardinality of the image of the multiples, and the first $w-D$ powers already generate the ring additively.

By the choice of $m$ and $`C_0`$, $`\ln M(F)<\min\{\ln2,h_{D_0}\}`$. Thus $F$ has unit leading coefficient and unit constant term, using also the active initial coordinate. All its irreducible factors are cyclotomic. For a cyclotomic polynomial vanishing at $x$ modulo $p$ the order of its complex roots must be $rp^i$ with $i\ge0$, so its degree is at least $\varphi(r)$. This follows by separating the $p$-part in the factorization of $T^u-1$ in characteristic $p$. Hence $F(x)\ne0$ in the residue field. Locality makes $F(z)$ a unit, contradicting (5).

We detail the final use of the [oblique cube estimate](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases). Since $D=0$, on each interval of length $w$ the whole relation lattice minimizes. Every rank-$`a`$ sublattice of its dual has covolume at least $e^{-\lambda a}$ by testing the kernel of a primitive dual sublattice. Given any rank-$`h`$ orthogonal projection, among disjoint $w$-site intervals one has projection trace at most $h/\lfloor m/w\rfloor$ on its coordinate span. This is a sufficiently small fraction of $h$ by our choice of $\delta$. Starting with that interval, add the remaining sites one at a time. Each inclusion is primitive with rank increase one and perpendicular quotient length one in the new coordinate, since the initial powers already generate $R$. These are the hypotheses of the estimate, giving sup norm covering radius at most $1.47$ for $`\Lambda_m`$. For any integral representative of a target element subtract a lattice point leaving each entry within $1.47$ of $1/2$. The remaining vector is binary, proving (4).

## Two coordinates and a fixed target

Take

~~~math
                  R=\mathbb Z[T]/(p,T-z)^2 .
~~~

It has size $p^3$, residue field $`\mathbb F_p`$ and unit generator $T$. Its coordinates are the value at $z$ modulo $p^2$ and the derivative there modulo $p$. Thus (4) with target $p$ gives (1) under a uniform gap, since $\varphi(r)\ge\sqrt{r/2}$, and gives (2) by the [degree estimate](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). The [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) identifies a uniform gap with uniform growth. This completes both equivalences.

For any fixed $j\ge2$ the same argument simultaneously prescribes every Taylor coefficient of order $`i<j`$ modulo $p^{j-i}$ by using $(p,T-z)^j$. The log size is $\binom{j+1}{2}\ln p$. In particular the estimate is uniform in $j$ as long as the totient condition in (4) holds.

## Keeping the first digit nearly injective

Let $a=a(n)\le n$ be integral with $a/\ln n\to\infty$. Use only those $y\bmod p^a$ which pass the [three initial tests](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#an-input-which-is-already-nearly-injective) for every stride through $n$. Uniform growth is equivalent to the following strict increase for some fixed $C$, on a fraction tending to one of the primes along an unbounded sequence of bit lengths, for every passing $y$.

~~~math
       \boxed{|A_{Can}(y;p^a)|>|A_{Can}(y;p^{a-1})|.}                \tag{6}
~~~

The forward implication of (6) follows from (4) with $R=\mathbb Z/p^a$, since $\varphi(r)\gg p^{1/6}$ and $`D_0=O(n^2)`$. This full coverage conclusion holds for all $1\le a\le n$ with the order condition alone.

For the reverse implication fix $C$ and take $`H<(\ln2)/(8C)`$ as above under failure of growth. Use the [compatible lifts](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#a-lift-passing-all-the-initial-tests) of a root of $P(T^k)$, $`n<k\le4n`$, with $P(T^k)$ irreducible and log measure $H$. For any signed difference on $Can$ sites whose value at the algebraic root is nonzero, the log absolute norm is at most

~~~math
                 CanH+kd\ln(Can)<(a/2)\ln p .
~~~

The bound follows from the depth hypothesis and the fixed degree $d$ of $P$. By the integral resultant identity every difference vanishing modulo $p^{\lceil a/2\rceil}$ already vanishes at the algebraic root and hence through every later digit. This contradicts (6) on a fixed positive fraction of primes.

For $a\to\infty$ arbitrarily slowly we still have a [double exponential upper bound on the gain](the-last-digit-gain-at-arbitrarily-slow-depths.md#a-test-using-two-ordinary-counts) in the failure construction. For instance already when $a/\ln\ln n\to\infty$, a factor of two instead of a strict increase suffices in (6).

## Fixing the first digit at two

The following version makes the first $n$ positions cover the entire first digit. Set $`r=\mathop{\mathrm{ord}}_p(2)`$, $a=rn$ and $m=Can$. Use just the lifts $y$ with

~~~math
      y\equiv2\bmod p,\qquad v\ln p\le10^{-7}\varphi(r),\qquad
      v=\max\{i\le a:y^r\equiv1\bmod p^i\}.
~~~

Uniform growth is equivalent to the existence of a fixed $C$ making

~~~math
                      |A_m(y;p^a)|>|A_m(y;p^{a-1})|                 \tag{7}
~~~

hold at **every sufficiently large prime** for every such lift.

For the forward implication use the proof of (4) up to (5) in $\mathbb Z/p^a$, without the totient hypothesis. At sufficiently large fixed $C$ a nonfull minimizer would again supply a cyclotomic product $F$. The index saved in (5) is at most

~~~math
             \ln |R|-\ln|F(y)R|
                =\min(a,v_p(F(y)))\ln p
                \le 10^{-7}\deg F.
~~~

Indeed each contributing factor has order $rp^i$, degree at least $\varphi(r)$ and valuation truncated at $a$ at most $v$ for $i=0$ and at most one otherwise, by the [prime power calculation](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#how-a-prime-power-can-be-periodic). This saving is strictly smaller than $\lambda D$, again contradicting (5).

Conversely use the [prime divisors and their lifts](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#arbitrarily-slow-growth-relative-to-the-order) under failure, with $`H<\min(10^{-8},(\ln2)/(8C))`$. Along infinitely many primes we have a lift $y$ solving $P(y^k)=0\bmod p^a$ with $1\le k\le r$, and $v\ln p\le(H+o(1))\varphi(r)$, as proved there. The corresponding bound for a signed difference $G$ is

~~~math
      \ln|\mathop{\mathrm{Res}}(P(T^k),G)|\le mH+kd\ln m
                                <(a/2)\ln p
~~~

whenever the resultant is nonzero. Here $`kd\ln m=O_{C,d}(rn)=o(a\ln p)`$. The polynomial $P(T^k)$ may be reducible. To handle this, choose its monic irreducible factor $Q$ vanishing modulo $p$ at two. This factor is unique because two is a simple root. All other factors are units at $y$, so $Q(y)=0\bmod p^a$. Use the same bound with $Q$ alone, since $\deg Q\le kd$ and $\ln M(Q)\le H$. Any difference vanishing modulo $p^{\lceil a/2\rceil}$ has resultant with $Q$ divisible by $p^{\lceil a/2\rceil}$ by the integral Bézout identity. Hence it is divisible as a polynomial by $Q$ and vanishes modulo $p^a$. This contradicts (7).

The test at two therefore needs only one new value at the last digit. The strict increase, including in the simpler two-digit form (3), remains open at a fixed linear length.
