# How many translation patterns can repeat a triple sum at one prime?

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. On the first $n$ powers use independent fair binary digits. Write $g$ for minus the natural log of the largest endpoint probability, divided by $n$. A lower bound on $g$ gives the same lower bound on $n^{-1}\log Y_n(x)$, where $Y_n$ counts distinct ordinary subset sums.

Take unordered triples of indices in $[0,n)$, with repetitions allowed. A collision is a pair of different triples with the same sum of powers. Identify two collisions when translating all six indices by the same integer takes one unordered pair to the other. The following conclusions concern the actual sums in the prime field.

* If $g\le10^{-20}$ there are at most $C=2(1+26\cdot18!)$ different translation patterns of collisions. Each pattern has two short groups of exponents. The distances between the starts of the groups in any two patterns are either equal or differ by at least $31/(800\cdot18!)$ times the larger distance. At any one distance there are at most two patterns.
* The residues with two triple representations form at most $C$ disjoint geometric progressions of ratio $x$. For any subset of $t$ of the positions, at most $Ct$ pairs of different unordered triples have equal sums. This applies with the same constants at every prime.
* There are absolute $Q_0$ and $g_0>0$ with the following stronger restriction. Outside the finite list of primitive exponent triples $`\{0,i,D\}`$ with $D\le Q_0$, at most **one translation pattern** occurs if $g\le g_0$. Primitive exponents here are obtained from the lower group of three distinct sites by subtracting the first site and dividing by the gcd of the two positive exponents. Groups with two distinct sites have just one primitive exponent pair. The proof of this last assertion gives existence of the two constants. The first two assertions have the explicit constants above.

Thus two distinct collisions whose lower groups both have sufficiently large primitive degree and whose full patterns differ up to translation certify a positive exponential rate. The case in which all triple sums are distinct survives this test.

## How the two groups determine the shift

If $g\le10^{-20}$, the all-prime lifting theorem supplies one monic irreducible nontorsion unit polynomial $P$ of degree $d$, vanishing at $x$ modulo $p$, with $0<H=\log M(P)\le g+20g^2$. All the relations of coefficient cost at most six from the specified window vanish at a root $\alpha$ of $P$. It also proves that each triple sum is nonzero and has at most two representations. [Explicit largest-atom lift, reflection and multiplicity](when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md)

For each collision take the difference of the two triple polynomials, divide out its lowest monomial and choose its sign so its constant coefficient is positive. Its coefficients then determine the two original triples up to translation and interchange, since they have disjoint supports. The cost-six classification gives the following normalized form:

~~~math
       W=A-T^m A^*,\qquad A^*(T)=T^D A(1/T),\qquad D=\deg A\le35d .
~~~

Here $A$ is $1+sT^i+tT^D$ with $0<i<D$ and $`s,t\in\{-1,1\}`$, or $1+2sT^D$. The two groups have disjoint exponent intervals, with $m>D$. For the signed trinomial form the lower three sites have span at most $35d$. For the binomial form the bottom gap is at most $10d$. In both forms the sign joining the groups is negative because $W(1)=0$ and $A(1)\ne0$. Both $A(\alpha)$ and $`A^*(\alpha)`$ are nonzero, since a trinomial or binomial of cost three cannot vanish at this small-measure unit. [Six-term classification](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation) · [Bound on the widths of the two groups](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md#the-widths-of-the-two-triples)

The absolute logarithmic Weil height of $\alpha$ is $H/d$. Since $`\alpha^m=A(\alpha)/A^*(\alpha)`$, the projective height of this ratio is at most $\log3+D H/d$. Indeed both entries are integral and, at each embedding, their moduli are at most $3\max(1,|\alpha|)^D$. Consequently

~~~math
                       0\lt m\le(\log3+35H)d/H<2d/H .                    \tag{1}
~~~

Compare two normalized patterns $(m,A)$ and $(l,B)$ with $m\ge l$. The polynomial

~~~math
                       A B^*-T^{m-l} B A^*
~~~

vanishes at $\alpha$, has at most 18 terms and degree at most $m-l+70d$. When $m>l$ it is nonzero by its constant coefficient. Dobrowolski's sparse-factor lemma therefore gives

~~~math
 m-l\ge\left(\frac{0.31}{18!\,(e^H-1)}-70\right)d
                 \ge \frac{31d}{400\cdot18!\,H}.                      \tag{2}
~~~

The last inequality uses $e^H-1\le2H$ and $70H\le31/(400\cdot18!)$, which hold for $H\le10^{-20}+20\cdot10^{-40}$. If $m=l$ and the polynomial were nonzero the same argument would contradict (2) with left side zero. Hence at the same shift $`A/A^*=B/B^*`$ identically. Equations (1) and (2) prove the relative separation. Packing the distinct shifts in $(0,2d/H)$ bounds their number by $1+26\cdot18!$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## Which normalized groups can have the same rational function?

For a binomial $1+2sT^D$, the value of $`A/A^*`$ at zero is $1/(2s)$, and its first nonconstant term has degree $D$. These values at zero distinguish both signs and exclude equality with a trinomial ratio. For a trinomial write $A=1+sT^a+tT^{a+b}$ with positive $a,b$. The constant term of $`A/A^*`$ is $t$. Its value as a rational function determines

~~~math
             E=1-t A^*/A=\frac{s(T^a-tT^b)}{1+sT^a+tT^{a+b}}.
~~~

The identically zero case would make $`A=tA^*`$ and $\alpha^m=t$, which is impossible. If $a=b$, the first coefficient in $E$ has magnitude two and gives the sign and exponent. Otherwise its first exponent is $h=\min(a,b)$ and the first coefficient specifies $s$ for each of the two possible orientations. Write $z=T^h$. In the orientation $a=h$, the expression for $E$ is $s(z-tY)/(1+sz+tzY)$ with $Y=T^b$. This is a nonconstant fractional linear function of $Y$ over $\mathbb Q(T)$, hence injective wherever defined. For $b=h$ it is $s(Y-tz)/(1+sY+tzY)$ with $Y=T^a$, again nonconstant. Thus at most two groups occur.

If two distinct trinomials give the same ratio, their primitive degrees are **three and five**. In the first orientation put $b=h+v$. In the second put $a=h+w$. Equality of the leading coefficients in $E$ gives signs $s$ and $-st$, respectively. With $Y=T^v$ and $V=T^w$, cross multiplication reduces to

~~~math
                    t(V-Y)(1+z^2)=sz(1-YV).
~~~

Comparing lowest degrees gives $v\ne w$ and $\min(v,w)=h$. Put $j=\max(v,w)$. With the leading signs matched the equation becomes $(1+z^2)(z-T^j)=z(1-zT^j)$, so $j=3h$. The degree pairs before normalization are $3h,5h$ as claimed. This coefficient computation permits all four sign choices. [Positive-root special case and the plastic example](../2026-12-14/the-only-two-distinct-trinomials-sharing-a-positive-root.md#the-rational-function-determines-the-exponents)

## Counting the residues and the sixth moment

Each full pattern of degree $L$ has exactly $n-L$ placements, with the translation running from zero through $n-L-1$. Its repeated target therefore runs through a geometric progression of that length. The target is nonzero and the order is at least $n$, so this progression has distinct entries. An overlap between two patterns would produce three different representations. With an arbitrary mask of $t$ positions, each pattern has at most $t$ allowed translations because its lowest index belongs to the mask.

For the set $V$ of powers on the mask this gives the Fourier estimate

~~~math
 0\le \frac1p\sum_{f=0}^{p-1}\left|\sum_{v\in V}e^{2\pi i f v/p}\right|^6
         -(6t^3-9t^2+4t)\le72Ct .
~~~

Orthogonality counts ordered pairs of ordered triples of equal sum. The contribution from equal multisets is $36\binom t3+9t(t-1)+t=6t^3-9t^2+4t$. Each pair of unequal multisets contributes at most $2(3!)^2=72$. In particular the leading term of the sixth moment is fixed for growing masks of any shape on every multiplier passing the small-rate hypothesis.

## Only one pattern outside a finite list of exponent ratios

Suppose the last assertion fails. For each integer $j$ there would be a multiplier with $g\le\min(1/j,10^{-20})$ and two different patterns whose lower trinomials both have primitive degree greater than $j$. Use the same lifted factor for the two patterns. Its $H$ tends to zero. The sparse-factor lemma on each original host has at most six terms and gives $(m+D)/d\ge0.31/(6!(e^H-1))$. Hence $m/D\to\infty$ for both patterns because $D\le35d$.

The factorwise asymptotic for separated reciprocal pairs of trinomials gives $mH/d-\log M(A)\to0$, uniformly in the factor, the three exponents and the signs. The Boyd–Lawton limit of $\log M(1+sT^i+tT^D)$ as $D/\gcd(i,D)\to\infty$ is the logarithmic Mahler measure of $1+X+Y$. Indeed removing the exponent gcd preserves measure, the shortest relation between the two remaining coprime exponents tends to infinity, and the two signs preserve Haar measure on the two-torus. Both normalized shifts therefore approach the same number $m(1+X+Y)$ after multiplication by $H/d$. [Proof of the uniform factorwise asymptotic](../../research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md) · [Boyd–Lawton convergence](https://arxiv.org/abs/2203.12259)

The separation (2) forces the two integer shifts to be equal eventually. The rational-function classification at an equal shift forces either the same pattern or primitive degrees three and five. Both contradict the choice of patterns. This proves existence of $Q_0,g_0$ and establishes the stated positive-rate test without a degree hypothesis on the lifted factor.
