# Retaining positions by the gcds between gaps of a signed relation

For an ordered support $e_0<\cdots<e_m$ put $g_i=e_i-e_{i-1}$ for $1\le i\le m$. Compare two gaps by the height of their reduced ratio,
```math
              w(i,j)=\frac{\max(g_i,g_j)}{\gcd(g_i,g_j)}.
```
Fix $C\ge0$ and a nontorsion algebraic number $\alpha\ne0$. From any finite weighted set of integer positions one can retain a fixed positive fraction of its weight and avoid **every** primitive signed return at $\alpha$ whose gaps satisfy
```math
                        \prod_{i=1}^{m-1}w(i,i+1)\le e^{Cm}.                 \tag{1}
```
A return means a signed sum of powers $\alpha^{e_i}$ equal to zero. Primitivity means that no proper nonempty subsum with the inherited signs vanishes. The fraction is at least $1/(72e^{4C})$. If every adjacent ratio belongs to $`\{1/2,1,2\}`$, at least **one thirty-second** of the weight can be kept while avoiding all such returns. The common gcd of the gaps can be arbitrary.

If every inclusion-minimal signable support meets the condition, the retained positions have distinct binary subset sums. These statements apply on every eligible original prime prefix with its signed lift, regardless of the gcd of the spacings in the full list. For a single signed return on an affine real geometric progression of integer exponents, the later theorem gives a fraction exceeding $1/86$ on the entire prefix, with no restriction on other returns. A positive fraction for all gcd-one inputs remains open. [Original-prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Comparing gaps in any order

More generally, on $1,\ldots,m$ prescribe a family of at most $L^m$ allowed trees for a constant $L\ge1$. The tree can be chosen separately for each return. Replace the product in (1) by the product of $w(i,j)$ over its edges. The asserted fraction becomes $1/(72Le^{4C})$. Two choices illustrate how the gaps may be paired.

* Fix $k$. Allow every tree whose edges fit on $k$ pages with the vertices in their original order and no two edges crossing on a single page. One may take $L=16^k$. Indeed a noncrossing graph on a convex $m$-gon extends to a triangulation on those vertices. There are at most $4^m$ triangulations, each with at most $2m$ available edges. The same bound holds for $m\le2$ by inspection.
* Allow any rooted tree with root 1 and at most $H_0$ nats of empirical entropy among the nonzero offsets $p(i)-i$ of its parent pointers. One may take $L=8e^{H_0}$. There are at most $2^{3m}$ possible histograms of $m-1$ offsets on the $2m-2$ possible values, by stars and bars. For a fixed histogram the number of assignments is at most its multinomial coefficient, bounded by $e^{(m-1)H_0}$ by the multinomial theorem. This permits unboundedly many mutually crossing edges. On $2k$ vertices attach vertices $2,\ldots,k$ to their predecessors and vertices $k+1,\ldots,2k$ to the vertices $k$ places earlier. The latter $k$ edges cross each other, and just two offsets occur.

Orient the tree away from vertex 1. On each directed edge $e$ record the reduced fraction $N_e/D_e=g_{\rm child}/g_{\rm parent}$. The number of label assignments with product of heights at most $e^{Cm}$ is at most $3^m e^{3Cm}$. Indeed
```math
    \sum_{N,D\ge1}\max(N,D)^{-3}
      =\sum_{k\ge1}(2k-1)k^{-3}<3 .
```
For the last inequality use $\sum_{k\ge2}k^{-2}<\int_1^\infty x^{-2}dx=1$. The joint sum of the products of the inverse cubes bounds the number of assignments as claimed.

A tree with its labels fixes all the gaps up to one scale. Give gap 1 the provisional value $\prod_e D_e$. At vertex $v$ the resulting integer gap is the product of $N_e$ on the path to $v$ and $D_e$ on all other edges. It is at most $\prod_e\max(N_e,D_e)\le e^{Cm}$. Divide these integers by their common gcd. The resulting primitive gaps have total span $D\le m e^{Cm}$, and every integral realization is a positive integer multiple of them. This follows by Bézout's identity applied to the primitive gaps.

At a fixed signing the normalized positions define a nonzero degree-$`D`$ polynomial $F$. A scale $s$ giving a return requires $F(\alpha^s)=0$. The powers $\alpha^s$ are distinct, so at most $D$ scales work. There are $2^m$ signings up to global sign. Combining the counts and $m\le2^m$, there are at most $B^m$ returning shapes with $m+1$ sites up to translation, for $B=12Le^{4C}$. This count actually includes nonprimitive signings.

Select each site independently with probability $u=1/(3B)$, then delete one least-weight site in each fully selected forbidden translate. For each fixed shape the sum of the least site weights of its translates is at most the original total weight $W$, by charging the minimum to the leftmost site. Expected remaining weight is at least
```math
              W\left(u-\sum_{m\ge1}B^m u^{m+1}\right)=W/(6B).
```
A two-site signed return would make $\alpha$ a root of unity, so one may start the actual count at $m=2$. For the consecutive ratios $1/2,1,2$ there are at most $3^{m-1}$ strings, at most $2^m$ signings and at most $m2^{m-1}$ scales per signing. With $u=1/24$ the expected fraction is therefore at least
```math
       u-2u^2\bigl((1-12u)^{-2}-1\bigr)=1/32 .
```

## Paying once for each distinct ratio at a real embedding

If $\alpha$ has a real conjugate, the product of the heights of the **distinct** oriented edge ratios can replace (1), provided the empirical entropy of the ratio labels is at most a fixed $H_1$. This allows repeated large ratios at any frequency. Neither the normalized span nor the product of the heights over all occurrences needs to be at most exponential in $m$.

Order the distinct ratios by their first appearance, reading the nonroot vertices by index. For any number $s\le m$ of labels, the same inverse-cube count gives at most $3^m e^{3Cm}$ dictionaries with product of distinct heights at most $e^{Cm}$. Summing over $s$ costs at most $2^m$. For a fixed dictionary there are at most $2^{2m}$ histograms by stars and bars and at most $e^{mH_1}$ assignments for each one. Thus at most $(24Le^{3C+H_1})^m$ normalized gap patterns occur.

Let $b$ be a real conjugate. At fixed signing, each scale yields the positive root $|b|^s$ of $F(X)$ or $F(-X)$. They are distinct since $|b|\ne1$. Each polynomial has at most $m$ positive roots by Descartes' rule, irrespective of the size of its exponents. Hence at most $2m$ scales work. With signings included, $2m2^m\le4^m$ for $m\ge1$. The same selection gives a retained fraction at least $1/(576Le^{3C+H_1})$. For example a single ratio $2^m$ repeated at all $m-1$ edges has dictionary height $2^m$ and normalized span greater than $2^{m(m-1)}$ for $m\ge2$.

## Reciprocal conjugates at one geometric support

Suppose **one** signed zero word has integer positions in an affine image of a geometric progression with real positive ratio different from one. Then every nontorsion irreducible marked factor has
```math
                         \ln M>1/36 .
```
Consequently more than $a/86$ positions have distinct binary sums on the whole original prefix of length $a$. There is no restriction on the number of conjugates outside the unit circle. For a reciprocal mark the signed word is impossible whenever its normalized ratio is at least two. At a reciprocal mark with a real conjugate it is already impossible for normalized ratio at least $12/7$.

A nonreciprocal irreducible factor satisfies the stronger classical bound of Smyth. Assume then that $\alpha$ is a nontorsion reciprocal unit. One or two sites cannot give a return. For three, a monic signing $X^n+cX^v+b$ minus $b$ times its reversal equals $c(X^v-bX^{n-v})$. Common nonzero roots are torsion, including the case of an identically vanishing difference, when $b=1$, $n=2v$ and the original polynomial is cyclotomic in $X^v$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For at least four sites the four-point rationality lemma gives a normalized ratio $r=s/t>1$ in lowest terms. Translate the first geometric index to zero and divide all index differences by their gcd, absorbing this divisor into the ratio. Reflect the integer positions when necessary, which preserves a zero at a reciprocal mark. With $J$ the last geometric index, after translation the positions are the same positive integer multiple $g$ of
```math
                v_j=(s^j t^{J-j}-t^J)/(s-t).
```
Indeed the gcd of the differences of $s^jt^{J-j}$ from $t^J$ divides $s^J-t^J$, so is coprime to $st$. Modulo this gcd $(s/t)^j=1$ for every occupied $j$, hence $s/t=1$ since their gcd is one. The common gcd is exactly $s-t$. Bézout gives integrality of $g$. Write $\beta=\alpha^g$, $d_\beta=\deg\beta$. [Four-point rationality and the primitive integer realization](geometric-exponents-at-reciprocal-units-with-at-most-two-expanding-conjugates.md#four-integer-sites-force-a-rational-power-of-the-ratio)

For each occupied $j>0$, reduction modulo $s$ gives $v_j\equiv t^{J-1}\pmod s$, a unit. Call its least positive residue $c$. Thus the signed polynomial at $\beta$ has the form $\epsilon_0+X^c G(X^s)$. Its value at $\beta^{-1}$ is zero too. Multiplying the two root identities gives
```math
                   G(\beta^s)G(\beta^{-s})=1 .
```
The Laurent polynomial $G(Y)G(1/Y)-1$ is nonzero. Its two extreme coefficients are products of nonzero end coefficients at different sites. If $k$ denotes the least positive occupied index, its span is $2(v_J-v_k)/s$. Also $\beta^c=-\epsilon_0/G(\beta^s)$ and $\gcd(c,s)=1$, so $\mathbb Q(\beta)=\mathbb Q(\beta^s)$. Clearing the Laurent denominator yields
```math
                      d_\beta\le 2(v_J-v_k)/s .                         \tag{2}
```

Let $R>1$ be the house of $\beta$, $h=\ln R$, and $Re^{i\theta}$ a conjugate realizing it. Complex conjugation and reciprocity give another conjugate $R^{-1}e^{i\theta}$ with exactly the same argument. In both zero sums replace the positions $v_j$ by $u_j=s^jt^{J-j}/(s-t)$, which adds the same real constant to every exponent. For this multiplication use the logarithms $h+i\theta$ and $-h+i\theta$. Subtract the new zero sums. With $w=hu_J>0$ and $y_j=u_j/u_J=r^{j-J}$ this gives
```math
       \sum_j\epsilon_j e^{i\theta u_j}\sinh(wy_j)=0,\qquad
       \sinh w\le\sum_{l\ge1}\sinh(wr^{-l})
          \le\frac1{\ln r}\int_0^w\frac{\sinh v}{v}\,dv .           \tag{3}
```
The final bound integrates the decreasing function $x\mapsto\sinh(wr^{-x})$ from zero to infinity. For $r\ge2$ there is already a contradiction by convexity: the sum of the finitely many lower $y_j$ is less than one, and $\sinh(wy)\le y\sinh w$ for $0\le y\le1$.

For all $w>0$ the integral in (3) is at most $3\sinh(w)/(2w)$. For $w\ge3$ the difference of this upper bound and the integral is increasing, since its derivative has numerator $3w\cosh w-(2w+3)\sinh w\ge0$ over $2w^2$. On $0<w\le3$ the power series of the integral is bounded by $\sinh(w)/5+4w/5+w^3/45$, keeping the first two terms exactly and bounding the remaining divisors below by five. Use the lower Taylor polynomial of $\sinh(w)$ through degree nine in $(3/2-w/5)\sinh(w)$. Dividing by $w$ gives the polynomial certified positive on $[0,3]$ below. An elementary bound with constant two follows without the finite check: below two the integral is at most $\sinh w$, and above two the derivative of $2\sinh(w)/w$ dominates the integrand.

Now (2) and (3) give
```math
     d_\beta\ln R <2w/s\le 3/(s\ln(s/t))\le3/(s-t) .
```
The last inequality uses $\ln(s/t)\ge1-t/s$. If $R_\alpha$ is the original house, $R=R_\alpha^g$ and $\deg\alpha\le g d_\beta$, so $(\deg\alpha)\ln R_\alpha<3/(s-t)$. The inequality $(6+10(\deg\alpha)\ln R_\alpha)\ln M(\alpha)\ge1$ proves the claimed bound. The all-signature extraction theorem gives at least $0.67a/\lceil18\ln23\rceil=0.67a/57>a/86$ distinct-sum sites. [House and measure inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Original-width selection](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## An exclusion at a real conjugate

Take a positive real conjugate larger than one, using inversion or a change of sign at odd integer exponents if necessary. Equation (3) holds with all phases equal to one, as does the corresponding equation with $\cosh$. Give the top coefficient positive sign. For $r>\sqrt2$ the sum of $\epsilon_j(\cosh(w y_j)-1)$ is strictly positive. Indeed the absolute lower terms are at most $(\cosh w-1)\sum_{l\ge1}r^{-2l}<\cosh w-1$ by the power series. Thus the integer $S=\sum_j\epsilon_j$ is nonzero. Let
```math
             f(y)=1-\frac{\cosh(w(y-1/2))}{\cosh(w/2)} .
```
The two equations imply $S=\sum_j\epsilon_j f(y_j)$. The function is zero at zero and one. It satisfies $0\le f(y)\le w\tanh(w/2)y(1-y)$ between them. To see the upper bound, put $u=w/2$ and use
```math
      f(y)=2\sinh(uy)\sinh(u(1-y))/\cosh u .
```
The function $`\sinh(ut)/(ut)=\int_0^1\cosh(uts)\,ds`$ is log-convex on $[0,1]$ because it is the integral of $e^{uts}$ over $s\in[-1,1]$ with uniform probability measure, so Hölder's inequality applies. The product of its values at $y,1-y$ is log-convex and attains its maximum at an endpoint. Consequently
```math
              1\le w\tanh(w/2)\frac{r}{r^2-1} .                        \tag{4}
```
Expansion of the first inequality in (3) in odd powers gives, for $r\ge12/7$,
```math
          \frac1{r-1}-1 \ge
          \sum_{n=3,5,7}\left(1-\frac1{r^n-1}\right)
                       \frac{w^{n-1}}{n!} .
```
The omitted terms are nonnegative. At $r=12/7$ the right side evaluated at $w=33/20$ exceeds the left side, and increasing $r$ strengthens the inequality required of $w$. Thus $w<33/20$. The exact Taylor bound below gives $e^{33/20}<21/4$ and hence $\tanh(w/2)<17/25$. But $(33/20)(17/25)<95/84=((12/7)^2-1)/(12/7)$, contradicting (4). This proves the real-conjugate exclusion.

~~~gp
P=(3/2-x/5)*(1+x^2/6+x^4/120+x^6/5040+x^8/362880)-4*x/5-x^3/45;
if(polsturm(P,[0,3])||subst(P,x,0)<=0,error("hyperbolic integral"));
r=12/7; w=33/20; J=[3,5,7];
if(sum(i=1,#J,(1-1/(r^J[i]-1))*w^(J[i]-1)/J[i]!)<=1/(r-1)-1,error("odd powers"));
if(sum(i=0,7,w^i/i!)+(w^8/8!)/(1-w/9)>=21/4||w*17/25>=95/84,error("real pair"));
~~~

## A rational test on a single support of any shape

Let $V$ be the integer positions of a signed return after translation and division by the gcd of all spacings. Assume at least three sites. For $j\in V$ write $N_j$ for the span of $`V\setminus\{j\}`$ and $s_j$ for the gcd of all its spacings. Compute
```math
             D=\min\bigl(\mathop{\rm span}(V),\ \min_{j\in V}2N_j/s_j\bigr).
```
At every reciprocal marked factor $D$ bounds the degree of the normalized mark $\beta$. Indeed after translating the exceptional site $j$ to zero, the other sites form one residue class $c$ prime to $s_j$ by the normalization of $V$. The proof of (2) with a Laurent polynomial $G$ gives the bound $2N_j/s_j$, including $s_j=1$. The span of the original signing is another degree bound.

Choose an integer center $z$, put $a_i=|i-z|$ for $i\in V$, and let $a_k$ be the unique largest distance. For a positive rational $C$ put $B=1+C/D$. The following test uses only integer positions and rational arithmetic:
```math
                 \sum_{i\ne k}(B^{a_i}-B^{-a_i})
                      < B^{a_k}-B^{-a_k}.                            \tag{5}
```
Whenever it passes, the original reciprocal mark $\alpha$ satisfies $\ln M(\alpha)>1/(6+10C)$, regardless of the number of signed terms. In fact subtract the two conjugate equations at the same argument after translating by $-z$. Their absolute values require $\sinh(h a_k)\le\sum_{i\ne k}\sinh(h a_i)$ at $`h=\ln\mathop{\mathrm{house}}(\beta)`$. For $0<A<B_0$ the ratio $\sinh(hA)/\sinh(hB_0)$ decreases in $h>0$, since $t\coth t$ increases there. A zero distance contributes zero. Thus (5) forces $h<\ln B$. As before $(\deg\alpha)\ln R_\alpha\le D h<C$. The same subtraction excludes every reciprocal mark outright if $a_k\ge\sum_{i\ne k} a_i$, by strict convexity for the smaller positive distances. If exactly one of those distances is positive, it is strictly less than $a_k$ by hypothesis.

## Primitive examples with exponentially varying gaps

For $m\ge2$ the exponents $0,1,3,\ldots,2^m-1$ have successive gaps $1,2,4,\ldots,2^{m-1}$. The signed word with positive largest coefficient and every other coefficient negative has a positive root $b_m\in(1,2)$. Its values at one and two have opposite signs by the largest-term comparison at two. This return is primitive because removing a smaller term makes its positive side strictly larger, and omitting the largest term gives a sum of negative numbers. The same argument works with successive gaps $1,2^m,(2^m)^2,\ldots,(2^m)^{m-1}$, giving actual returns in the distinct-ratio case of superexponential normalized span. Each mark is a nontorsion algebraic unit since its signed polynomial is monic with unit constant term.

There is also a reciprocal example of degree 126. Put $I=(0,1,3,7,15,31)$ and assign signs $+,-,-,-,-,-$ to those positions and their reflections about 63. Put a positive term at 63. The resulting signed polynomial is irreducible, has one positive zero in $(1,2)$ and has 11 expanding conjugates. No proper subset of its support is signable, since any signing vanishing there would give a polynomial of degree at most 126 divisible by the full irreducible polynomial. Both ascending and descending runs of powers of two occur among its gaps.

~~~gp
S=[0,1,3,7,15,31]; F=x^63+sum(i=1,#S,if(i==1,1,-1)*(x^S[i]+x^(126-S[i])));
V=[2,y]; for(n=2,63,V=concat(V,y*V[#V]-V[#V-1]));
T=1+sum(i=1,#S,if(i==1,1,-1)*V[64-S[i]]);
if(!polisirreducible(F)||F!=x^63*subst(T,y,x+1/x)||polsturm(F,[1,2])!=1,error("reciprocal word"));
if(polsturm(T,[-2,2])!=52||polsturm(T,[2,+oo])!=1||polsturm(T,[-oo,-2]),error("trace roots"));
u=1/24; if(u-2*u^2*((1-12*u)^(-2)-1)!=1/32,error("retained weight"));
~~~

The 52 trace roots inside $(-2,2)$ give 104 circle conjugates, and each of the other eleven trace roots gives one exterior conjugate. For each fixed example, infinitely many eligible primes realize the signed word on the prescribed prefix. Completely splitting primes have positive density. Among primes up to $X$ the ones giving order at most $\lceil\log_2 X\rceil$ divide the product of the nonzero norms of $b^j-1$ over integers $1\le j\le\lceil\log_2 X\rceil$. The logarithm of this product is $O_b((\ln X)^2)$, so these exclude only $O_b((\ln X)^2)$ primes. The original width eventually contains the support, and the signed equalities then lift at that width. [Prime realization](../2026-12-13/the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)
