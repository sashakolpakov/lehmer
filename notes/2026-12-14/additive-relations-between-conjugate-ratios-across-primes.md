# Additive relations between conjugate ratios across primes

Let $B$ be monic and irreducible over the rationals, of degree $n$, with algebraic unit roots. Write $H=\ln M(B)$, let $R$ be the set of distinct ratios of two roots, and put $m=|R|$. For each rational prime $\ell$, let $R_\ell$ be the set of distinct reductions of these ratios in the algebraic closure of the residue field. Count ordered quadruples in $R_\ell^4$ satisfying

```math
 a+b=c+d\ne0,\qquad \{a,b\}\ne\{c,d\}
```

as $A_\ell$. The pairs here are unordered multisets, so repeated entries are allowed. Write $h_0=\tfrac12\ln((1+\sqrt5)/2)$. For any finite set $S$ of primes,

```math
 H\ \ge\ \frac n8\min\left\{h_0,\ \frac1{m^4}\sum_{\ell\in S}A_\ell\ln\ell-\ln2\right\}.                 \tag{1}
```

In particular an excess of $c/n$ over $\ln2$ in the normalized sum gives $H\ge\min(nh_0,c)/8$. The sum can combine prime contributions each individually below the threshold. The count uses distinct residue values even when the prime divides the discriminant of the ratio polynomial. In the signed subset-sum application take the normalized conjugate polynomial $B$ with the same $H$ as the original factor. A fixed positive lower bound for $H$ gives a fixed positive fraction of positions at every marked width. [Normalization and extraction](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md)

## Inverting an additive relation

Over every field, when $s=a+b=c+d$ and all entries are nonzero,

```math
 a^{-1}+b^{-1}-c^{-1}-d^{-1}=\frac{s(cd-ab)}{abcd}=
 \frac{s(a-c)(a-d)}{abcd}.
```

Its nonvanishing is exactly the test defining $A_\ell$, including characteristic two. In characteristic zero, Beukers and Zagier show that if nonzero algebraic numbers sum to an integer and their inverses have a different sum, the sum of their absolute logarithmic Weil heights is at least $h_0$. Apply this to $a,b,-c,-d$. Each root of $B$ has height $H/n$, and every ratio has height at most $2H/n$. A characteristic-zero relation passing the test gives $H\ge nh_0/8$. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

Suppose henceforth that $H<nh_0/8$. For a fixed counted residue quadruple and any choices of lifts $u_i\in R$, the algebraic integer $\Delta=u_1+u_2-u_3-u_4$ is nonzero. Its signed inverse sum already has nonzero reduction. Thus vanishing of $\Delta$ would contradict the height inequality. Form the rational integer

```math
 I=\prod_{(u_1,u_2,u_3,u_4)\in R^4,\ \Delta\ne0}\Delta.
```

Galois invariance gives rationality and integrality follows from the unit hypothesis. The definition excludes every exact zero, including those arising from two pairs of opposite signs.

## A full valuation at primes with repeated roots

Fix an extension of the $\ell$-adic valuation normalized by $v(\ell)=1$. For each residue value $a$ write $[a]$ for its Teichmüller lift in the maximal unramified extension. Write $w(u)=\min(1,v(u-[a]))$ for each $u$ above $a$, with $v(0)=+\infty$. Then

```math
 \sum_{u\mapsto a} w(u)\ge1.
```

Indeed $D(Y)=\prod_{u\in R}(Y-u)$ is monic and integral. Its value at $[a]$ reduces to zero, so it has valuation at least one in the unramified field. All factors corresponding to other residue classes are units. Truncating the summands at one preserves a total of at least one.

For each counted quadruple $[a]+[b]-[c]-[d]$ also has valuation at least one in the unramified field. Every lift satisfies $v(\Delta)\ge\min_i w(u_i)\ge\prod_i w(u_i)$. Summing over independent choices in its four fibers gives at least one. This permits repeated residue entries with independent choices of lifts. Distinct ordered residue quadruples account for disjoint sets of factors. Hence $v_\ell(I)\ge A_\ell$, including at ramified primes.

## The archimedean bound

At each complex embedding choose four entries independently and uniformly in $R$. For a single entry $u$ put $V=1/\max(1,|u|)$ and $U=uV$. For $Y=\Delta\prod_i V_i$ independence gives

```math
 \mathbb E|Y|^2=4\mathbb E|U|^2(\mathbb EV^2)^3-
       4|\mathbb E(UV)|^2(\mathbb EV^2)^2\le4.
```

The negative term is the sum of all off-diagonal terms for signs $(1,1,-1,-1)$. Let $\rho$ be the proportion of tuples with $\Delta\ne0$. Jensen's inequality on these tuples bounds $m^{-4}\sum_{\Delta\ne0}\ln|Y|$ by $(\rho/2)\ln(4/\rho)\le\ln2$, interpreting the expression as zero when $\rho=0$. The function increases on $[0,1]$. Undoing the four factors $V_i$, and averaging over the embeddings, contributes at most $4m^{-1}\sum_{u\in R}h(u)\le8H/n$. Thus $\ln|I|\le m^4(\ln2+8H/n)$. The finite valuation lower bound proves (1).

## How much incidence is possible in increasing degree

For every sequence with $n\to\infty$ and $H/n\to0$ there is a sharper asymptotic ceiling, uniform over the sets of auxiliary primes. In particular it applies to the full class of normalized signed factors, which has $H\ll\ln(2n)$. One has

```math
 \limsup_{n\to\infty}\ \frac1{m^4}\sum_{\ell}A_\ell\ln\ell
       \ \le\ m(1+x+y+z)=\frac{7\zeta(3)}{2\pi^2}=0.42627839\ldots,
```

where $m(1+x+y+z)$ denotes the logarithmic Mahler measure of the displayed three-variable polynomial. Each sum has finite support once $8H/n<h_0$, by the divisibility of $I$. The archimedean limit concerns an upper bound. Divisibility alone does not give an equality between the sum and $\ln|I|$. [Smyth's evaluation, Corollary 2](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.382.pdf)

To prove the ceiling, the uniform distribution on $R$ converges weakly to Haar probability on the unit circle. Indeed $m\ge n$ by fixing the denominator, and every ratio has height at most $2H/n$. Decompose $R$ into full Galois orbits. Given any weak neighborhood of Haar probability defined by finitely many bounded continuous test functions, there are $\delta>0$ and a finite set of orbits such that every orbit of height at most $\delta$ outside this set satisfies the tests. Otherwise a sequence of distinct violating orbits with heights tending to zero contradicts Bilu's one-dimensional theorem. The exceptional finite set contributes a vanishing fraction as $m\to\infty$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Four independent samples therefore converge in distribution to four independent circle points. Fix $K>0$. The function $\max(\ln |Y|,-K)$ for the normalized four-term sum in the preceding section is continuous and bounded, with value $-K$ at its zeros. At most $m^3$ out of $m^4$ tuples have zero sum since the first three entries determine the fourth. Thus the normalized sum of $\ln |Y|$ over nonzeros is at most the expectation of the truncated function plus $K/m$. Take the limit superior and then let $K\to\infty$. On the unit circle all $V_i=1$. Rotation invariance and sign changes identify the limiting integral with $m(1+x+y+z)$. The scaling cost $8H/n$ tends to zero. This also shows that exceeding the explicit finite threshold $\ln2$ in (1) can occur only in bounded normalized degree in the signed class. To distinguish bounded positive $H$ from $H\to0$ directly at this asymptotic ceiling would require estimates on a finer scale.

There is a finite-field lower bound that uses only root counts in subfields. For any power $q$ of $\ell$, let $r=|R_\ell\cap\mathbb F_q|$. The number of ordered equal sums among these $r$ values is at least $r^4/q$ by Cauchy–Schwarz. At most $2r^2-r$ are pair permutations and at most $r^2$ have zero sum. Therefore

```math
 A_\ell\ \ge\ \max_{q\text{ a power of }\ell}\max(0,\ r^4/q-3r^2+r).
```

This supplies a lower bound in (1) without enumerating quadruples in a splitting field. A field containing a positive fraction of all $m$ ratios and having size well below $m^2$ is particularly relevant.

## One relation at the input prime

A single relation passing the test over $R_p$ gives the same height threshold whenever $\ln p>n^8(\ln4+8H/n)$. The field generated by the at most eight roots appearing in any lift has degree at most $n^8$. For a nonzero $\Delta$, its integer norm is divisible by $p$, while its log absolute norm is at most $n^8(\ln4+8H/n)$ by the triangle inequality and the height bound for the four ratios. Thus the relation lifts and its inverse sum stays nonzero.

At width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor\ge64$, a signed collision gives $n<a$ and $H\le(\ln a)/2$. Here $a^8(\ln4+4\ln a)<(2^a-1)\ln2<\ln p$. The first inequality holds at 64 and the left side grows by a factor at most $(1+1/a)^9<2$ at each step. The single-relation threshold therefore holds at every such original prime. A signed factor with this relation has bounded normalized degree since $H\ll\ln(2n)$, leaving finitely many possible normalized factors. [Signed-factor height and finiteness](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md#the-degree-relevant-to-a-signed-relation)

For sufficiently large normalized degree, opposite ratios cannot occur at the input prime either. Indeed a modular $u+v=0$ lifts by the same norm argument with four roots and two summands. A native $u=-v$ expresses a product of at most four inverse-pair representatives as $-1$. Its exponent vector cannot be zero, so this would be a multiplicative dependence modulo torsion on at most four representatives. Such dependence has bounded normalized degree in the reciprocal signed setting. Consequently in every sufficiently high normalized degree the ratio set at the original prime has additive energy exactly $2|R_p|^2-|R_p|$. This counts ordered pairs and their reversals, with each double entry counted once. [Bound for a fixed number of inverse pairs](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md#a-single-extra-equality-forces-bounded-degree) · [Earlier additive Sidon tests for scalar candidates](../../research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

For Salem polynomials the Sidon assertion holds for every degree $n\ge18$, and in characteristic zero it has a short proof. A proposed four-ratio relation uses at most eight inverse-pair labels. An unused label can be sent by a field embedding to the real pair. At that embedding all four ratios lie on the unit circle. Inversion is then complex conjugation, so an equal sum has equal reciprocal sum. The displayed four-term identity rules out every nonzero sum with different pairs. Opposite ratios cannot occur either. In a product of representatives equal to $-1$, send each label in turn to the real pair and take absolute values. All other representatives have modulus one, forcing the chosen exponent to be zero. This is incompatible with the value $-1$. At the original prime of width at least 64 the same norm lift transfers the characteristic-zero statement. The proof also works for relations among arbitrary monomials when the combined support omits an inverse-pair label and the norm bound allows transfer.

## Signed equations of higher arity and roots of unity

Take a finite Galois-stable set $T$ of distinct algebraic units of height at most $LH/n$, of size $m'$. For example take products of conjugates with total absolute exponent at most $L$, with coefficients any roots of unity of orders dividing a chosen integer. Torsion phases have zero height. For signs $`\epsilon_i\in\{-1,1\}`$ with $k\ge3$ and $(\sum_i\epsilon_i)^2\le k$, count ordered tuples in the distinct residue values of $T$ by

```math
 A_{\ell,k}=\#\left\{(a_i):\ \sum_i\epsilon_i a_i=0,
                         \quad\sum_i\epsilon_i/a_i\ne0\right\}.
```

The proof above gives

```math
 H\ge\frac n{kL}\min\left\{h_0,\ (m')^{-k}\sum_{\ell\in S}A_{\ell,k}\ln\ell-\tfrac12\ln k\right\},\qquad L>0.
```

In the second moment the off-diagonal coefficient is $(\sum_i\epsilon_i)^2-k\le0$. Jensen gives $(\rho/2)\ln(k/\rho)\le(\ln k)/2$ for $k\ge3$. The same valuation argument uses $k$ independent fibers. The height penalty depends on the total exponents, independent of the orders of the phases. Enlarging $T$ changes the count and its normalization.

There is a precise obstruction to extracting the required lower bound by a purely local counting argument. If all values of $T$ at a prime lie in a norm-one group $`\{u:u^{q+1}=1\}`$ with $q$ a power of that prime, inversion on this group is the $`q`$th-power Frobenius. Every signed zero sum then automatically has zero inverse sum, so $A_{\ell,k}=0$ for every sign pattern. A general positive fraction for reciprocal signed factors whose original ratios have the Sidon property remains open.
