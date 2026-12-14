# How many progression steps can support dense signed collisions?

Let the positions be the integer exponents of a geometric list. A support is **signable** if assigning a sign to each of its positions gives a sum of powers equal to zero. Every collision of distinct binary sums contains an inclusion-minimal signable support. For any set of positions $I$, write $D(I)$ for the maximum number one can retain with all binary sums distinct.

Two estimates below concern the additive structure of the *exponent sets*. The first works directly at the original prime. The second uses the common algebraic lift to handle a second progression arbitrarily far from the first, even a single exceptional exponent.

## A direct estimate at the original prime

Let $x$ be a nonzero element of a field and $`I\subseteq\{0,\ldots,a-1\}`$. Assume its multiplicative order is at least $a$, allowing infinite order. There is a subset of at least $395|I|/6912$ positions containing **no** signable support $S$ with

```math
                  |S+S|\le 3|S|-4.                                  \tag{1}
```

Here $S+S$ is an ordinary integer sumset. In particular, if every inclusion-minimal signable support in $I$ satisfies (1), then $D(I)>|I|/18$ for nonempty $I$. The result holds at every eligible prime in the short-list problem.

Write $t=|S|$. Condition (1) entails $t\ge3$. Freiman's theorem puts $S$ in a progression of at most $2t-3$ sites. Subtract its first occupied position and divide by the progression step $h$. The resulting $t$-set contains zero, with its other sites in $[1,2t-4]$. Every signing can be normalized to have constant coefficient one. Its polynomial has degree at most $2t-4$, and $x^h$ must be a root. The eligible steps $1\le h<a$ give distinct powers. Counting shapes, signs, steps and initial positions bounds the number of size-$`t`$ supports by $|I|N_t$ with the following value. [Freiman's theorem, Theorem A](https://arxiv.org/pdf/1505.00419#page=2)

```math
              N_t=(2t-4)2^{t-1}\binom{2t-4}{t-1}.
```

Select sites independently with probability $u=5/72$. Remove one site for each completely selected support counted above. The expected remaining size is at least $u|I|(1-\sum_{t\ge3}N_tu^{t-1})$. To evaluate the series put $z=2u$ and

```math
 B(z)=\sum_{k\ge0}\binom{2k}{k+1}z^k
     =\frac1{\sqrt{1-4z}}-\frac2{1+\sqrt{1-4z}} .
```

The binomial series and the Catalan generating function give the identity. At $z=5/36$ we have $\sqrt{1-4z}=2/3$ and $B'(z)=459/100$. Therefore the sum is $2z^2B'(z)=17/96$. This gives the stated fraction. It also gives disjoint witnesses when $D(I)$ is small. While a remaining set has more than $6912D(I)/395$ positions, it contains a subset larger than $D(I)$ avoiding (1). Take a minimal signable support there and remove it from the remaining set. The resulting pairwise disjoint supports all satisfy $|S+S|\ge3|S|-3$ and cover all but at most $6912D(I)/395$ positions.

At an odd prime with $`\mathop{\mathrm{ord}}(x)>4(a-1)`$ the better fraction **$`6853/91125>3/40`$** holds. Write $`E=\{x^h:1\le h<a\}`$. The sets $E,-E,E^{-1},-E^{-1}$ are disjoint. Indeed an equality involving a minus sign would force a power of $x$ with exponent of absolute value at most $2(a-1)$ to equal $-1$, which the order excludes. The positive and inverse ranges are also disjoint. On the family of normalized signed polynomials, replacing $Z$ by $-Z$ or reversing the coefficients and normalizing the constant term permutes the family. Therefore incidences of their roots with each of the four sets have equal totals, counting distinct roots per polynomial. At most one quarter of the total degree bound contributes to $E$. Use $u=7/81$ in the same deletion proof. Now $\sqrt{1-8u}=5/9$ and $2z^2 B'(z)=584/1125$. The surviving fraction is at least $(7/81)(1-146/1125)=6853/91125$. Every sufficiently large eligible prime has the stated order margin.

## A finite bound on progression steps

For a nontorsion algebraic unit $\alpha$, let $\mathcal H(D,R)$ consist of the positive integers $h$ such that $\alpha^h$ has degree at most $D$ and house at most $R$, where the house is the largest modulus of a conjugate and $R>1$. Then

```math
                    |\mathcal H(D,R)|\le 4D^2\log_2 R.                \tag{2}
```

For two such steps $h,k$ set $g=\gcd(h,k)$. Bézout gives $\alpha^g\in\mathbb Q(\alpha^h,\alpha^k)$, a field of degree at most $D^2$. The house of this nontorsion unit is at least $2^{1/(4D^2)}$ by Dimitrov's theorem applied to its reciprocal polynomial. Raising to a positive power raises the house to that power. Thus every reduced quotient satisfies $h/g\le4D^2\log_2R$. The theorem of Balasubramanian and Soundararajan gives $\max_{h,k\in A} h/\gcd(h,k)\ge |A|$ for any finite set $A$ of positive integers. Applying it to every finite subset proves (2). Merely comparing all steps to one fixed step also gives the square of the bound in (2), which suffices for the limiting argument. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975) · [Graham's gcd inequality, Theorem 1.1](https://matwbn.icm.edu.pl/ksiazki/aa/aa75/aa7511.pdf)

Write $H=\ln M(\alpha)$. If $\alpha^h$ has degree at most $D$, then

```math
                          H\ge\frac{\ln2}{4D}.                       \tag{3}
```

Indeed take $v=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^h)}(\alpha)$ and $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]$. The identity $v^h=(\alpha^h)^e$ implies $v$ is nontorsion and its absolute logarithmic height is $e$ times that of $\alpha$. Consequently $\ln M(v)\le H$. Its degree is at most $D$, so its house gives (3).

## Avoiding all dense rows at once

Suppose a progression with $B$ sites and step $h$ can serve as a witness only if $h\in\mathcal H(D_B,R_B)$. Assume that $D_B$ and $\log_2 R_B$ are bounded by fixed polynomials in $B$. Say a support has a witness at density $q$ if it occupies at least $qB$ of the sites of one such progression, where $0<q\le1$. For every $0<u<q$ there is a subset of any finite $I\subset\mathbb Z$ with size at least

```math
 |I|\left(u-
   \sum_{B:\,4H D_B\ge\ln 2}
       4 B D_B^2\log_2 R_B\,e^{-2(q-u)^2B}\right)                 \tag{4}
```

containing no support with such a witness. In particular as $H\to0$ this lower bound is $(u-o(1))|I|$, uniformly in $I$. Letting $u$ approach $q$ proves a lower limiting fraction of at least $q$ for avoiding the specified supports.

Select sites of $I$ with independent probability $u$. For each length $B$, candidate step $h$, and start in $I$, consider the next $B$ positions in that progression, counting missing sites as unselected. Hoeffding's bound gives probability at most $\exp(-2(q-u)^2B)$ of selecting at least $qB$ of them. On this event delete every selected site in that interval. A dense witness in the remaining mask would already have been dense at the sampling stage. Starting at its first occupied site only shifts its window to the right and still includes all of its occupied sites. There are at most $|I|$ starts per step and the cost is at most $B$ per event. Equations (2) and (3) give (4). The summands are bounded by a summable polynomial times an exponential. Each fixed length is eventually excluded by (3), proving the limit.

## One row, two rows and an exceptional site

A signable support inside a progression of $B$ sites and step $h$ gives a signed polynomial at $\alpha^h$ of degree less than $B$. Its monic associate after stripping initial zeros has all roots of modulus at most two by the geometric series. This permits $D_B=B$, $R_B=2$. Thus if such a support occupies at least $qB$ of the progression, (4) applies. In particular for (1) one can use $q=1/2$.

For two rows suppose $\alpha^{-1}$ is conjugate to $\alpha$. Split the signed terms into two nonempty rows of common step $h$, both of length at most $B$, with arbitrary starting positions. After translation their equation is

```math
 A(\alpha^h)+\alpha^m C(\alpha^h)=0,\qquad
 T(Z)=A(Z)A(Z^{-1})-C(Z)C(Z^{-1}).
```

Conjugating and multiplying gives $T(\alpha^h)=0$. If the numbers of occupied sites in the two rows differ, the constant coefficient of $T$ is their nonzero difference. More generally any nonzero $T$ works. Clearing the Laurent monomial gives degree at most $2(B-1)$. Its Mahler measure is at most $2B$ by the circle inequality $|T|\le |A|^2+|C|^2$, Jensen's inequality, and Parseval. Its integer factor defining $\alpha^h$ therefore has house at most $2B$. Equation (4) applies with $D_B=2B$, $R_B=2B$ whenever either row contains at least $qB$ sites of the support. This includes a support with all but one site in a row of density $q$ and its remaining site anywhere, provided the row has at least two terms. [Two-row autocorrelation identity](../2026-12-12/primitive-newton-polygons-and-two-arithmetic-progressions-in-a-signed-return.md#two-rows-in-a-signed-return)

For example, suppose **every inclusion-minimal signable support** of the original short list has a single row of density at least $1/2$, or two rows as above with nonzero $T$ and at least half of a common length $B$ occupied on one row. In the single-row case the whole support must lie in that row. Then at least **one position per 255** can be retained with distinct binary sums. This permits arbitrary steps, row displacements, sizes, and mixtures of the stated cases.

Indeed a collision on the short list lifts to a nontorsion unit preserving all its signed equalities. If $H\ge(\ln2)/64$, the all-width bound $D(I)/a\ge 2/(5\lceil\ln(3)/H\rceil)$ for the full prefix $I$ of size $a$ is at least $1/255$, since $3^{64}<2^{102}$. If $H$ is smaller, Smyth's theorem ensures reciprocity. One can use $D_B=2(B-1)$ in both row cases for $B\ge2$, so (3) forces $B\ge10$. Take $u=1/160$, $q=1/2$. The elementary binomial moment bound at multiplier $(1-u)/u$ gives a bad-window probability of at most $(2\sqrt{u(1-u)})^B<(4/25)^B$. The expected fraction deleted is at most the sum of $8B^4(4/25)^B$ over $B\ge10$, using $\log_2(2B)\le B/2$. Consecutive terms have ratio at most $(11/10)^4(4/25)<1/4$. The sum is less than $(4/3)\cdot 80000(4/25)^{10}<1/800$. The surviving fraction exceeds $1/200$ in this branch. The same proof using (4) gives lower limiting fraction at least $1/2$ for avoiding these supports along any sequence with $H\to0$. [Short-list lift](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [All-width selection bound](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

The numerical row bounds apply to arbitrary row displacements. Equal signed autocorrelations can escape the two-row test. A separate counting theorem handles every fixed bound on additive doubling, including two full rows of equal length, and gives a complementary estimate for polynomial samples. A uniform bound on the remaining minimal supports is open. [Counting all bounded-doubling returns](avoiding-all-minimal-returns-of-bounded-additive-doubling.md)
