# The first extra binary equality modulo an integer

Let $f\in\mathbb Z[T]$ be monic and irreducible of degree $d$ with constant coefficient $\pm1$, and suppose its roots are not roots of unity. Write $R=\mathbb Z[T]/(f)$ and $\alpha=T\bmod f$. Each subset of $[0,m)$ gives an integer vector of length $d$ by taking the coefficients of the remainder of $\sum_{i\in I}T^i$ modulo $f$. Let $r_f(q)$ be the first width $m$ at which two different such vectors become equal after coordinatewise reduction modulo $q$, for any integer $q\ge2$. Equivalently, there is one polynomial $G$ of degree below $m$ with coefficients in $`\{-1,0,1\}`$ whose remainder is a nonzero vector in $q\mathbb Z^d$.

**Open problem.** Does an absolute $C$ guarantee $r_f(2^d)\le C d^2$? It suffices to use one modulus per degree. At width $Cd^2$ with $C>1$ there are always more binary words than possible reduced vectors. The requirement is that at least one resulting equality has different *integer* remainders.

This question is equivalent to uniform exponential growth in the original prime cyclic groups. Moreover, on any hypothetical sequence of units with logarithmic measures $H=\ln M(\alpha)\to0$, the first width satisfies

```math
                  \frac{H\,r_f(2^d)}{d^2}\ \longrightarrow\ \ln 2 .      \tag{1}
```

For a fixed Salem number $1<\alpha\le2^{1/3}$ one can determine the two leading terms for every growing integer modulus:
```math
 r_f(q)=\frac dH\ln q-\frac{d-2}{H}\ln\ln q+O_\alpha(1).
                                                                            \tag{2}
```
The modulus three exhibits a different behavior. At that modulus the first width is computed exactly from the coefficients of $f$ below.

For example, for $f=T^2-T-1$ the target modulus is four. The first four power vectors are $(1,0),(0,1),(1,1),(1,2)$. The first coordinate of a subset sum ranges from zero to three, so equality modulo four forces equality there. A difference of four in the second coordinate would compare a sum with second coordinate zero and one with second coordinate four. Their possible first coordinates are respectively $`\{0,1\}`$ and $`\{2,3\}`$. Thus the partition survives for four sites. At the fifth site the word $1+T^2+T^4$ has remainder $4+4T$. It gives an extra equality with the empty subset and proves $r_f(4)=5$.

## Bounds at every modulus

Let $A_m$ be the set of distinct integer remainders, and put $`I(h)=u\,\mathrm{arctanh}(u)-h`$, where $u=\sqrt{1-e^{-2h}}$. The binary atom estimate gives $|A_m|\ge e^{mI(H)}$. The function $I$ is strictly increasing, and $I(h)/h\to1$ at zero. If $|A_m|>q^d$, reduction cannot be injective on $A_m$. Conversely, any new equality gives $G(\alpha)=qv$ with $v$ a nonzero algebraic integer. Its absolute norm is at least $q^d$. The triangle inequality at each conjugate gives an upper bound $m^d e^{(m-1)H}$. In particular $r=r_f(q)$ is finite and satisfies
```math
         d\ln q\le (r-1)H+d\ln r,\qquad
         r\le 1+\left\lfloor d\ln q/I(H)\right\rfloor .                \tag{3}
```
[Binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If $H$ has a uniform positive lower bound, the upper inequality proves the quadratic bound with $q=2^d$. Conversely, if $r_f(2^d)\le C d^2$, the first inequality gives $H\ge(\ln 2)/C-O_C(\ln(2d)/d)$ at large degree. The finitely many degrees below any fixed threshold have a positive lower bound, since bounded measure bounds all coefficients there. This proves the equivalence by the original weighted subset-sum criterion. One may require the quadratic bound just for all sufficiently large degrees. [Connection to the original short prime-field prefix](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For (1), necessarily $d\to\infty$. The classical degree bound gives $H\gg 1/d$ along such a sequence, which already ensures $\ln r=O(\ln(2d))$ in (3). Divide (3) by $d^2$ at $q=2^d$ and use $I(H)/H\to1$. More quantitatively the same argument with Louboutin's degree bound gives the unconditional estimate
```math
 r_f(2^d)\le\big(4\ln2/9+o(1)\big)d^2
                           (\ln d/\ln\ln d)^3
```
uniformly as $d\to\infty$. The missing improvement replaces the growing logarithmic factor by a constant. For a positive-measure source already bounded away from zero the upper bound in (3) is quadratic. [Louboutin's asymptotic degree bound in Smyth's survey](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

At an original prime-field input with a binary collision on the short prefix, the lifting lemma identifies all binary equalities there with those at a single $f$. Thus until width $r_f(q)$, as long as one stays within that prefix, reduction of these coefficient vectors modulo $q$ gives exactly the original partition of the words. At the first extra equality one pair agrees on the reduced coefficient vectors and gives two distinct values at the original multiplier. [All-width lifting for the original prefix](recovering-the-largest-power-sum-atom-from-random-scalar-fibers.md#lifting-a-word-difference)

## The first equality at two and three

At $q=2$ we always have $r_f(2)=d+1$. The first $d$ sites are the ordinary coordinate basis. At width $d+1$, reduce $f$ modulo two and put either sign on every nonzero coefficient, keeping the leading sign positive. The constant coefficient is odd, so there are at least two possibilities. At most one can be a true multiple of $f$ over the integers, by degree and leading coefficient.

At three the exact answer is
```math
 r_f(3)=
 \begin{cases}
 d+1, &\text{if some coefficient of }f\text{ has modulus greater than one},
 \\ d+g+1, &\text{otherwise},
 \end{cases}                                                           \tag{4}
```
where $g$ is the smallest distance between distinct nonzero coefficient positions of $f$. In the first case use the unique ternary representative of $f\bmod3$. It is monic of degree $d$ and differs from $f$.

In the second case all shifts $f,Tf,\ldots,T^{g-1}f$ have disjoint supports. If a ternary $G$ of degree below $d+g$ is divisible by $f$ modulo three, choose the centered ternary coefficients of its cofactor over $\mathbb F_3$. The integer product already has ternary coefficients by disjointness. Uniqueness of the centered representatives makes it equal to $G$. At the next width choose the sign in $(1\pm T^g)f$ so that at least one overlapping coefficient is $\pm2$. Reducing all coefficients to their centered representatives subtracts $3B$ with $B\ne0$ supported on $[g,d]$. It cannot be divisible by $f$: dividing $B$ by $T^g$ leaves a polynomial of degree below $d$, and $T$ is coprime to $f$. This gives the required extra equality.

A nontorsion ternary unit polynomial has at least three nonzero terms, so $g\le d/2$. This bound is attained in arbitrarily high degrees by $f=T^{2s}-T^s-1$ for $s$ a power of two. Starting from the golden ratio, each successive positive square root doubles the degree. The preceding unit has norm $-1$ and hence cannot be a square in its own field, and the resulting monic polynomial again has constant term $-1$ and even degree. On the other hand if $H\to0$ then $r_f(3)/d\to1$. Indeed for ternary $f$ the number of its nonzero coefficients must tend to infinity by the bounded-term measure gap, and $`g\le d/(\#\mathrm{supp}(f)-1)`$. Polynomials with a coefficient of modulus at least two already give $r_f(3)=d+1$. In particular all hypothetical small-measure sequences have an early extra equality at three while (1) forces a very late one at $2^d$. [Dobrowolski's bounded-term measure theorem](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/mahlers-measure-of-a-polynomial-in-function-of-the-number-of-its-coefficients/CFCD66A9EDEBC929207D25C37AC4FB07)

In finite terms, for every fixed $\epsilon>0$ the condition $r_f(3)\ge(1+\epsilon)d$ already guarantees $r_f(2^d)\le C_\epsilon d^2$. At large degree it forces a ternary $f$ with at most $1+d/(\epsilon d-1)$ nonzero coefficients. Apply the bounded-term gap and (3). More quantitatively, Dobrowolski's bound with $k$ terms gives $\ln(1/H)\le O(3^{k/4}k^2\ln k)$ at small $H$. Together with (4) this yields, as $H\to0$,
```math
       \frac{r_f(3)-d-1}{d}
          \le\frac{(\ln3)/4+o(1)}{\ln\ln(1/H)} .
```
[Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

There is also an unconditional finite bound independent of $H$:
```math
                   r_f(q)\le(q-1)d\qquad(q\ge3).                     \tag{4a}
```
Indeed the subset sums of a rational vector list are at least as numerous as its linearly independent sublists, counting positions. Prove this by induction, deleting a nonzero last vector $v$. Adding $v$ gains at least one new sum on each occupied rational line parallel to $v$. The occupied lines are counted by the subset sums of the preceding vectors after projection along $v$. The independent sublists obey exactly the corresponding deletion and contraction recurrence. A zero vector can simply be deleted. [The subset-sum bound by deletion and contraction](../../research/lehmer-mahler-measure/a-strict-collision-bound-for-two-consecutive-power-bases.md)

Take $l=q-1$ disjoint consecutive power bases. An independent $j$-tuple has at least $l(d-j)$ choices for its next position, since each basis has at most $j$ vectors in the span. Counting ordered extensions and dividing by $j!$ gives at least $\binom dj l^j$ independent $j$-subsets. At size two the inequality is strict: all powers have distinct rational directions, since a rational power of an algebraic unit is $\pm1$. Thus the support size is strictly greater than $(1+l)^d=q^d$. This proves (4a). In particular every *fixed* modulus has a first extra collision at width linear in the degree.

This count also identifies what an argument at $q=2^d$ needs to capture. Even if all sublists of size at most $d$ are independent, their count at width $m\ge d$ is at most $(\mathrm e m/d)^d$, using the binomial generating function at $d/m$. For $m=\lceil C d^2\rceil$ this is $\exp(O_C(d\ln d))$. The number of residue vectors is $2^{d^2}$. Counting independent sublists alone therefore cannot certify a collision by exhausting the residue vectors at the required width. A single explicit witness would also suffice.

## Sign choices at the second binary digit

There is a better bound at four that uses the signs of an equality. Let $w$ be the least number of terms in any nonzero ternary polynomial vanishing at $\alpha$. Set $w=\infty$ if there is none. Then
```math
             r_f(4)\le d+\left\lfloor\frac{w}{w-1}d\right\rfloor+1,    \tag{4b}
```
with the fraction taken as one for $w=\infty$. Distinct powers cannot agree up to sign, so $w\ge3$. This gives $r_f(4)\le \lfloor5d/2\rfloor+1$ for every source. When $M(f)<1+31/840000$ the five-term factor bound forces $w\ge6$, giving $r_f(4)\le d+\lfloor6d/5\rfloor+1$. [Bound on factors of true signed relations with at most five terms](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md)

To prove (4b), take the width on its right. Start a set $K$ with all positions following the first $d$. Add selected positions from that first basis to make the sum on $K$ zero modulo $2R$. The tail includes a second basis, so the columns $v_i=\alpha^i$ for $i\in K$ span $R/2R$. Write $n=|K|$. The signings for which $\sum_{i\in K}(-1)^{b_i}v_i=0\bmod 4R$ form a nonempty affine space $b_0+U$ over $\mathbb F_2$ of dimension $n-d$. Indeed their equation is $\sum b_i v_i=\frac12\sum v_i\bmod 2R$, and the columns span.

If all these signed sums vanished over the integers, then on $u\in U$ we would have the identity
```math
            \sum_{i\in K}(-1)^{b_{0,i}}(-1)^{u_i}v_i=0 .
```
Group together equal coordinate characters $u\mapsto(-1)^{u_i}$. Fourier orthogonality forces the signed sum on each group to vanish in the rational vector space. Each group must therefore have at least $w$ members. The distinct coordinate characters span the dual of $U$, so there are at least $n-d$ groups. For finite $w$ this gives $n\ge w(n-d)$, while the starting tail already had more than $wd/(w-1)$ positions. For $w=\infty$ even one such group is impossible. Thus some signing is an extra equality. This proof gives a signed witness and does not require the whole residue space to be filled.

## Neutral conjugates determine the second term

For a Salem number in the range of (2) put $u=d-2$ and $F(m)=mH+u\ln m$. Its $u$ unit-circle conjugates each contribute at most $m$ to the norm of a ternary word. The expanding and contracting conjugates together contribute at most $e^{(m-1)H}(1-e^{-H})^{-2}$. For this norm estimate one can use $1\le |f(1)|\le e^H(1-e^{-H})^2 2^{d-2}$, so the logarithmic loss from the two real conjugates is $O(d)$. At the first extra equality this proves $d\ln q\le F(r)+O(d)$.

In the other direction $r\ge d+1$. At width $r-1$ the integer binary support injects on reduction, so its size is at most $q^d$. The Salem binary-support bound gives $\ln |A_{r-1}|=F(r-1)+O(d\ln(2d))$ with absolute constants, uniform in this Salem range. Since $F(r)-F(r-1)=H+u\ln(1+1/(r-1))=O(1)$, we obtain
```math
                   F(r_f(q))=d\ln q+O(d\ln(2d)).                       \tag{5}
```
For fixed $\alpha$, (5) first gives $r_f(q)\asymp_\alpha \ln q$. Substitution back into $F$ proves (2), with a bounded error in the number of positions. The lower bound on the integer support is where the Salem assumption and its stated numerical range enter. [Degree-uniform binary support at every width of a small Salem number](../../research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md)


## The first possible integer quadratic constant

Fix a Salem unit $\beta$ in the range of (2), with degree $d_0$ and logarithmic measure $H$. Let $s$ be any sufficiently large prime and take a positive real $`s`$th root $\alpha$ of $\beta$. Then $[\mathbb Q(\alpha):\mathbb Q(\beta)]=s$. Indeed if this relative degree were $t<s$, the relative norm of $\alpha$ would have $`s`$th power $\beta^t$. Bézout's identity would make $\beta$ an $`s`$th power inside its own field. This happens for only finitely many primes $s$, since such roots there are units of degree $d_0$ and log measure $H/s$, and bounded degree and measure allow only finitely many units.

At a full-degree root the integral power basis splits into the $s$ residue classes of exponents modulo $s$. The order $\mathbb Z[\alpha]$ is the direct sum of $\alpha^j\mathbb Z[\beta]$ for $0\le j<s$, and this remains a direct sum on reduction modulo $q$. A binary equality is extra precisely when at least one component has an extra equality and all components agree after reduction. The first component alone suffices to realize the minimum. Thus
```math
       r_\alpha(q)=s(r_\beta(q)-1)+1 .
```
Here the subscript denotes the minimal polynomial. With $d=s d_0$ and $q=2^d$, (2) now gives a family in unbounded degree with the **same** positive measure and
```math
       r_\alpha(2^d)=\frac{\ln2}{H}d^2
          -\frac{d_0-2}{d_0H}d\ln d+O_\beta(d).                       \tag{8}
```

The degree-ten Salem root $\beta=1.176280818\ldots$ therefore rules out every $C<\ln2/\ln\beta=4.26926\ldots$. In particular any admissible positive integer $C$ is at least **five**. At five, (3) already gives a uniform exclusion:
```math
             r_f(2^d)>5d^2\quad\Longrightarrow\quad M(f)<1.16578 .
```
Indeed at width $5d^2$, injectivity into the reduced vectors would imply $5 I(H)\le\ln2$. Put $t=1-(100000/116578)^2$. The first fifteen terms of $5\sum_{j\ge1}t^j/(2j(2j-1))$ exceed $6931472/10^7>\ln2$, by rational arithmetic and the series for $`2\,\mathrm{arctanh}(1/3)`$. This series in $t$ is $5I(\ln(116578/100000))$, as follows by expanding the defining expression. Monotonicity proves the implication. Five remains open. Existence of *some* quadratic constant is the assertion equivalent to uniform exponential growth. [Degree-ten source and its certified value](a-logarithmic-progression-extension-at-one-width-per-dimension.md#the-first-open-integer-choice-and-a-finite-product-calculation)

In the Salem range (5) sharpens the possible failure at five to $H\le(\ln2)/5+O(\ln(2d)/d)$. In fact at width $5d^2$ absence of an extra collision forces $\ln|A_{5d^2}|\le d^2\ln2$ by pigeonhole. Insert the degree-uniform support estimate there. In particular a sequence of Salem failures in growing degree would have $\limsup M(f)\le 2^{1/5}=1.148698\ldots$.

## How much one doubling can cost

Let $G$ be an earliest ternary witness at $q$. Write $S$ for its support and $`D_+(S)=\{i-j:i,j\in S,\ i>j\}`$. Then
```math
              r_f(2q)-r_f(q)\le d\big(1+|D_+(S)|\big).                \tag{6}
```
Indeed choose $d+1$ shifts of $S$ that are pairwise disjoint, starting at shift zero. At each stage take the first shift greater than the last choice that has not been ruled out. Each chosen shift uses itself and forbids at most $|D_+(S)|$ larger indices. The last shift is at most $d(1+|D_+(S)|)$. The $d+1$ corresponding powers of $\alpha$ are linearly dependent modulo $2R$. Take a nonempty dependence and give its terms signs so the sum is nonzero over $R$: changing a single sign preserves the dependence and changes the integer sum by twice a unit. The signed sum of the corresponding translates of $G$ has ternary coefficients, by disjointness. Its value is a nonzero multiple of $2q$ in $R$, proving (6).

More precisely one may replace $d$ in (6) by the dimension $d'$ of the span of the iterates of $G(\alpha)/q$ under multiplication by $\alpha$ in $R/2R$. For $d'=0$ the witness already works modulo $2q$. Otherwise choose $d'+1$ disjoint translates, find a dependence among the translates of $G(\alpha)/q$ modulo two, and use the same sign change to ensure the integer value is nonzero.

For a sequence with $H\to0$, fix $0<\eta<\theta\le1$ and take the integer depths $k$ between $\lfloor\eta d\rfloor$ and $\lfloor\theta d\rfloor-1$. At some such $k$ **every** earliest witness $G$ modulo $2^k$ satisfies
```math
       |D_+(\mathrm{supp}(G))|\ge (1-o(1))\frac{\ln 2}{H},
       \qquad
       |\mathrm{supp}(G)|\ge (1-o(1))\sqrt{\frac{2\ln 2}{H}} .        \tag{7}
```
For each endpoint depth $j$ the proof of (1) gives $H r_f(2^j)=dj\ln 2+o(d^2)$. Subtract the endpoint estimates and average the resulting increments over the indicated depths. A single increment is at least $(1-o(1))d\ln2/H$. Inequality (6) applied to each witness that attains the earlier width proves the first claim. The second uses $|D_+(S)|\le |S|(|S|-1)/2$. Thus a putative sequence of slow sources must have earliest witnesses with a growing number of distinct index differences at intermediate dyadic moduli even though its first extra collision modulo three occurs by width $(1+o(1))d$.

## An infinite-order orbit with exponential delay

For comparison one can calculate the obstruction from a repeated root of unity exactly. Take $f=(T^s-1)^2$ of degree $d=2s$ in the same integer-remainder experiment. Here $T$ acts by an invertible integer matrix of infinite order. Every $d$ consecutive powers form an integral basis, and no two powers are rationally proportional. Nevertheless for every $q\ge4$,
```math
       r_f(q)=s(\lceil2\sqrt q\rceil-1)+1,\qquad
       r_f(2^d)=d\,2^{d/2}-d/2+1 .                                    \tag{9}
```

Write $T^s=1+u$ with $u^2=0$. The order splits into $s$ free components with bases $(T^j,T^ju)$ for $0\le j<s$. On component $j$, site $j+si$ gives coordinates $(1,i)$. This proves the basis and nonproportionality assertions, the former also following from the monic unit polynomial. In a component with $l$ sites the sums of $k$ sites have coordinates $(k,t)$, where $t$ runs through all integers from $k(k-1)/2$ to $k(2l-k-1)/2$. Indeed starting with the first $k$ positions one can increase their sum one at a time until the last $k$ are occupied. For $l<\lceil2\sqrt q\rceil$ we have $l<q$ and the first coordinate determines $k$ on reduction. Each interval of second coordinates has diameter $k(l-k)\le\lfloor l^2/4\rfloor<q$. At $l=\lceil2\sqrt q\rceil$, the choice $k=\lfloor l/2\rfloor$ gives an interval that already contains two integers differing by $q$. Taking the earliest component gives (9).

Thus infinite orbit length, distinct directions and an entire basis in every consecutive block coexist with exponential delay. The irreducible nontorsion hypothesis in the open problem excludes this example.
