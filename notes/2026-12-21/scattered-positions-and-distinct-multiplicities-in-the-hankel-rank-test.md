# Scattered positions and distinct multiplicities in the Hankel rank test

## A lower bound near the shortest sparse test

Use the [Hankel rank test](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#the-finite-minimum) with budget $n$. Thus $p$ has $n$ bits, $x$ has order at least $n$ modulo $p$, and the matrix
$`A=(z_{i+j})_{0\le i,j<n}`$ has the row $`(1,x,\ldots,x^{n-1})`$ in its row span modulo $p$. Write $r$ for its rank modulo $p$, and $`b=\ln n`$. Everything below allows signed integer entries with $`\sum_{j=0}^{2n-2}|z_j|\le n`$.

Choose an integer $`1\le L\le n`$. Let $t$ be the number of residue classes modulo $L$ containing an occupied position, meaning a position where $`z_j\ne0`$. Set
$C=n/(Lb)$. Suppose

~~~math
             C\ge1,\qquad t C=b^{o(1)} .                            \tag{1}
~~~

For any fixed $`\delta>0`$, if **each** of these classes has at most $`b^{1-\delta}`$ distinct nonzero multiplicities, then eventually

~~~math
                       \boxed{r> 2n/(5\ln n).}                        \tag{2}
~~~

The multiplicities may be as large as the entire budget permits. No common list across the classes is required. This allows a union of scattered progressions, with arbitrary gaps and repetitions in each. We will also obtain (2) for $`n/L\le b^{2-\delta}`$ and $t$ and the number of multiplicities in each class both at most $b^{o(1)}$. For example, in the [test with an arbitrarily slow cutoff](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#a-finite-degree-bound-with-an-arbitrarily-slow-cutoff), a violation of (2) at $C=b^{o(1)}$ needs at least $b^{1-o(1)}$ distinct multiplicities.

More generally let each class have its own $a$ integer generators. Suppose each entry in that class is a sum of integer multiples of its generators with coefficient vector of $`\ell^1`$ norm at most $`B\ge1`$. Then (2) holds under (1) if

~~~math
                         a\ln(2B)\le b^{1-\delta}.                    \tag{3}
~~~

Thus even allowing bounded integer errors in the repeated multiplicities is harmless, by including one as an extra generator. We prove a finite inequality giving these conclusions. We also give a degree estimate without any hypothesis on the multiplicities.

## A degree bound for scattered marks

Assume $`rb/n\le 2/5`$ and $n$ large. Let $`h_j`$ be the least positive log measure of an algebraic unit of degree at most $j$, with infinity for an empty set. Put $`m=\lfloor n/L\rfloor`$. Restrict the columns of $A$ to
$`u,u+L,\ldots,u+(m-1)L`$ for $`0\le u<L`$, and let $k$ be the smallest rational rank of these $L$ matrices. Then

~~~math
             1\le k\le rt/L,\qquad
             2(n-r)h_k\le r b\quad\text{if } k\lt m .                  \tag{4}
~~~

In particular $`k<m`$ holds whenever $`t\le b`$. In that case one may always use $`h_{\lceil t C\rceil}`$ in (4). This extends the spaced support estimate to several occupied classes with **no factor $t$ in front of the measure**.

To prove this, first observe that the rational rank equals $r$. Each minor of size $r+1$ is smaller in absolute value than $p$ since it is at most $n^{r+1}$. Each vanishes modulo $p$. The required row in the modular span precludes rank zero. Choose $r$ basis rows over the rationals. Each meets at most $t$ column classes, so the sum of the ranks of the restrictions is at most $rt$. Each has positive rank by the required row modulo $p$. This proves the first claim and $`k\le 2n/(5L)<m`$ for $`t\le b`$.

Use the [recurrence on every window](the-exact-cost-of-nonnegative-entries-in-a-short-hankel-matrix.md#a-recurrence-on-every-window). The purely rational argument there applies to any rectangular Hankel matrix with rank $j$ strictly smaller than both dimensions $u',v'$. It supplies a primitive integer polynomial $Q$ of degree at most $j$ with all its $u'+v'-1-j$ shifts annihilating the underlying word. The first $v'-j$ shifts form a basis of the integral column kernel, with the analogous statement for the transpose. In particular the row space over the rationals consists exactly of the length-$`v'`$ words annihilated by these $v'-j$ shifts. This allows zero coefficients at either end of the length-$`j+1`$ recurrence.

In the square matrix take $j=r$. We have $`Q(x)=0\bmod p`$ and

~~~math
                           2(n-r)\ln M(Q)\le rb .                     \tag{5}
~~~

Indeed the [exterior product bound](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#why-symmetry-doubles-the-lower-bound) bounds the square of the kernel covolume by the product of the nonzero singular values. Each is at most $n$ since every absolute row and column sum is at most $n$. The kernel covolume is at least $M(Q)^{n-r}$ by Gram–Schmidt, Jensen and Parseval on the shifts.

For large $n$, (5) gives $`\ln M(Q)<(\ln2)/3`$. Thus the leading and lowest nonzero coefficients are units. Take an irreducible factor $P$ vanishing at $x$ modulo $p$. A cyclotomic factor there would have order at least $n$, so the [cycle inequality (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) on the kernel would contradict the same upper bound $rb/2$ on log covolume. Hence $P$ has a nontorsion unit root $`\beta`$. Every rational column relation of $A$ vanishes at $`\beta`$, by the kernel description.

Take a restriction of rank $`k<m`$, with initial column $u$. Every rational relation $f$ on its columns gives the original relation $T^u f(T^L)$, hence $`f(\beta^L)=0`$. In particular $`d_0=[\mathbb Q(\beta^L):\mathbb Q]\le k`$. Put $`e=[\mathbb Q(\beta):\mathbb Q(\beta^L)]`$ and $`g=\gcd(e,L)`$. The relative norm $v$ of $`\beta`$ satisfies $`v^L=(\beta^L)^e`$. Choose integers $i,j$ with $ie+jL=g$. Then $`v^i(\beta^L)^j`$ is a unit of degree at most $k$ differing from $`\beta^g`$ by torsion. Taking absolute heights gives

~~~math
    \ln M(\beta)\ge(e/g)h_k,\qquad
    \ln M(\beta^L)=(L/e)\ln M(\beta)\ge(L/g)h_k .                      \tag{6}
~~~

The first bound and (5) give (4). In the restriction the primitive row lattice has log covolume at least $`(m-k)\ln M(\beta^L)`$ by complementary minors and Gram–Schmidt on the column kernel in order of increasing top position. Indeed each integral relation is divisible by the minimal polynomial of $`\beta^L`$, and each orthogonal residual retains that factor and its nonzero integral leading coefficient. Selecting $k$ independent rows gives the upper bound $kb$. In particular

~~~math
                      \frac Lg\le \frac{kb}{(m-k)h_k}.              \tag{7}
~~~

If every prime factor of $L$ exceeds this last bound then $e=L$, since $`g\mid L`$ and $`e\le L`$. Thus in this range the entire degree drop at $L$ is forced by the support alone.

## Replacing the multiplicities without increasing rank

Assume $`k\le m/2`$. Under the generator hypothesis preceding (3) we prove

~~~math
 \boxed{\displaystyle
 (m-k)\frac Lg h_k
   \ll k\left[\ln(2m)+(a+k^2)
                \left(\ln(2kB)+\frac{kb}{m}\right)\right].}          \tag{8}
~~~

In the rank-$`k`$ restriction split the rows by their position modulo $L$. Each nonzero block is a rectangular Hankel matrix with $m$ or $m+1$ rows, $m$ columns and rank $`1\le j\le k`$. Its underlying word $w$ is part of one residue class of $z$. Write $W$ for its length and $Q$ for the primitive length-$`j+1`$ recurrence of this block. As in (5), now using the product of the two kernel covolumes in the [rectangular argument](the-exact-cost-of-nonnegative-entries-in-a-short-hankel-matrix.md#a-recurrence-on-every-window),

~~~math
         H_Q=\ln M(Q)\le\frac{jb}{W+1-2j}\le\frac{kb}{m}.             \tag{9}
~~~

The conclusion does not require $Q$ to be monic.

Write $`w=Ua_0`$ with $`a_0\in\mathbb Z^a`$ the generator list and $U$ a $W$-by-$`a`$ integer matrix whose row norms in $`\ell^1`$ are at most $B$. Impose the $W-j$ recurrence equations on $Uz$ for a variable generator list $z$. Every solution gives a Hankel matrix whose rows are in the row space of the original block, since the first $m-j$ shifts of $Q$ annihilate them.

We claim that this system on $z$ has a spanning set of integral solutions over the rationals with log maximum norm at most

~~~math
                    O((a+k^2)(\ln(2kB)+H_Q)).                      \tag{10}
~~~

One could use the original shifts and $`\|Q\|_1\le 2^j M(Q)`$ to get $`O(a(j+\ln(2B)+H_Q))`$ directly by minors. To reduce the dependence on $j$, we use short multiples.

### The cost of spanning the equations

For any $`l\ge1`$ the lattice spanned by the first $l$ shifts of $Q$ has log covolume at most

~~~math
                  l H_Q+O(j^2\ln(2(l+j))).                           \tag{11}
~~~

Here is a proof allowing arbitrary multiplicities. Factor the homogeneous polynomial of degree $j$ over the complex numbers into linear forms. For one factor $a'X+b'Y$ write $`M'=\max(|a'|,|b'|)`$. Multiplication on coefficient vectors of length $v$ has full column volume at most $`\sqrt{v+1}(M')^v`$ by its $v+1$ maximal minors. Its smallest singular value is at least $M'/v$. Indeed solve successively from the end with the larger coefficient, bounding each input by the sum of absolute output coordinates divided by $M'$, using only the first $v$ coordinates from that end. Thus its largest $l$ singular values for $`l\le v`$ have product at most
$`\sqrt{v+1}\,v^{v-l}(M')^l`$. Multiply the bounds at $`v=l,\ldots,l+j-1`$ on the $l$-th exterior power. The product of the $M'$ is $M(Q)$, giving (11).

Put $`l=\min(k^2,W-j)`$. By Minkowski's second theorem in the span of this shift lattice, there are $l$ independent integral multiples $`R_1,\ldots,R_l`$ in it satisfying

~~~math
         \sum_{i=1}^l\ln\|R_i\|_1
                  \le l H_Q+O(k^2\ln(2k)).
~~~

Indeed the Euclidean unit ball in dimension $l$ contains the cube of side $`2/\sqrt l`$ and conversion to coefficient $`\ell^1`$ costs at most $`\sqrt{l+j}`$ in each vector. Each norm is at least one. If $`l<W-j`$, then $l=k^2$ and one such multiple $R=QF$ has $`\ln\|R\|_1\le H_Q+O(\ln(2k))`$. Here $`f=\deg F<l`$. Append the shifts $T^{u-f}R$ for $`l\le u<W-j`$. They complete the first $l$ vectors to a rational basis of the shift space, by increasing top position in the multipliers of $Q$.

Use these equations instead and multiply their coefficient rows by $U$. This increases each $`\ell^1`$ norm by at most a factor $B$. Every minor now has log absolute value, when nonzero, bounded by the expression in (10). Indeed a minor uses at most $a$ rows, the first $l$ together cost at most $`l H_Q+O(k^2\ln(2k))`$ before multiplication, and each additional row costs $`H_Q+O(\ln(2k))`$. Apply Hadamard. Solving at a nonzero maximal minor and clearing its determinant gives (10) by Cramer's rule, including the zero-rank case by using coordinate vectors.

### Returning to the geometric vector

For each block use the matrices from the integral solutions in (10). All their rows together span exactly the original rational row space of that block, since $`a_0`$ is in the span of the generator solutions. Taking the union across blocks therefore gives a set of integer rows spanning the rank-$`k`$ space of the restriction. Their log Euclidean norms for nonzero rows are at most

~~~math
              O(\ln(2m)+(a+k^2)(\ln(2kB)+kb/m))
~~~

by (9)–(10). Use $k$ independent rows to bound the covolume of the primitive row lattice from above. The lower bound preceding (7) proves (8).

Under (1) and a violation of (2) we have $`k\le 2t C/5=b^{o(1)}`$, $`m\asymp C b`$ and $`kb/m\ll t=b^{o(1)}`$. We have $`h_k\gg(\ln(2k))^{-3}`$ by the [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) and finiteness in bounded degree. In (8) the left side is at least $b^{1-o(1)}$. On the right use $`a\ln(2B)\le b^{1-\delta}`$, with $`a\ge1`$ and $k=b^{o(1)}$. This gives at most $`b^{1-\delta+o(1)}+b^{o(1)}`$, impossible. A list of distinct nonzero multiplicities itself gives the generators with $B=1$, proving the stated special case.

## Longer progressions with fewer multiplicities

The direct minor bound mentioned after (10), applied instead of the estimate there, gives a second estimate

~~~math
      (m-k)h_k\ll k\left[\ln(2m)+
                a\left(k+\ln(2B)+\frac{kb}{m}\right)\right].         \tag{12}
~~~

Suppose $`b\le n/L\le b^{2-\delta}`$, $`a,t\le b^{o(1)}`$ and $`\ln(2B)\le b^{1-\delta}`$ for a fixed $`0<\delta<1`$. In a violation of (2) we have $`k/m\ll t/b`$, so $`k\le b^{1-\delta+o(1)}`$ and $`k\le m/2`$. After division by $m$ the right side of (12) is $`O(b^{-\delta+o(1)})`$, contradicting $`h_k\gg(\ln b)^{-3}`$. For $`n/L<b`$ with $`t\le b^{o(1)}`$, if $`k\ge1`$ then $`m\gg b/t`$ by (4). Hence $m=b^{1+o(1)}$, $`k\le b^{o(1)}`$ and the same calculation applies. This proves the stated extension.

For just **one** nonzero multiplicity per class the increase in (10) can be avoided altogether. Divide each nonzero row of the restriction by its class multiplicity. This gives binary rows in the same rational space, so
$`(m-k)h_k\le (k/2)\ln m`$. Consequently (2) holds even when $`t(\ln(2m))^4=o(b)`$, by $`k/m\ll t/b`$ and the degree estimate. This allows lengths above every fixed power of $b$.

The argument leaves open entries requiring many generators or large coefficients. In particular the number of distinct multiplicities needed in (1) can still be close to the length of the progression.
