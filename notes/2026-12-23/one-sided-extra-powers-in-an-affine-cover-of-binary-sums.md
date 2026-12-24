# One-sided extra powers in an affine cover of binary sums

Let $p$ be an $n$-bit prime, $x$ of order at least $n$ modulo $p$, and $F=[0,n)$, using integer sites. For a finite set of sites put $`A_I=\sum_{i\in I}\{0,x^i\}`$, allowing negative powers. Write $`A_v=A_{[0,v)}`$, $`A=A_n`$, $`S=\ln|A|`$ and $s=S/n$. We use $kA$ for repeated addition and $k\cdot A$ for scalar multiplication.

For fixed integers $q>J\ge1$, allow a larger output interval

~~~math
       V=[-m_-,n+m_+),\qquad m=m_-+m_+,\qquad m_-,m_+\ge0 .
~~~

The test is whether, with one common $`z\in\mathbb F_p`$, almost every **distinct** $a\in A$ satisfies

~~~math
                       qa\in z+J A_V .                              \tag{1}
~~~

## Growth from an extension at one end

Fix $\nu>0$. Suppose (1) has at most $`|A|^{1-\nu}`$ exceptions. There are constants $c,\delta>0$ depending only on $q,J,\nu$ such that, for sufficiently large $n$ and $m\le\delta n$, if $`m_-=0`$ or $`m_+=0`$ then

~~~math
        \boxed{\displaystyle S\ge c\frac{n^2}{n+m\ln n}.}           \tag{2}
~~~

In particular for **every fixed** $K$, an unrestricted extension at one end of length at most $K n/\ln n$ forces exponential binary growth. The conclusion allows, for instance, a shifted binary word $x^{i(a)}b(a)$ with both $0\le i(a)\le m$ and $b(a)\in A$ varying freely with $a$, as any one of the $J$ summands on the right of (1).

There is also a linear-length version. One can use any $m\le\delta n$ at one end and obtain $S\gg n$ if the extra digits in each binary summand come from a common collection of patterns whose set $`C\subseteq A_{V\setminus F}`$ of readings satisfies

~~~math
       C\subseteq P,\qquad |P|\le p^{1/8},\qquad
       \mathrm{rank}(P)\le c_1 n/\ln n                              \tag{3}
~~~

for a generalized arithmetic progression $P$ and a sufficiently small absolute $`c_1>0`$. This means the right side of (1) is replaced by $z+J(A+C)$. No properness is required. Examples include arbitrary extra digits at $`\le c_1 n/\ln n`$ specified sites anywhere in the extension, and an entire linear-length extension filled by a periodic word of prescribed period at most $`c_1 n/\ln n`$. For the latter use the sum of powers at each residue class as one progression step, with a binary parameter. Unions of several prescribed periods also work when the sum of the periods obeys the same bound.

For an extension at **both** ends either the corresponding growth bound holds or $x$ lifts to a reciprocal nontorsion unit of degree $d$ and log measure $H$ satisfying

~~~math
  \boxed{\displaystyle
        0\lt H\le s,\qquad d\ll n/\ln n,\qquad
        d\ll_{q,J} H\min(m_-,m_+).}                                  \tag{4}
~~~

Every conjugate lies off the unit circle. All binary collisions on $V$ hold at that unit. In particular a bounded shorter extension still gives the growth bound for the longer one, as does $`s\min(m_-,m_+)\le K`$ for fixed $K$, with the growth constant allowed to depend on $K$. Indeed at bounded degree and $H\le1$ there are only finitely many minimal polynomials.

## From almost all to an exact inclusion

We may take $s$ sufficiently small. Choose a fixed $h$ such that $q(h-1)>hJ$. The [random mask estimate and opposite completions](random-masks-of-distinct-sums-and-affine-covers-by-progressions.md#opposite-completions-and-division-of-digits) give a partition into $h$ sets of sites whose binary supports each have size greater than $`2|A|^{1-\nu}`$. For any binary word and any part, complete the word outside that part and its bitwise opposite there by the same reading on the part. Each of the two tests excludes at most $`|A|^{1-\nu}`$ choices, so both can be made good. Subtract and sum over the parts. With

~~~math
      Q=2q(h-1),\quad D=2hJ,\quad \gamma=1-D/Q>0,
~~~

we get, for some fixed translates,

~~~math
     Q\cdot A\subseteq z_1+D A_V,\qquad
     Q\cdot A\subseteq z_2+D A+hJ(C-C)                               \tag{5}
~~~

where the second inclusion uses the restriction in (3). We used $`-A_I=A_I-\sum_{i\in I}x^i`$. The proof only needs the number of exceptions to be less than half the smallest part support, hence allows the [quantitative loss in (2) of the mask estimate](random-masks-of-distinct-sums-and-affine-covers-by-progressions.md#two-estimates-at-every-prime).

## Dividing many layers on overlapping intervals

Put $`t_0=n^4`$. We claim that for a constant $`C_0`$ depending only on $q,J$, with $h$ chosen in terms of these integers,

~~~math
       \ln|t_0 A_{2n}|\le C_0 S(1+m\ln n/n) .                       \tag{6}
~~~

This also holds with an arbitrary smaller positive integer in place of $`t_0`$. The key is to move the interval boundaries between layers. With the same boundaries at every layer, overlap of two neighboring outputs would require $Q>2D$ in this argument.

Set $B=\lceil32/\gamma\rceil$ and $l=\max(1,Bm)$. Make $\delta$ small enough that $l\le n/4$. Start with $N=(B+1)n$ and any integer $`1\le t\le t_0`$. In a word with digits in $[0,t]$, divide each digit by $Q$. The remainder contributes at most $Q-1$ bits at every site. The quotient is a sum of $r=\lfloor t/Q\rfloor$ binary layers on $[0,N)$. We shall apply (5) to consecutive length-$`n`$ windows of each layer, after multiplying the inclusion by the power of $x$ at the window start.

Let $k=\lceil(N+l)/n\rceil$ and $b=kn-(N+l)$, so $`0\le b<n`$. For each layer select $`i\in\{1,\ldots,B\}`$ and $`0\le a<l`$. Use $k$ windows with starts

~~~math
       -a+jn-b\mathbf1_{j\ge i},\qquad j=0,\ldots,k-1 .
~~~

Their union is $[-a,N+l-a)$ and only the seam at index $i$ can overlap before extending the windows. Assign each input site to one of its windows, filling unused sites with zero. Apply (5) and extend every window by $`m_-`$ and $`m_+`$ at its two ends. All outputs lie in $`[-l-m_-,N+l+m_+)`$. The total translation is fixed once the windows are fixed.

Distribute the layers as evenly as possible among the $B$ seam indices. Within a nonempty group of $`r_i`$ layers use offsets $`a=\lfloor u l/r_i\rfloor`$, $`0\le u<r_i`$. Each site is in at most

~~~math
                    r(1+4/B)+2B+2                                  \tag{7}
~~~

extended windows, counted across all layers. Indeed, in the original windows we count at most one per layer plus the extra coverage at its seam. For index $i$ that overlap is inside $[in-b-l,in)$, so at most two indices can contribute at any fixed site. Their cost is at most $2(r/B+1)$. For the added sites there are two grids of starts for each $i$, one shifted by $-b$. In either grid the added sites lie in intervals of length $m$ about the grid boundaries, from $`m_-`$ sites before a boundary through $`m_+`$ sites after it. At a fixed site this restricts $a$ to at most one interval of $m$ consecutive integers within the offset range since $`m+l<n`$. Such an interval receives at most $`m r_i/l+1`$ layers. Summing both grids gives at most $2r/B+2B$, proving (7).

It follows that $`t A_N`$ lies in a translate of a scalar power of $x$ times $`t' A_{N'}`$ where

~~~math
   N'=N+2l+m,\qquad
   t'=\lceil(1-\gamma/2)t\rceil+Q+D(2B+2).
~~~

Indeed the coefficient cap needed is at most $Q-1$ plus $D$ times (7), and $(D/Q)(1+4/B)\le1-\gamma/2$. The same construction works for every $N\ge(B+1)n$. After $`O_{q,J}(\ln n)`$ steps $t'$ is bounded and the final width is $`O_{q,J}(n+m\ln n)`$. Partition that width into pieces of at most $n$ sites and use $`|jA|\le|A|^j`$ for bounded $j$. This proves (6) since $`A_{2n}\subseteq A_{(B+1)n}`$.

In case (3) there is a simpler alternative. Divide the digits of $tA$ by $Q$ using the second inclusion of (5). Each new cap is $D\lfloor t/Q\rfloor+Q-1$. Stop when the cap is at most $2Q/\gamma$, so the sum of all successive quotients before stopping is $`O_{q,J}(t)`$. Therefore

~~~math
        |t_0 A_{2n}|\le |t_0 A|^2
               \le |A|^{O_{q,J}(1)}\big|(C_2 t_0)(P-P)\big|^2        \tag{8}
~~~

for a fixed integer $`C_2`$. The last factor before squaring is at most $`|P|(2C_2t_0+1)^{\mathrm{rank}(P)}`$ by covering each enlarged parameter interval by translates of the original. Thus (3) and sufficiently small $s$ give $`|t_0 A_{2n}|<p`$ here. Without (3), (6) gives the same strict inequality unless (2) already holds.

## Lifting the cover and comparing widths

Suppose now $`|t_0 A_{2n}|<p`$. The [small character lemma (3)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set) supplies a nonzero $\xi$ for which $\xi v/p$ is within $1/16$ of an integer for all $`v\in b_0 A_{2n}`$, where $`b_0\gg n^2`$. Indeed the base-two log growth in that lemma is at most $n$.

Let $`W_j`$ be the rational span of the modular relations on the first $j$ powers with integer coefficients of magnitude at most $`b_0`$. Every integral point of $`W_j`$ is a modular relation. The centered representatives of $\xi x^i/p$ satisfy all the defining relations over the reals, by adding their positive and negative sides separately with all partial sums in $`b_0 A_{2n}`$. Extend by linearity and reduce modulo one. In particular $`k_j=j-\dim W_j\ge1`$. Digits through $`b_0`$ on $`k_j`$ independent coordinates modulo $`W_j`$ give distinct readings, so $`k_j\ll n/\ln n`$. For $`n\le j<2n`$ the spaces are nonzero and containments $`W_j+TW_j\subseteq W_{j+1}`$ make these codimensions nonincreasing by highest degrees.

At the [last consecutive equality](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-last-pair-of-equal-codimensions), $w,w+1$, we get $w=2n-O(n/\ln n)$ and $`W_w`$ consists of the fitting multiples of one primitive polynomial $G$ of degree $`k_w`$. Its end coefficients are nonzero and $G(x)=0$ modulo $p$. Since $`|A|<2^n`$, a nonzero signed relation in $`W_w`$ makes $G$ monic up to sign with unit constant term by Gauss's lemma.

Choose an irreducible factor reducing to zero at $x$ and let $\theta$ be any root of this factor. Every binary relation on $V$ holds at $\theta$ by shifting the positions into $[0,w)$. This also applies to the differences of any two identities in the first inclusion of (5), since coefficients are bounded by $Q+D$. Thus, after a common translation, that inclusion holds for the corresponding complex sets at $\theta$.

In a complex direction take the width of each convex hull, then average over angles. The average width of a segment $[0,y]$ is $`2|y|/\pi`$, and widths add in Minkowski sums. Consequently for $`\rho=|\theta|`$,

~~~math
       \frac QD\le
        \frac{\sum_{j=-m_-}^{n+m_+-1}\rho^j}{\sum_{j=0}^{n-1}\rho^j}
        \le(1+m/n)\begin{cases}
                    \rho^{-m_-}&\rho\le1,
                    \\ \rho^{m_+}&\rho\ge1 .
                  \end{cases}                                        \tag{9}
~~~

The last inequality uses the decreasing geometric sequence for $\rho\le1$, and reversal for $\rho\ge1$. Reduce $\delta$ if necessary to make $a=\ln(Q/(D(1+\delta)))>0$. There is no neutral conjugate. Since $\theta$ is a unit, there are both contracting and expanding conjugates, which rules out either one-sided extension by (9).

For completeness in the two-sided case we have $H=\ln M(\theta)\le s$ by the [binary inverse theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). Indeed the binary count at $\theta$ at length $n$ is exactly $`|A|`$, by lifting and reduction. Reduce its minimal polynomial at arbitrarily large primes admitting a root, omitting the finitely many primes dividing the norms of $\theta^i-1$ for $`1\le i<n`$. Such primes exist since a nonconstant integral polynomial has infinitely many prime divisors of its values. To recall the elementary argument, if a finite list exhausted them, choose $u$ with nonzero value $v$ and substitute $u+vMt$ with $M$ the product of the list. Dividing the polynomial value by $v$ gives a nonconstant integer polynomial congruent to one modulo $M$, impossible for large $t$. At each reduction the count can only decrease. The inverse theorem gives a nontorsion unit at that residue of degree at most $n$ and log measure at most $s$, taking $`s<(\ln2)/68`$. Only finitely many such minimal polynomials occur for this fixed $n$. One recurs infinitely often and has resultant zero with the minimal polynomial of $\theta$, giving the claim.

At small $s$ this unit is reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). Each of its $d/2$ contracting conjugates contributes at least $`a/m_-`$ to the sum of negative log moduli taken in absolute value, and each expanding conjugate contributes at least $`a/m_+`$ to the sum of positive log moduli. Both sums are $H$, proving (4).

The [reversal argument](a-linear-extension-from-reversal-and-moving-windows.md) proves the unrestricted linear extension at one end for every fixed extension ratio strictly below the ratio of the two digit caps minus one. For $m$ a small fixed fraction of $n$ the moving intervals in (6) reach length of order $n\ln n$ before the digit cap becomes bounded.
