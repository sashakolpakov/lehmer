# One order of address bits for every sparse binary slice

Take $n=2^j$ with $j\ge1$, an odd prime $p>2^{n-1}$ and $x$ of order at least $n$ modulo $p$. Write the **exponents** $0,\ldots,n-1$ as $j$-bit addresses. Fixing $a$ address bits leaves $m=n/2^a$ sites. On a set of sites $I$ count ordinary subset sums

~~~math
        Y(I)=\#\left\{\sum_{i\in I} b_i x^i\bmod p:
                                      b_i\in\{0,1\}\right\}.
~~~

An address bit specifies the sites available. Each available site still has its own independent binary digit $b_i$.

Let $H_l$ be the least positive log Mahler measure of an algebraic unit of degree at most $l$, with infinity for an empty class. Put

~~~math
          u=(\ln2)/3,\qquad \lambda=10^{-14},\qquad c=\lambda/96 .
~~~

**Theorem.** At each pair $(p,x)$ there is one permutation of the $j$ address bits such that, simultaneously at every depth $0\le a\le j$ and for **every** assignment to the first $a$ bits of the permutation, the remaining sites $I$ satisfy

~~~math
 \boxed{\displaystyle
     \ln Y(I)\ge \min\{n H_{n-1},\,c m\},\qquad
     -\ln\max_y\Pr\left(\sum_{i\in I}b_i x^i=y\right)
                 \ge \frac1{48}\min\{nH_{n-1},\,u m\}.}               \tag{1}
~~~

Here the bits in the probability are fair. In particular the first bound retains the **full** $n H_{n-1}$ term until the number of available positions drops below $nH_{n-1}/c$. The same permutation works on both sides of the transition. No estimate on the number of possible degree losses under squaring is assumed.

## A common algebraic model for the minimizing lattices

Write $\Lambda_I$ for the integer kernel of the reading on $I$. At $0<t\le u$ set

~~~math
    B_t(I)=\min_{M\subseteq\Lambda_I}
             ((|I|-\mathop{\mathrm{rank}}M)t+\ln\det M),
~~~

using covolume on the real span and $\det0=1$. Take the minimizer of largest rank. By the [variational inclusion argument](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase), it lies after padding inside the full minimizer at $u$. Indeed all its rank-$`r`$ orthogonal quotients have determinant at most $e^{rt}$, whereas the full kernel projected off the full minimizer has every positive-rank sublattice of determinant strictly above $e^{ru}$ at rank $r$. A nonzero projected image is impossible. Primitivity inside the kernel then gives inclusion.

If the full minimizer at $u$ is zero, $B_u(I)=u|I|$ for every mask. The [largest atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives the second bound in (1) for any order, since $u\le\ln\sqrt2$. This also implies the first bound.

Otherwise the primitive gcd of the full minimizing rows vanishes at $x$ and has log measure below $u$. The common divisor proof at the first link uses $e^{(2n-2)u}<p$. Choose an irreducible factor vanishing at $x$, with complex root $\alpha$. It has nonzero constant term. The measure bound forces the leading and constant coefficients to be units. A cyclotomic factor vanishing at $x$ would have index equal to the order of $x$ since its degree is below $n\le p-1$. Its first $n$ powers would therefore be distinct roots of unity. This contradicts the [strict cycle determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) on the nonzero minimizing rows.

Thus $\alpha$ is a nontorsion unit of degree below $n$ with log measure $H\ge H_{n-1}$. It reduces to $x$. Every minimizing row on every mask at every $t\le u$ vanishes at $\alpha$. Conversely every native relation at $\alpha$ reduces to a modular relation. Consequently the minima and greatest-rank minimizers agree with the native ones throughout this range. We do not require every modular collision to lift.

## Ordering the bits by field degree

Number the bits from the least significant, starting at zero. Put $K_i=\mathbb Q(\alpha^{2^i})$ for $0\le i\le j$. Each extension $K_i/K_{i+1}$ has degree one or two. List the degree-one bits first, in increasing numerical order, then the degree-two bits in any order.

Suppose first that only degree-one bits have been fixed. Let $b$ be one plus the largest fixed bit, or zero if none is fixed. Set

~~~math
       q=2^b,\qquad L=2^a,\qquad g=[K_0:K_b]=q/L,\qquad w=n/q .
~~~

The slice consists of $g$ progressions $r+q[0,w)$ with distinct offsets $0\le r<q$. The $\alpha^r$ form a basis over $K_b$. Indeed at each quadratic step use the basis $1,\alpha^{2^i}$, and at every trivial step use just the prescribed nonzero scalar. Multiplication along the tower gives the basis. Even prescribing a fixed bit as a function of the earlier lower bits works, by choosing the subsequent basis separately in each branch.

For $\beta=\alpha^q$ the log measure is exactly

~~~math
                       H(\beta)=qH/g=LH .                            \tag{2}
~~~

This follows by counting each conjugate $g$ times before removing repetitions. An integral relation on the slice at $\alpha$ splits into separate relations at $\beta$ on the $g$ progressions, by basis independence. Thus the native kernel is the orthogonal direct sum of $g$ identical copies of the width-$`w`$ kernel at $\beta$. Its greatest-rank minimizer is the direct sum of the corresponding minimizers. For example, inclusion gives one direction. Conversely the kernel projected off the direct sum has every positive-rank sublattice of determinant strictly above $e^{t r'}$ at rank $r'$, by taking the kernel and image of projection to successive summands and multiplying their determinant bounds. This proves the other direction.

If any degree-two bits have already been fixed, all degree-one bits have been fixed. The available powers are a subset of a basis over $K_j$, so the native kernel is zero. This gives (1) at once in that case.

## The two bounds

On a progression the log determinant of any rank-$`r'`$ lattice of relations is at least $r' LH$. Indeed triangularize an integral basis by highest nonzero position. Gram–Schmidt in increasing order of these positions preserves the nonzero integral leading coefficient and divisibility over the reals by the minimal polynomial of $\beta$. Each residual norm is at least $e^{LH}$ by Jensen and Parseval. Hence

~~~math
                  B_u(I)\ge m\min(u,LH)=\min(mu,nH).
~~~

The largest atom comparison gives the second part of (1).

For the coefficient one in the first part, if $w=1$ the native kernel is zero. Otherwise $w$ is even. Test the minimizer on a single progression of length $w/2$ at $\lambda$. If zero, the union of the first halves has cost $\lambda m/2$ by the same splitting, so the largest atom comparison there gives $\ln Y(I)\ge\lambda m/96$. If nonzero, its shifts cover all sites on every progression and lie in the minimizer there at length $w$. In detail the shorter minimizer uses both ends, since otherwise a shift into itself would contradict an extreme used position. The shifts fit by the variational inclusion. We also have $LH<\lambda$ by the strict Jensen bound for nonmonomial residuals.

We give the details of the [triangular rounding and projection estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) that matter for this mask. Reorder the sites by progression. Take the orthogonal projection $P$ in orthonormal coordinates off the minimizing lattice at $\lambda$, with $D$ rows. Then $P$ is block diagonal. Every column has squared norm at most $2\lambda$ by the rank-one quotient estimate on an active coordinate. For each progression take the lower triangular coefficient matrix of the series

~~~math
       \prod_{|\gamma|<1}
                 \frac{1-z/\gamma}{1-\bar\gamma z}
~~~

over the contracting conjugates of $\beta$, truncated to $w$ positions. Write $C$ for their direct sum, $`F=(PCC^*P^*)^{1/2}`$ and $U=F^{-1}PC$. By (3)–(4) in the linked proof applied in each block,

~~~math
        \det F=e^{-(m-D)LH},\qquad
        \|Ue_i\|\le5\sqrt\lambda,\qquad
        \|(C-1)e_i\|^2\le3\lambda .
~~~

Every block relation vanishes at $\beta$, which is exactly the divisibility used there. The [matrix rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) applied with auxiliary rows $U/(40\sqrt\lambda)$ puts the image of the input cube $[-1/32,1/32]^m$ within one common error parallelepiped of the projected signs, of volume

~~~math
                (4080\sqrt\lambda)^D e^{-(m-D)LH}.
~~~

Crucially, take residues by the **whole** projected modular kernel $P\Lambda_I$. All its nonzero sublattices have determinant at least one by the optimizer property. The [projected cube estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues) therefore leaves volume at least $400^{-D}$. Signs with the same reading agree in this quotient, and their number of readings is $Y(I)$ since $p$ is odd. Comparing the two volumes gives

~~~math
       \ln Y(I)\ge(m-D)LH+D\ln(1/(400\cdot4080\sqrt\lambda))
                         \ge mLH=nH .
~~~

This proves (1). Multiplying separate modular support sizes would be unjustified. Only the real projection and its rounding matrix have been split.

## Only cyclic rotations are needed

For the support bound one can replace the permutation by **one cyclic rotation** of the ordinary order $0,1,\ldots,j-1$ from the least significant bit. The bounds in this version are

~~~math
 \boxed{\displaystyle
   \ln Y(I)\ge\min\{nH_{n-1},\,cm/2\},\qquad
   -\ln\max_y\Pr\left(\sum_{i\in I}b_i x^i=y\right)
                \ge \tfrac1{48}\min\{nH_{n-1},\,um/2\}.}               \tag{2a}
~~~

The coefficient on $nH_{n-1}$ stays one. In particular no field computation is needed to test the conclusion. There are just $j$ possible starting bits.

In the nonzero minimizer case let $G=[K_0:K_j]=2^v$. Here $v<j$ since the original degree is below $n$. We claim

~~~math
                   G/2\le [K_0:K_b]\le G \qquad(v\le b\le j).
~~~

Indeed let $2^h$ be the largest power of two for which the minimal polynomial of $\alpha$ has the form $P_0(T^{2^h})$. The first $h$ steps are quadratic by irreducibility, and $\delta=\alpha^{2^h}$ has no conjugate $-\delta$ by maximality. Thus $[K_h:K_j]\le2$ by the [power-of-two degree bound (3)](../2026-12-18/a-squared-logarithm-degree-bound-at-the-original-multiplier.md#field-degrees-along-the-powers-of-two). Briefly, over $\mathbb Q(\delta^{2^s})$ the Galois group on the $2^s$-th roots acts on the indices as $i\mapsto ai+b'$ modulo $2^s$ with $a$ odd, indexing $\delta$ by zero. If $a=1\bmod4$ and $b'\ne0\bmod 2^s$, iteration $2^{s-1-\nu_2(b')}$ times takes zero to $2^{s-1}$, since the geometric sum of $2^k$ terms has valuation $k$ by successive doubling. That would yield the excluded conjugate. The subgroup with $a=1\bmod4$ has index at most two for $s\ge2$, and $s=1$ is immediate. It follows that $h\le v\le h+1$, proving the claim.

Start the rotation at bit $v$. It suffices to assign zeros since the other slices are translates in the exponent. Before wrapping, at depth $a\le j-v$, put $b=v+a$ and $q=2^b$. The slice consists of the first $G$ offsets in every block of $q$ positions. Use just the first $g=[K_0:K_b]$ offsets in each block. These give a power basis over $K_b$ by definition of the degree. The smaller set has $m'=gn/q\ge m/2$ sites. Its progression multiplier has log measure $qH/g$, so

~~~math
                      m'\cdot qH/g=nH .
~~~

The splitting and two estimates above apply with $m'$ sites, $g$ progressions and $q/g$ in place of $L$. Restoring the omitted sites cannot decrease support or increase peak probability, proving (2a).

After wrapping, every available power is a member of $1,\alpha,\ldots,\alpha^{G-1}$, a basis over $K_j$. Thus there is no native relation, as required. This proves (2a) at every depth.

## Many positions with no signed relation

There is a depth at which **each** slice has at least $m/2000$ positions with all their binary sums different, where

~~~math
                m\ge n\min(1,H_{n-1}/(2u)).
~~~

Take the least $a\le j$ with $2^a H_{n-1}\ge u$, using $a=j$ if there is none. In the latter case the slices are singletons. Otherwise (1) gives $\ln Y(I)\ge um/48$. For the largest size $r$ of a dissociated set in the slice, the [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives $Y(I)\le\sum_{i=0}^r\binom mi$. Indeed retain the lexicographically first binary representative of each value. Any shattered set must be dissociated, since otherwise the later of two colliding patterns can always be replaced. If $r<m/2000$, the log of the binomial sum is at most $m(1+\ln2000)/2000<um/48$, a contradiction.

For example at an arbitrary odd prime of bit length $N$, and order at least $N$, take the largest dyadic prefix $n\le N$. The full list then contains a dissociated subset of size at least

~~~math
                   \frac N{4000}\min(1,H_{N-1}/(2u)).
~~~

There is no loss of a factor $\ln(1/H_{N-1})$ here. The argument uses the support estimate on a smaller set whose size has already been adjusted to the exponent.

## A finite integer statistic

Now restrict to $2^{n-1}<p<2^n$, still with $n=2^j$, and put

~~~math
       \tau=2^{-54}\ln2\lt c/2,\qquad \tau_j=\tau(1-1/j)\qquad(j\ge2).
~~~

A set of $m$ sites passes if $\ln Y(I)\ge m\tau_j$. This uses just the integer comparison

~~~math
                       Y(I)^{2^{54}j}\ge 2^{(j-1)m}.
~~~

Define two integers between zero and $j$.

* $K_j^-$ is the least $a$ such that **at every eligible pair** there is some passing set of $n/2^a$ sites, chosen freely.
* $K_j^+$ is the least $a$ such that **at every eligible pair** there is a **cyclic rotation** of the address bits for which all slices at every depth from $a$ through $j$ pass.

Both exist by using singletons. For each rotation and depth it suffices to test the assignment of all zeros. Any other fixed assignment translates the exponents by a common integer, multiplying every reading by a nonzero scalar.

Define the comparison integers

~~~math
       d_j=\min\{a\ge0:2^a H_{2^j-1}\ge\tau_j\}.
~~~

They are nondecreasing. The [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives $H_{2^j-1}\gg j^{-3}$, hence $d_j=O(\ln j)$. With $l_j=\lceil 9\log_2 j\rceil$, for all sufficiently large $j$ we have

~~~math
                \boxed{d_{j-l_j}\le K_j^-\le K_j^+\le d_j.}          \tag{3}
~~~

The upper bound is (2a). For the lower bound suppose $a<d_{j-l_j}$. Choose a unit attaining $h=H_{2^{j-l_j}-1}$ in degree $D<n/j^9$. Then $2^a h<\tau_{j-l_j}$. The [uniform prime root estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) gives a reducing root at some eligible pair, since $D\ln n=o(n)$ and $h<\tau$. The whole word there has

~~~math
                 \ln Y([0,n))\le nh+O(D\ln n).
~~~

Indeed scale the coordinate at each conjugate $\gamma$ by $\max(1,|\gamma|)^{-(n-1)}$. Native sums have all scaled coordinates bounded by $n$, and any two distinct ones differ in some scaled coordinate by at least $e^{-(n-1)h/D}$ by the integral norm. Packing intervals and complex disks gives the estimate, and reduction can only decrease the count.

Since $2^a\le O(j^3)$ by the degree bound,

~~~math
    \frac{\ln Y([0,n))}{n/2^a}
       \le 2^a h+O(j^{-5})<\tau_j
~~~

for large $j$, using $\tau_j-\tau_{j-l_j}\ge\tau l_j/j^2$. No mask of that size passes at this pair. This proves (3). The small drift of the threshold was chosen to absorb the packing error even when a measure lies extremely close to a test value.

## A quarter jump between two Abel means

At each $j\ge2$ choose **any** $K_j\in[K_j^-,K_j^+]$ and form

~~~math
        A(z)=(1-z)\sum_{j\ge2}K_j z^j,\qquad 0\lt z<1.
~~~

Write $H_\infty=\inf_l H_l$. We have the following dichotomy.

* If $H_\infty>0$, the coefficients $K_j$ eventually equal the least nonnegative integer $a$ with $2^a H_\infty\ge\tau$. Thus $A$ is a polynomial and $A(z)-A(z^2)\to0$.
* If $H_\infty=0$, then

~~~math
                    \boxed{\displaystyle
        \limsup_{z\uparrow1}\big(A(z)-A(z^2)\big)\ge\tfrac14.}          \tag{4}
~~~

Consequently any strict upper bound below $1/4$ on this limsup would prove the gap. One need not bound the size of $A$ first. The two radii may also be restricted to $z=2^{-1/k}$ and $z^2$ for positive integers $k$.

To prove this, put $d_0=d_1=0$, $\Delta_i=d_i-d_{i-1}$ for $i\ge1$. Let $D(z)=(1-z)\sum_{j\ge2}d_j z^j=\sum_{i\ge2}\Delta_i z^i$. All $\Delta_i$ are nonnegative integers. For $z=e^{-t}$, (3) yields

~~~math
             0\le D(z)-A(z)\ll t\ln^2(1/t)                          \tag{5}
~~~

as $t\downarrow0$. In fact the upper bound $K_j^+\le d_j$ holds at every $j$ by (2a) or the singleton test. Cut at $M=\lceil t^{-2}\rceil$, with a negligible tail since $d_j=O(\ln j)$. Apart from finitely many initial terms, the unweighted sum of the differences through $M$ is at most $l_M d_M$, since each increase is charged at most $l_M$ times. Multiply by $1-z\le t$.

If $H_\infty>0$, monotonicity and the threshold from below give the stated eventual value for $d_j$ even in case of equality. Use (3) to conclude. Otherwise there are arbitrarily large $k$ with $\Delta_k\ge1$. At $z=2^{-1/k}$,

~~~math
       D(z)-D(z^2)=\sum_{i\ge2}\Delta_i z^i(1-z^i)
                       \ge z^k(1-z^k)=1/4 .
~~~

Now use (5) at both radii. This proves (4) without any regular variation assumption. The same proof with $A(z)-A(z^b)$ for fixed $b>1$ gives $(1-1/b)b^{-1/(b-1)}$ in place of $1/4$, by choosing $z^k=b^{-1/(b-1)}$.

### A version using just one bit of comparison

Put $E_j=1$ if $K_{2j}^- > K_j^+$, and zero otherwise. In the positive-gap case $E_j$ eventually vanishes. In the zero-gap case, at every sufficiently large jump index $k$ above, (3) gives

~~~math
      E_j=1\qquad
       \left(\left\lceil(k+l_{2k})/2\right\rceil\le j\lt k\right).
~~~

Indeed $2j-l_{2j}\ge k$ there. Thus the upper density of these comparisons is at least $1/2$, and their normalized Abel mean has limsup at least $1/4$ by taking $z=4^{-1/k}$ and summing the geometric weights on this interval. Even a proof that these comparisons hold on a set of upper density strictly less than $1/2$ would suffice. No such upper bound is obtained here.

## Almost all comparisons at shorter intervals

There is an unconditional estimate if the later test uses at most a polynomial in $\log_2 n$ times the earlier width. Put $s_j=\lceil20\log_2 j\rceil$. Mark an index when

~~~math
                          K_{j+s_j}^- > K_j^+.                         \tag{6}
~~~

The two widths are $n$ and a number between $n(\log_2 n)^{20}$ and $2n(\log_2 n)^{20}$. Then

1. At most $O((\ln J)^2)$ indices through $J$ are marked.
2. If the gap is zero, there are arbitrarily large $k$ for which **every** index in $[k-\lfloor10\log_2 k\rfloor,k)$ is marked.
3. If the gap is positive, only finitely many indices are marked.

For the first assertion, (3) charges each large marked $j$ to some jump of $d$ in $(j-l_j,j+s_j]$. Up to $J$ there are at most $d_{J+s_J}=O(\ln J)$ such jumps. Each can be charged at most $l_J+s_J$ times. For the second, use any large jump at $k$. Throughout the stated interval $j+s_j-l_{j+s_j}\ge k$ since $s_j-l_{j+s_j}=(11+o(1))\log_2 k$. Hence $K_{j+s_j}^-\ge d_k>d_j\ge K_j^+$. The last assertion follows from eventual constancy.

The estimate also holds if both sides of (6) are replaced by the corresponding rotation tests $K^+$. For that version there are at most $j(j+1)$ masks to test per pair at the first width. Thus it suffices to rule out these consecutive runs for the rotation tests. The unconditional count controls the total number of marked indices and leaves their possible concentration unresolved.
