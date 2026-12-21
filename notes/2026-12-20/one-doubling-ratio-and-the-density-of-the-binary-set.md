# One doubling ratio and the density of the binary set

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $L\ge68$ an integer, $m=Ln$ and $`\mathop{\mathrm{ord}}_p(x)\ge m`$. In $\mathbb F_p$ put

~~~math
          A=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:
                                   \epsilon_i\in\{0,1\}\right\},
        \quad g=\log_2\frac{|A+A|}{|A|},
        \quad B=\log_2\frac{p}{|A|}.
~~~

We use only two counts at the same length. The [one-step question](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#one-step-detects-the-threshold) asks whether $g$ must go to infinity when $B$ does, for some fixed $L$. Here is an unconditional restriction on how it could fail.

## The finite inverse from doubling

**Theorem.** There are absolute constants $C,C_1$ such that if

~~~math
                       B>C(1+g)\log_2(2+g),                            \tag{1}
~~~

then some monic irreducible nontorsion unit polynomial $P$ reducing to zero at $x$ satisfies

~~~math
       \boxed{\displaystyle
              d=\deg P\le C_1 g,\qquad
              h=\ln M(P)<(\ln p)/m<(\ln2)/L.}                         \tag{2}
~~~

Moreover, at any root $\beta$ of this $P$, **all** equalities among words of length $m$ with digits between zero and $\lfloor 2^{B/(2d)}\rfloor$ are exactly the equalities at $x$ modulo $p$. For every sufficiently large $n$ the degree also satisfies

~~~math
          \boxed{\displaystyle
                 g\ge d-o(1) \quad\text{if }g\le n^{1/3}.}             \tag{3}
~~~

The error tends to zero uniformly over the indicated inputs. In particular for any fixed real $K\ge1$, along every sequence with $|A|/p\to0$ and $|2A|\le K|A|$, all sufficiently late multipliers come from a fixed finite collection of polynomials of degree at most $\lfloor\log_2 K\rfloor$. Finiteness follows from $M(P)<2$ and the coefficient bounds.

### Why the density condition involves logarithms of the doubling ratio

For any binary subset-sum set $A$ in an abelian group where doubling is invertible, let $sA$ denote the sum of $s$ copies and $2\cdot X$ scalar multiplication of a set. For every integer $s\ge1$ we have the digit identity

~~~math
                       (2s+1)A=A+2\cdot(sA).
~~~

Each digit uses one bit for parity. The set $-A$ is a translate of $A$. The Ruzsa triangle inequality with intermediate set $2\cdot A$ therefore gives

~~~math
                  |(2s+1)A|\ |A|\le |3A|\ |(s+1)A|.
~~~

Indeed $|A-2\cdot A|=|3A|$ and $|2\cdot A+2\cdot(sA)|=|(s+1)A|$. For completeness, $|U-V||W|\le |U-W||W-V|$ follows by fixing a pair $u,v$ for each difference and sending that difference and $w$ to $(u-w,w-v)$.

Also $|3A|\le 2^{3g}|A|$. To see it choose a nonempty $X\subseteq A$ minimizing $r=|X+A|/|X|\le2^g$. Then $|X+A+Y|\le r|X+Y|$ for every finite $Y$. Adjoin the translates $X+y$ successively. If the overlap with earlier translates is $Z+y$ with $Z\subseteq X$, the new contribution after adding $A$ is at most $|X+A|-|Z+A|\le r(|X|-|Z|)$. This proves the claim by summation. Iterate three times and use that $X+3A$ contains a translate of $3A$.

Starting at $2A$ and taking $s=2^{j-1}$ at the successive steps proves

~~~math
       \boxed{\displaystyle
           \log_2\frac{|(2^j+1)A|}{|A|}\le(3j+1)g
                                    \qquad(j\ge0).}                    \tag{4}
~~~

In particular exponentially many copies cost at most linearly many factors of the original doubling ratio.

### Getting the degree from one character

Take $j=\lceil 100\log_2(2+g)\rceil$ and $q=2^j+1$. By (4) and (1), with $C$ sufficiently large, $qA$ is proper. Put $G=\log_2(|qA|/|A|)$ so $G\le(3j+1)g$. Use [the character and lifting bounds (3)–(5)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set) at this $q$, with

~~~math
        J=\left\lfloor\frac{q}{10^4(1+\lceil G\rceil)^2}\right\rfloor,
                   \qquad a=\lfloor(J+1)/2\rfloor .
~~~

Then $J\ge8$ and $\log_2 a-1\ge j/2$. Indeed $1+\lceil G\rceil\le 5j(2+g)$ and $j\ge100$, so the loss in the logarithm from the denominator and rounding is at most $\log_2(8\cdot10^4)+2\log_2(5j)+2j/100\le j/2$.

This proves (2) with $C_1=7$ since $d\le D\le G/(\log_2 a-1)\le7g$. It also gives $w\ge m-D$, $w\ge m/2$, $w\ge d$ and equality of the ordinary binary counts at $x$ and $\beta$ at length $w$. The remaining issue is that this exact lift could have lost up to $D$ positions.

### Recovering all the positions and a larger alphabet

For each conjugate $\gamma$ of $\beta$ put $r_\gamma=|\ln|\gamma||$, with $1/0=\infty$, and write

~~~math
                V_j=e^{jh}\prod_\gamma\min(j,1/r_\gamma).
~~~

By the [uniform binary bound (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) at $w$,

~~~math
               V_m\le e^{Dh}2^d V_w\le e^{Dh}2^d(C_2d)^{2d}|A|.
~~~

For any nonzero difference at $\beta$ of two words with digits between zero and $t$, geometric summation in each embedding bounds the absolute norm by $(C_3 t)^d V_m$. Hence for $\log_2 t\le B/(2d)$ this norm is at most

~~~math
                 2^{B/2+O((1+g)\log_2(2+g))}|A|\lt p
~~~

by increasing the absolute $C$ in (1). It cannot disappear in reduction. The converse follows directly from $P(x)=0$. In particular this applies with $t=2$ by (1) and $d\le7g$. This proves the assertion about all the positions.

## Removing the factor seven at small doubling

Let $U$ be the native binary set at $\beta$ in $\mathcal O=\mathbb Z[\beta]$. We have just proved $|A|=|U|$ and $|2A|=|2U|$. We will find a lattice basis in which all coordinate projections deleting one coordinate have size $o(|U|/d)$. This gives (3) by a discrete volume comparison.

### A basis of short translations

Work in the real embedding space with one plane per complex pair. For the radii

~~~math
             R_\gamma=\max(1,|\gamma|)^m\min(m,1/r_\gamma)
~~~

we have $\prod_\gamma R_\gamma=V_m$, counting both members of each pair. The set $U$ lies in the box of these radii multiplied by an absolute constant by geometric summation. Its size is at least $(C_2d)^{-2d}V_m$. Every box of the same radii times a fixed constant contains at most $C_4^d V_m$ points of $\mathcal O$ by packing at separation one in the maximum embedding norm.

The covolume of $\mathcal O$ is at most $d^{d/2}e^{dh}$ by Hadamard on the power basis, since each row of the complex Vandermonde matrix has length at most $\sqrt d\max(1,|\gamma|)^{d-1}$. Passing to real coordinates can only decrease its absolute determinant. By Minkowski's convex body theorem there is a nonzero $y\in\mathcal O$ with

~~~math
                    |\sigma_\gamma y|
            \le C_5\sqrt d\, V_m^{-1/d}R_\gamma
                          \max(1,|\gamma|)^{-d}
~~~

for each embedding $\sigma_\gamma$ sending $\beta$ to $\gamma$. Indeed the volume of this box is at least $(C_5\sqrt d)^d e^{-dh}$, enough for large absolute $C_5$ since $h<1$. The final factor allows all $d$ independent vectors $y,\beta y,\ldots,\beta^{d-1}y$ to have radii at most $`C_5\sqrt d\,V_m^{-1/d}R_\gamma`$.

There is an integral basis $v_1,\ldots,v_d$ within $d$ times these bounds. In the increasing flag spanned by the independent vectors, the lattice on each subspace modulo the preceding lattice is infinite cyclic. Lift a generator. Its coefficient on the last independent vector has magnitude at most one since that vector is itself integral. Subtract integral multiples of the preceding independent vectors to make the remaining coefficients at most $1/2$ in magnitude. The resulting lifts form the required basis.

Let $\pi_i$ forget coordinate $i$ in this basis. Choose one representative in $U$ of each point of $\pi_i U$. Add to it $j v_i$ for all integers $0\le j\le V_m^{1/d}/(C_5d^{3/2})$. These points are distinct and stay in a box with radii at most a fixed constant times $R_\gamma$. Packing and the lower bound on $|U|$ show

~~~math
            \sum_{i=1}^d\frac{|\pi_i U|}{|U|}
                  \le \exp\big(O(d\ln(2d))-mh/d\big).                  \tag{5}
~~~

Under $g\le n^{1/3}$ this tends to zero uniformly. Indeed $d\le7n^{1/3}$ and the [degree-dependent measure bound](https://arxiv.org/pdf/1211.3110#page=2) gives $h\gg 1/\ln^3(2d)$, including bounded degrees by finiteness. Thus $mh/d\gg n^{2/3}/\ln^3(2n)$.

### Coordinate compression

In the integer coordinates just constructed, compress each fiber parallel to the first coordinate to an initial interval starting at zero of the same size. Continue along the other coordinates. Compressing in one direction preserves downward closure already attained in earlier directions, since inclusions between parallel fibers are preserved by replacing sets by initial intervals. At the end we have a down-set $U'$ in the nonnegative orthant, of size $|U|$.

Compression does not increase the doubling count. At each projected sum, the original fiber contains a sum of two nonempty fibers of sizes $a,b$ for each contributing pair. It has at least the maximum of $a+b-1$ over these pairs, precisely the new size. Compression also does not increase any $|\pi_i U|$. In its own direction the projection is unchanged. For another direction the relevant unions of parallel fibers become nested intervals of size at most the old union size.

There are at least $|U|-\sum_i|\pi_i U|$ points $u$ of $U'$ with every coordinate positive. All $2^d$ sums $2u-\epsilon$ with $`\epsilon\in\{0,1\}^d`$ belong to $2U'$ by downward closure. They are distinct across these points and choices by reduction modulo two. It follows that

~~~math
              |2U|\ge |2U'|\ge
                    2^d\left(|U|-\sum_i|\pi_i U|\right).
~~~

This proves (3) by (5). In particular the loss in the **logarithm** of the doubling count tends to zero even at growing degrees in the stated range.

## A bound at every prime and the open uniform step

Write $d_L$ for the least degree of a nontorsion unit of measure below $2^{1/L}$, with infinity for an empty class. Equations (1)–(2) show unconditionally, for $B\ge1$,

~~~math
              \boxed{\displaystyle
                     g\gg \min\{d_L,B/\log_2(2+B)\}.}                 \tag{6}
~~~

Indeed $g\le B$, while $g$ is bounded below by a positive constant when $B\ge1$ by Cauchy–Davenport and $|A|\ge2$. Outside (1) rearrange its reverse. Inside (1) use $d_L\le7g$.

For example, for any $\delta>0$ and all sufficiently large $B$ in terms of $\delta$, at every eligible input we have

~~~math
      L\ge\left(\frac{4\ln2}{9}+\delta\right)
                \left(\frac{\ln B}{\ln\ln B}\right)^3
        \quad\Longrightarrow\quad
                  \frac{|2A|}{|A|}\ge 2^{c B/\log_2(2+B)}
~~~

for an absolute $c>0$. The degree bound with [Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) excludes degrees through $7B$ for large $B$ under the stated hypothesis. Alternatively (1) is impossible with $g$ large as soon as

~~~math
              L\ge\left(\frac{4\ln2}{9}+\delta\right)
                         \left(\frac{\ln g}{\ln\ln g}\right)^3 .
~~~

Here $g$ itself is a logarithm of the doubling ratio.

For any **fixed** $L$ the following conditions are equivalent.

1. Every nontorsion unit has measure at least $2^{1/L}$.
2. At all eligible inputs $B\le C(1+g)\log_2(2+g)$ for the absolute constant of (1).
3. Along every sequence of eligible inputs with $B\to\infty$, we have $g\to\infty$.

The first implication follows from (2) of the finite inverse and the second is immediate. For the last implication, a single unit below the threshold gives $B$ growing linearly in $n$ and $g$ bounded at a positive fraction of the primes of every sufficiently large bit length by [transfer at a fixed unit](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#finishing-the-proof-of-the-two-rates). Thus condition 3 already suffices if tested only at $B\ge n/f(n)$ for any fixed function $f(n)\to\infty$. The remaining problem is to prove that qualitative divergence for just one $L$.

## Recovering the first singular derivative from doubling

For a fixed $L$ let $G_L(n)$ be the minimum of $g$ over the eligible inputs at bit length $n$ with $B\ge\sqrt n$. Use $+\infty$ at an empty minimum. Let $d_L$ be as in (6). For all sufficiently large fixed $L$,

~~~math
   \boxed{\displaystyle
       d_L\le\liminf_n G_L(n)\le\limsup_n G_L(n)
                       \le (1+C_6 L^{-1/3})d_L.}                      \tag{7}
~~~

The lower bound follows by applying (1) and (3) on any bounded subsequence of minima. It includes $d_L=\infty$. For the upper bound with finite $d_L$ fix one unit of least degree below the threshold. At its reductions we have $B\ge\sqrt n$ eventually because the slack $\ln2-Lh$ is fixed and positive. Both counts transfer, and these inputs exist at every sufficiently large bit length by the prime ideal theorem in the normal closure. The [ordinary doubling bound for all signatures (4)](the-degree-cost-of-an-ordinary-binary-overlap.md#the-ordinary-doubling-constant-for-all-signatures) at this fixed unit gives

~~~math
               \limsup_n \frac{|2A|}{|A|}\le 2^{d_L}\exp(C_7 h^{1/3}d_L)
~~~

along the reductions, proving (7). Only the width limit is taken with the unit fixed.

Thus the lower and upper limits of one log doubling ratio estimate, with relative error tending to zero as $L$ grows, the index one above the [first divergent derivative](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#when-the-series-of-finite-maxima-is-a-polynomial) whenever that index is finite. The estimate does not assert that the two width limits agree.
