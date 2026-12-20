# The exact Abel threshold at a fixed number of positions per dimension

Fix any sufficiently large integer $T$. For integers $k$ tending to infinity take

~~~math
       n=k^4,\qquad s=Tk,\qquad
       m=\frac{\exp((n\ln2)/k-\theta)}{\ln k}
~~~

with $\theta$ a fixed real parameter. Use an $n$-bit prime $p$ and an element $x$ of order at least $n$ modulo $p$. Let $A$ be the binary subset sums of **only the first $s$ powers**. Test whether

~~~math
          \boxed{\displaystyle
           \sum_{j\ge1}(j/m)e^{-j/m}
                     \ln\frac{|(j+1)A|}{|jA|}\ \ge\ k-\frac12 .}      \tag{1}
~~~

This is a finite test since $jA$ eventually fills the prime cycle. Write $\Theta(T)$ for the infimum of the $\theta$ for which some input passes (1) for infinitely many $k$.

## The formula

For a nontorsion algebraic unit $\alpha$ of degree $d$ let $v_j$ be the integer column of $\alpha^j$ in the basis $1,\ldots,\alpha^{d-1}$. Define the positive integer

~~~math
     Z_\alpha(w)=
         \sum_{0\le j_1<\dots\lt j_d\lt w}
                   |\det(v_{j_1},\ldots,v_{j_d})| .
~~~

It is the volume of $\sum_{j<w}[0,v_j]$ in the normalization giving the power basis covolume one. Then

~~~math
   \boxed{\displaystyle
          \Theta(T)=\inf_\alpha\frac1d\ln Z_\alpha(Td),\qquad
          \lim_{T\to\infty}\frac{\Theta(T)}T=h,}                      \tag{2}
~~~

where $h$ is the infimum of log Mahler measures of nontorsion algebraic units. In particular, with absolute $c>0$ for sufficiently large $T$,

~~~math
                \Theta(T)\ge c T^{1/4}(\ln T)^{3/4}.                   \tag{3}
~~~

Thus a sufficient and necessary improvement is $\Theta(T)\ge c_0 T$ along an unbounded sequence of $T$ for some absolute $c_0>0$. Nothing in (2) assumes that the infimum at a given $T$ is attained or that one can put a fixed upper bound on $d$. We prove the two strict sides of the threshold, leaving the endpoint convention immaterial.

## What is forced by a passing input

Use the [lattice and projection estimates (2)–(3)](charging-the-original-binary-support-to-an-abel-average-without-logarithmic-loss.md#the-lattice-used-for-all-the-counts) with $L=\ln m$, $t=L-10\ln L$, $D=\ln p/L\sim k$ and word length $s$. Write $M$ for the minimizing lattice, $r$ for its codimension, $K$ for the projected cube, $U$ for projected volume modulo the projected lattice, and $N(z)$ for its point count in $zK$. Since $rt\le\ln p$, we have $r\le k$ eventually, as $t=k^3\ln2-O_\theta(\ln k)$. The upper bound on the Abel sum and (1) give $r\ge k$ by integrality. Thus $r=k$ and

~~~math
                         \ln\det M=O_\theta(k\ln k).                 \tag{4}
~~~

We will need the more accurate estimate

~~~math
              \ln\det M+\ln\mathop{\mathrm{vol}}K
                               \le k\theta+o(k).                      \tag{5}
~~~

Here the allowed Abel deficit from $r$ is $1/2$, so use $\ln k$ in place of $\ln L$ in the [long interval and multiplicity argument](charging-the-original-binary-support-to-an-abel-average-without-logarithmic-loss.md#a-long-interval-with-small-deficit). Specifically set

~~~math
       u=\lceil m/\sqrt k\rceil,\qquad
       v=\lfloor m(\ln k-3\ln\ln k)\rfloor .
~~~

The Abel weights on $[u,v)$ are at least $(\ln k)^3/k$. Subtracting this amount there as in that argument gives $k\ln(v/u)-\ln(U(v)/U(u))=O(k/(\ln k)^3)$. Hence $\ln(N(6m)/N(2u))=O(k/\ln k)$. Use the packing inequality at successive ratios $4u/m\le k^{-2/5}$, now for 100 steps. Since $L\sim k^3\ln2$, this reaches below $m/L^{12}$ and the same stable Gaussian bound gives $\ln N(m)=O(k/\ln k)$. Therefore

~~~math
       \ln p\ge\ln|vA|\ge
            \ln\det M+k\ln v+\ln\mathop{\mathrm{vol}}K-o(k).
~~~

As $\ln v=(n\ln2)/k-\theta+o(1)$, this proves (5).

## The dimension forces a single irreducible polynomial

At every shorter width use the same $t$. The [monotonicity and padding argument](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime) says the costs are nondecreasing in width and the minimizing spans enter the next span under both zero paddings. Thus all codimensions are at most $k$ by the cost bound. From width $k+1$ onward the spans are nonzero and their dimensions increase by at least one at each step, so the codimensions are nonincreasing. Since the final value is $k$, each of these codimensions equals $k$.

All these lattices are primitive in the integer points, since their index in their integer saturation divides $p$ while the cost is strictly below $\ln p$. Let $F$ be the primitive generator at width $k+1$, viewed as a polynomial. It vanishes at $x$, and by (4) and cost monotonicity $`\ln\|F\|_2=O_\theta(k\ln k)`$. Some primitive irreducible factor $P$ vanishes at $x$ since $p$ is prime. It has degree $e\le k$, and by Jensen and the elementary coefficient bounds,

~~~math
              \|P\|_2\le 2^k M(P)\le 2^k M(F)\le 2^k\|F\|_2 .
~~~

If $e<k$, the first $s-e$ shifts of $P$ cost at most $et+O_{T,\theta}(k^2\ln k)<kt$, which is impossible. Thus $P=\pm F$ has degree $k$. Padding and primitivity now show $M$ is exactly the lattice generated by the first $s-k$ shifts of $F$. Indeed they span it over the reals by dimension, and every integral polynomial in their span is an integer multiple of $F$ in $\mathbb Z[X]$ by Gauss's lemma.

The polynomial cannot be cyclotomic. Its order would be at least $n=k^4$ since $x$ has order at least $n$, while $\varphi(l)\ge\sqrt{l/2}$ by multiplying the prime-power bounds. If either extreme coefficient has absolute value at least two, then $\ln M(F)\ge\ln2$. The constant term is nonzero by irreducibility and $x\ne0$. Each successive orthogonal length in the shift basis is at least $M(F)$ by Jensen and Parseval. In this case (5) and $`\mathop{\mathrm{vol}}K\ge1`$ give

~~~math
                          \theta\ge (T-1)\ln2-o(1).                   \tag{6}
~~~

For the unit case, write $\alpha$ for a root of $F$. The map taking coefficient vectors to power-basis coordinates annihilates the span of $M$ and takes the projected integer lattice onto $\mathbb Z^k$ bijectively. The latter image has covolume one and the projected lattice has covolume $1/\det M$. Therefore

~~~math
                  Z_\alpha(Tk)=(\det M)\mathop{\mathrm{vol}}K .           \tag{7}
~~~

By (5) this gives the required lower bound for $\theta$ along these inputs. The nonunit bound (6) is more than enough for sufficiently large $T$. For a fixed unit of log measure $H<\ln2$, embedding estimates below give $d^{-1}\ln Z_\alpha(Td)\le TH+O_\alpha(\ln T)$, strictly below $(T-1)\ln2$ eventually.
## Keeping almost all readings is enough

For the opposite direction fix any nontorsion unit $\alpha$ of degree $d$ with minimal polynomial $P$ such that

~~~math
                d^{-1}\ln Z_\alpha(Td)<\theta .
~~~

Let $q$ run through sufficiently large primes, $k=dq$ and $\gamma^q=\alpha$. By the [radical and prime selection argument](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree), $P(X^q)$ is irreducible and a positive proportion of the $n$-bit primes have a reduction to a multiplier of order at least $n$. More explicitly a fixed nontorsion unit is no $`q`$th power in its own field for all large primes $q$, by finite generation of the unit group. The relative norm forces degree $q$. Use primes splitting completely in the fixed normal closure for $\alpha$, excluding $p\equiv1\bmod q$ and primes dividing norms of $\alpha^i-1$ for $1\le i<n$. The former exclusion has relative density $O(1/q)$ by the bound in that argument, and the latter costs $O_\alpha(n^2)$ primes. At every remaining prime take any one such reduction of $\gamma$.

Let $C_j$ be the number of distinct algebraic readings on $s$ sites at $\gamma$ with digits $0,\ldots,j$. The word splits into $q$ independent residue classes of exponents modulo $q$, each of length $Td$. In particular

~~~math
             C_j\le (j+1)^k Z_\alpha(Td)^q .                          \tag{8}
~~~

In one class translate the half-open unit cube in power-basis coordinates by each integer reading. The translates are disjoint and lie in the digit zonotope of real cap $j+1$ since the first $d$ columns are the basis.

Set $B=\lceil m(\ln k+3\ln\ln k)\rceil$. We have $\ln C_B\le n\ln2-c k$ for some $c>0$ eventually by (8). Every difference of distinct readings through this cap has nonzero integral norm with log absolute value $O_{T,\alpha,\theta}(n)$. Indeed at each embedding the difference has modulus at most $Bs$ times $\max(1,|\gamma_i|^s)$, and $k\ln(Bs)+s\ln M(P)=O(n)$. Thus each pair can coincide modulo only $O(1)$ of the eligible primes. The number of eligible primes is $\gg_\alpha 2^n/n$.

At each $j\le B$ write $E_j(p)=\ln(C_j/|jA|)\ge0$. Taking expectation over those primes gives

~~~math
     \mathbb E_p\frac{C_j-|jA|}{C_j}
            \ll n C_j/2^n\ll n e^{-ck},
              \qquad \mathbb E_p E_j(p)\ll n^2 e^{-ck}.               \tag{9}
~~~

The first inequality charges each lost reading to a colliding pair. For the second, on losing at most half the readings use twice the lost fraction, and otherwise use $\ln C_j=O(n)$ and Markov's inequality. This avoids requiring preservation of the entire difference set, whose volume could have an additional factor $2^k$.

Write $a_j=(j/m)e^{-j/m}$. In the sum over $1\le j<B$ the difference between the prime and algebraic Abel sums is $\sum_j a_j(E_j-E_{j+1})$. After summation by parts the absolute sum of its coefficients on the $E_j$ is bounded by two by unimodality. Thus (9) gives a prime where this difference has magnitude $o(1)$, despite the exponentially many caps.

The [free rank dilation inequality (11)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree) gives

~~~math
          \ln(C_{j+1}/C_j)\ge k\ln(1+1/(j+1))\ge k/(j+2).
~~~

Hence the algebraic partial sum is at least

~~~math
      \frac{k}{m}\sum_{j=1}^{B-1}e^{-j/m}\frac{j}{j+2}
            \ge k-O\left(k e^{-B/m}+\frac{k\ln B}{m}\right)
            = k-o(1).
~~~

All other terms at the prime are nonnegative. This proves (1) on a sequence of inputs, giving the reverse inequality in (2).

## The slope at infinity

For a monic unit polynomial $P$ of degree $d$, write $T_P(l)$ for the Euclidean volume of its first $l$ shifts as coefficient vectors. Identity (7) applies to the algebraic kernel at width $Td$ and yields

~~~math
               Z_\alpha(Td)\ge T_P((T-1)d)
                                  \ge M(P)^{(T-1)d}.
~~~

The [degree-uniform fourth-root theorem (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applied to the same shifts gives (3). For a fixed $\alpha$, in real and complex embedding coordinates the radius in each embedding is at most $Td\max(1,|\alpha_i|^{Td})$. Taking volume, counting complex coordinates with real dimension two, yields

~~~math
               \ln Z_\alpha(Td)\le Td\ln M(P)+O_\alpha(\ln T).
~~~

Thus $\liminf\Theta(T)/T\ge h$ and the upper limit is at most the log measure of each fixed unit. This proves (2). A linear lower bound with a uniform coefficient is still open.
