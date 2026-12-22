# Long binary shifts interleaved with powers of one generator

At an $n$-bit prime $p$, let $x$ generate $`\mathbb F_p^\times`$ and put

~~~math
 Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|Y|,\quad
 s=S/n,\quad \lambda=\ln p.
~~~

Use the [first separating shift](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#one-integer-to-bound)

~~~math
            a=\min\{1\le t\le n: |Y+2^tY|=|Y|^2\}.
~~~

If there is none the test below passes automatically. For integers $t,j$ let

~~~math
 Q(t,j)=\min\left\{k\ge2:
       \left|\sum_{i=0}^{k-1} (2^t x^j)^i Y\right|<|Y|^k\right\}.
~~~

Thus $Q(t,0)$ uses ordinary shifts of the binary positions. Allowing $j$ makes the $`i`$th row start at power $ij$ of the original generator before applying the binary shift.

## One collision at any long spacing

Uniform exponential growth of ordinary binary sums for multipliers of order at least the bit length is equivalent to the following condition. For some fixed $k\ge2$, at arbitrarily large bit lengths, at all but a vanishing fraction of primes of those lengths, every primitive root passes this test. When $a$ exists, find **one** pair of integers $t,j$ satisfying

~~~math
    a\le t,\qquad
    t(1+|j|)\max(t,1+|j|)\le p^{0.99},\qquad Q(t,j)\le k .             \tag{1}
~~~

In particular the search includes every $t$ from $a$ through $p^{0.495}$ when $j=0$, and all $`t,1+|j|\le p^{0.33}`$ when $t\ge a$. A more permissive test can accept the input if a collision occurs at any such pair, **or** at integer exponents

~~~math
    0=t_1\lt t_2<\cdots\lt t_k,\qquad t_{i+1}-t_i\ge a,\qquad j_1=0,
~~~

~~~math
   T=t_k,\qquad J=1+\max_i|j_i|,\qquad
                  (TJ)^{k-1}\max(T,J)\le p^{0.99},\qquad
          \left|\sum_{i=1}^k 2^{t_i} x^{j_i}Y\right|<|Y|^k .          \tag{2}
~~~

This test is also equivalent. In (2) one can allow **any** number of rows from two through $k$, with the corresponding exponent in the search bound. The forward implications use $k$ so large that $`|Y|^k>p`$ under uniform growth, and $t=a$, $j=0$.

## A simultaneous restriction under failure

Suppose growth fails. At every sufficiently large $n$ there are $2^{n-o(n)}$ primes with a primitive root of rate $s\to0$ at which $a$ exists. At the **same root** the following assertions hold uniformly for every fixed $\epsilon>0$, eventually.

For all $t\ge a$ and integers $j$, put $`J=1+|j|`$. Whenever $tJ\max(t,J)\le p^{1-\epsilon}$,

~~~math
        \boxed{\displaystyle
     Q(t,j)\ge
         \frac{\lambda-\ln(tJ\max(t,J))-o(\lambda)}{S} .}              \tag{3}
~~~

In particular $Q(t,j)\sim\lambda/S$ for **every** such pair with $t,J\le\exp(o(n))$. For $`1\le t<a`$ one has $Q(t,0)=2$. Thus the jump at $a$ persists through every subexponential range of larger spacings.

For the irregularly spaced rows in (2), dropping its last two inequalities and allowing any $k\ge2$, one has

~~~math
   k S+(k-1)\ln(TJ)+\ln\max(T,J)\le(1-\epsilon)\lambda
       \quad\Longrightarrow\quad
          \left|\sum_{i=1}^k2^{t_i}x^{j_i}Y\right|=|Y|^k .            \tag{4}
~~~

There is also an estimate beyond the ranges in (3). For $1\le T,J\le p$ let $`N_k(T,J)`$ count the pairs with $a\le t\le T$, $`|j|<J`$ and $Q(t,j)\le k$. Uniformly for $2\le k\le\lambda/S$,

~~~math
        \boxed{\displaystyle
        \frac{N_k(T,J)}{TJ}\le
             \frac{\max(T,J)}{p}\exp(kS+o(\lambda)).}                \tag{5}
~~~

In particular for any fixed $`0<\epsilon<1`$ and $k$, only a proportion at most $p^{-\epsilon+o(1)}$ of the spacings from $a$ through $p^{1-\epsilon}$ can produce a collision with $j=0$. Equivalently the test (1) can be enlarged further to accept an input whenever at least $p^{1-3\epsilon/2}$ of the spacings in this longer range produce a collision with $j=0$, for any fixed $`0<\epsilon<1/2`$. We verify the fixed positive prime fraction required for this version below.

### Short orbits and relations between the two generators

No $x^j 2^t$ satisfying the bounds in (3) can be a ratio of two nonzero differences of elements of $Y$ for large inputs. Moreover any mixed relation at these primes satisfies

~~~math
          2^u x^v=1,\quad u\ge1\qquad\Longrightarrow\qquad
          u(1+|v|)\max(u,1+|v|)\ge p^{1-o(1)}.                       \tag{6}
~~~

Indeed multiply both exponents by $a\le n$. This gives $Q(au,av)=2$. By (3) the quantity $`t(1+|j|)\max(t,1+|j|)`$ must be at least $p^{1-o(1)}$ for this new pair. Multiplying the exponents increases that product by at most $n^3$. In particular $`\mathop{\mathrm{ord}}_p 2\ge p^{1/2-o(1)}`$.

Conversely, a relation with $`u(1+|v|)\max(u,1+|v|)\le p^{0.98}`$ gives an automatic pass of (1) at **any** sufficiently large input by that multiplication. Thus the equivalent test can restrict the primes and primitive roots to those satisfying the opposite strict inequality for all such relations.

## Native independence at every horizontal offset

Use the [fixed-unit primitive root construction](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root) from failure. First fix an arbitrarily small $H>0$ supplied by that construction, below $1/400$. There is a fixed finite list of nontorsion algebraic units $\beta$ of log measure $H$. At each sufficiently large bit length a fixed positive fraction of primes have a primitive root $x$ reducing one of these units. Write $d=\deg\beta$, $A$ for the native binary sums at width $n$, and $\mathcal O=\mathbb Z[\beta]$. For large $n$, reduction identifies $A$ bijectively with $Y$ by the norm bound on differences. We have $nH\le S\le nH+O(d\ln n)$ by the native count bounds in the same construction.

By [the location of the first shift and central coverage (3), (5)](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#exact-spacing-at-a-fixed-unit), $a$ exists, $da\ln2=nH+O(d\ln n)$, and

~~~math
                   (A-A)\cap 2^a\mathcal O=\{0\}.                    \tag{7}
~~~

Indeed if $f=2^a v$ were nonzero with $f\in A-A$ and $v\in\mathcal O$, then at every embedding
$`|\sigma v|\le 2^{-a}\sum_{i<n}|\sigma\beta|^i`$. For large $n$ this implies $v\in A-A$ by the cited central coverage, since $a\to\infty$ at fixed $\beta$. The two differences reduce to nonzero residues, contradicting the choice of $a$.

In particular for **arbitrary** integral $`j_i`$ and any $`t_i`$ spaced as in (2), a sum

~~~math
              D=\sum_i 2^{t_i}\beta^{j_i} f_i,
                         \qquad f_i\in A-A
~~~

with some $`f_i\ne0`$ cannot vanish over the number field. Divide by the power of two of the first nonzero term. Then $`\beta^{j_i}f_i`$ for that term would be divisible by $2^a$ in the order. Both $\beta$ and $\beta^{-1}$ belong to $\mathcal O$, contradicting (7). Thus a collision can arise only through reduction. This is where interleaving with the original powers is useful.

## Removing primes with an extra collision

The degree and measure estimates are used here with $X=2^n$. Each $`f_i`$ has moduli bounded by $`n\max(1,|\sigma\beta|)^{n-1}`$, so the number of choices per row is at most $\exp(nH+O(d\ln n))$ by [embedding packing](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds). Every nonzero $D$ has

~~~math
      \ln |N_{\mathbb Q(\beta)/\mathbb Q}D|
            \le d\ln(kn)+dT\ln2+(n+2J)H .                            \tag{8}
~~~

To see this multiply by the unit $`\beta^{-\min_i j_i}`$ before taking the product of the bounds. For the progression with ratio $2^t x^j$ one can use $T=(k-1)t$ and $J$ replaced on the right by $`k(1+|j|)`$. Thus the number of possible prime divisors is at most $n^{O(1)}\max(T,J)$ in (2), or $n^{O(1)}\max(t,J)$ in (1), for $k,d\le n$.

For (4), group $T,J$ in dyadic bins of upper endpoints $`T_0,J_0`$. The number of exponent lists is at most $`(3T_0J_0)^{k-1}`$. There are only $O(n^2)$ bins up to $X$. For a progression do this for $t,J$ instead, using at most $`3t_0J_0`$ choices in a bin. These counts can be made before selecting the primes or knowing $a$. Count only **nonzero** $D$ when sieving. At the actual primes (7) guarantees this condition for any collision with the required spacings.

Specifically, let $W$ be either $(k-1)\ln(TJ)+\ln\max(T,J)$ for the arbitrary list or $\ln(tJ)+\ln\max(t,J)$ for the progression. The cost for all lists with

~~~math
                    knH+W\le (1-n^{-1/4})\ln X                         \tag{9}
~~~

is at most $X\exp(-\Omega(n^{3/4}))$ primes when $d,H^{-1}$ and the size of the list of units are each at most $n^{1/12}$. Indeed $k\le n^{1/12}$ by (9) and the bound on $H^{-1}$. Rounding the two sizes to their bin endpoints adds $O(k)$ to $W$, and the row-count error is $O(kd\ln n)=o(n^{3/4})$. The union bound includes all admissible $k$ and bins, and all primes of reduction of each unit.

To obtain (5), count the exceptional pairs at each prime with multiplicity. At a fixed $k\le n^{1/12}$, in a box with dyadic endpoints $`T_0,J_0\le 2X`$, sum over primes the number of pairs in the box admitting a congruence from some **nonzero** $D$ and some unit on the list. By (8) the sum is at most

~~~math
              T_0J_0\max(T_0,J_0)\exp(knH+O(kd_*\ln n+\ln n)),
~~~

where $`d_*`$ is the largest degree on the list. Except at $X\exp(-\Omega(n^{3/4}))$ primes the bound divided by $X$ and multiplied by $\exp(n^{3/4})$ holds at each prime, simultaneously for all $k$ and dyadic endpoints. This follows by Markov and summing over polynomially many choices. Round arbitrary endpoints up to these dyadic values. A collision with fewer than $k$ terms is also one with $k$ terms by padding, and (7) ensures every counted collision under consideration has a nonzero lift. Using $S\ge nH$ proves (5).

For a fixed test size $k$ choose a fixed $H$ so small that $`kH<0.005\ln2`$ and, for the extra test after (5), $`kH<(\epsilon/4)\ln 2`$. All the lists of the two tests then satisfy (9) at large $n$, since $`p<X`$ and the search budget is $0.99\lambda$. For the extra test the same counting bound with $T=\lfloor p^{1-\epsilon}\rfloor$, $J=1$ gives at most $p^{1-7\epsilon/4+o(1)}$ successful spacings since $S=nH+O(\ln n)$ here. The exclusions have zero limiting proportion among $n$-bit primes. The remaining positive fraction of primes with the primitive reduction violate both tests, proving the converses.

Finally use successive fixed choices with $H\to0$ sufficiently slowly. Use each only at widths large enough that the bounds on degrees, inverse measure and number of units hold, that (7) holds throughout the finite list, and that the prime fraction is at least $\exp(-\sqrt n)$. This leaves $2^{n-o(n)}$ primes after the exclusions. Since $S\ge nH$, (9) proves (4). For (3) apply (9) to all numbers of rows $k$ with $kS+W\le(1-n^{-1/4})\lambda$, where the progression cost $W$ does not depend on $k$. Counting forces a collision once $kS>\lambda$, giving the matching assertion in the subexponential range.

The new freedom is that any one spacing through nearly the square root of the prime, or any one of the mixed shifts in (1), suffices for the finite test. A proof that a bounded collision occurs somewhere in this range is still missing.

## A positive lower bound for small joint orbits at every prime

Here drop primitivity and require only $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Put
$`R=|\langle x,2\rangle|`$, the size of the joint multiplicative orbit. There is an absolute $c>0$ such that

~~~math
               \boxed{\displaystyle
           s\ge c\left(\frac{n\ln(2R/n)}{R}\right)^{3/7}.}           \tag{10}
~~~

More generally, for a fixed number $l\ge1$ of distinct fixed rational primes in place of two, let $`R_l`$ denote the order of the subgroup generated by their residues together with $x$. For small $s$,

~~~math
                 R_l\gg \frac n s
                    \left(\frac{\ln(1/s)}{s^{4/3}}\right)^l,         \tag{11}
~~~

with a constant depending on those primes. This is a bound for the full binary word at its original width. In particular (10) applies with $`R=\mathop{\mathrm{ord}}_p(2)`$ whenever $x$ belongs to the doubling orbit.

Indeed, by the [all-input degree and lift estimates (5)–(6)](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors), for small $s$ one has a nontorsion unit reducing to $x$ of log measure $H\ll s$ and degree $d\ll ns^{4/3}/\ln(1/s)$. Use the estimates there before the additional hypotheses on the order or the rate. The relevant lifting argument only requires order at least the width. For distinct fixed rational primes $`q_1,\ldots,q_l`$ any nonzero relation

~~~math
                          x^v\prod_i q_i^{u_i}=1
~~~

satisfies

~~~math
               \ln p\le |v|H+d\ln 2+d\sum_i|u_i|\ln q_i .             \tag{12}
~~~

Clear negative powers of the rational primes and bound the norm of the lifted difference. The difference cannot vanish, by unique factorization and taking the absolute norm of the putative equality, then using nontorsion. Now all products in the box

~~~math
            0\le v\le \frac{\ln p}{4H},\qquad
            0\le u_i\le \frac{\ln p}{4ld\ln q_i}
~~~

are distinct, since $`d\ln2=o_s(1)\ln p`$ with the error small for small $s$. Counting gives $`R_l\gg (n/H)(n/d)^l`$, proving (11). For $l=1$ invert $R/n\gg s^{-7/3}\ln(1/s)$ to obtain (10), by monotonicity or substitution of a sufficiently small multiple of the proposed bound. For $s$ bounded away from zero it holds by decreasing $c$.

### A summable restriction at the minimum

For each $j$ put $n=2^j$ and take a minimizing pair for the ordinary rate at this bit length. Use $`R_{l,j}`$ for its joint orbit size as above. Under failure of uniform growth, for **every** such choice of pairs,

~~~math
    \boxed{\displaystyle
       \sum_{j\ \mathrm{large}}\left[
          \min\left\{\frac1j,\left(\frac{2^j}{R_{l,j}}\right)^{1/l}\right\}
          +\frac1{\ln j}\left(\frac{2^j}{R_{l,j}}\right)^{1/l}
                         \right]<\infty .}                            \tag{13}
~~~

For the first term use the native dyadic rates $`s_j`$ and $`T_j=\ln(1/s_j)`$ of the [original width theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Under failure the rates eventually decrease weakly to zero and $`T_j`$ increases to infinity. Set $`\Delta_j=s_j-s_{j+A}`$ as there. At regular indices the minimizing pair has rate $`s_j`$ and the lift in [its (10)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) has

~~~math
                H\ll s_j,\qquad
                d\ll n\Delta_j s_j^{1/3}/T_j.
~~~

Thus by the box bound just proved,

~~~math
       (n/R_{l,j})^{1/l}\ll s_j^{1/l}\Delta_j s_j^{1/3}/T_j .
~~~

The sum over regular indices converges by telescoping. The original width theorem bounds the sum of $1/j$ on the exceptional indices.

For the second term use [the estimate before excluding bands](a-totient-obstruction-at-minimizing-multipliers.md#charging-the-exceptional-bands). At every large $j$ the actual minimum tends to zero and its lift has degree $`d\ll n\Delta'_j s^{1/3}/\ln(1/s)`$ with $`\sum_j\Delta'_j/\ln j<\infty`$. Indeed $`\Delta'_j`$ there is the drop of the minimum log measure from degree cutoff $`2^{j-\lceil7\log_2 j\rceil}`$ to $2^{j+1}$ plus $j^{-6}$. Use the degree estimate for the factor vanishing at $x$. Since $H\ll s$, the box bound gives $`(n/R_{l,j})^{1/l}\ll\Delta'_j`$, as required.

In particular a bound $`R_{l,j}\le C2^j j^l`$ at even one minimizer on each of a set of indices with divergent reciprocal sum would prove uniform growth. No bound of that kind on the joint orbit is known here.
