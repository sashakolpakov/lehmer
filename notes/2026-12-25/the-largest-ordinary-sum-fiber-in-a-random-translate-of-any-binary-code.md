# The largest ordinary sum fiber in a random translate of any binary code

## One bit per group of powers

Take an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x$ of multiplicative order at least $n$ modulo $p$. Write

~~~math
    D=\{0,\ldots,n-1\},\qquad f(b)=\sum_{i\in D} b_i x^i\pmod p,
         \qquad \psi_n=\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Partition $D$ arbitrarily into nonempty groups $G_j$. Choose independent fair signs $\epsilon_i$. Form the ordinary binary subset sums of the **grouped powers**

~~~math
        y_j=\sum_{i\in G_j}\epsilon_i x^i,\qquad
        M=\sum_j\min\{\ln 2,\ |G_j|\psi_n\}.
~~~

**Theorem.** Suppose $M\to\infty$. For every fixed $\eta>0$ and $A>0$, with probability at least $1-\exp(-AM)$, simultaneously for every target $z$,

~~~math
  \boxed{\displaystyle
   2^{-\#\{j\}}\#\left\{J:\sum_{j\in J}y_j=z\right\}
                      \le \exp(-(1-\eta)M).}                          \tag{1}
~~~

The signs are chosen once and the subsets are counted after that choice. Up to a fixed translation all the sums in (1) occur among the original sums at $x$, by complementing the bits at the negative signs. In particular their number is at least $\exp((1-\eta)M)$.

For equal size groups with $h$ free bits, $M=\min(h\ln 2,n\psi_n)$. Thus the exponent reaches the full $h\ln 2$ up to relative $o(1)$ throughout $h\le n\psi_n/\ln 2$, even if the groups interlace arbitrarily. At the transition this uses just $(1+o(1))n\psi_n/\ln 2$ bits for the full lower bound $n\psi_n$. One may use floor and ceiling sizes since changing all group sizes by at most one changes $M$ by at most $h\psi_n$. The same signs can work for $\exp(O(M))$ preassigned partitions with comparable diverging values of $M$, by the probability estimate.

## A bound from the ranks on all subsets

Let $C\le\mathbb F_2^D$ be any binary linear code. Write $r(I)$ for the dimension of its projection on $I$, or equivalently the column rank of a generator matrix on $I$. Use a uniform translate $V=b+C$ and let $p_V(z)$ be the fraction of words of $V$ giving sum $z$. All sums are taken on bit representatives. Define

~~~math
      M_\sigma=\min_{I\subseteq D}
            \{r(I)\ln 2+(n-|I|)\sigma\}.                               \tag{2}
~~~

Use the [local scale from the largest fiber theorem](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) given by

~~~math
  \gamma=\min\big(\{1/100\}\cup
       \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
         \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big),
~~~

where $P_\beta$ is the minimal polynomial and $M(\beta)$ the Mahler measure. Let $0<\sigma\le\gamma$ tend to zero with $M_\sigma\to\infty$.

**Theorem.** For each fixed integer $q\ge1$,

~~~math
   \boxed{\displaystyle
      \mathbb E_V\sum_z p_V(z)^{q+1}
                  \le \exp\big(-qM_\sigma+o(M_\sigma)\big).}           \tag{3}
~~~

There is no restriction on the number or weights of the parity checks. For example if $r(I)\ge\rho |I|$ for all $I$, (2) gives at least $n\min(\rho\ln 2,\sigma)$. This applies with $\rho$ tending to zero. The [bound for an individual affine space](the-number-of-distinct-ordinary-sums-in-every-binary-affine-subspace.md#a-peak-bound-up-to-half-the-positions) applies without random translation but its general estimate uses the number of positions minus twice the number of checks.

By [the prime cycle specialization](adding-random-subset-sums-to-exponentially-many-starting-sets.md#a-formulation-with-only-prime-cycle-parameters), $\sigma=\min(\gamma,\psi_n)$ satisfies $\sigma\sim\psi_n$. Thus (3) holds with $M_{\psi_n}$ too, since replacing the positive site price by an asymptotically equal one has the same effect on (2). For the code of words constant on each group, $r(I)$ counts groups meeting $I$. In (2) one either takes an entire group or none of it, giving exactly the sum in (1) at this price. The random offsets give the independent signs, with the fixed translation of the sums described above. A peak exceeding $\exp(-(1-\eta)M)$ contributes at least $\exp(-(q+1)(1-\eta)M)$ to the moment. Taking $(q+1)\eta>A+1$ proves (1) by Markov's inequality, and the same tail bound holds for general codes with the price in (2).

## Paying for independent coordinates

Write $M=M_\sigma$ below. There is a random subset $J$ of linearly independent generator columns with inclusion probabilities $w_i$ such that

~~~math
      0\le w_i\le \sigma/\ln 2,\qquad \sum_i w_i=M/\ln 2 .              \tag{4}
~~~

Indeed maximize $\sum_i w_i$ subject to the displayed coordinate bounds and $\sum_{i\in I} w_i\le r(I)$ for every $I$. At a maximizer each coordinate below the cap belongs to a tight set, since otherwise it can be increased. Unions of tight sets are tight by rank submodularity. Taking their union, and using the cap elsewhere, gives (4), since every feasible sum is at most the minimum in (2) divided by $\ln 2$.

These weights lie in the convex hull of the independent set indicators. For any linear functional ignore negative coefficients and order the positive ones decreasingly. The greedy independent set attains the rank on every prefix of this ordering, so summation by parts shows that its value is at least the value on the weights. Separation gives the claim.

Sample $B_0$ uniformly on the whole cube, and independently sample $q$ independent uniform words $c_j$ in $C$. Conditional on the translate containing $B_0$, the words $B_0,B_0\oplus c_1,\ldots,B_0\oplus c_q$ are independent uniform there. The left side of (3) is the probability that their $q+1$ sums agree. In each difference the ordinary integer coefficient at site $i$ is $(1-2B_{0,i})c_{j,i}$. Invert Fourier for the $q$ equalities and first average the fair signs of $B_0$. For uniform $\xi\in\mathbb F_p^q$ put

~~~math
   u_{ij}=2x^i\xi_j/p\bmod1,\qquad
   g_i(v)=|\cos(\pi v\cdot u_i)|\quad (v\in\{0,1\}^q).
~~~

Here residues in a numerator are represented by integers. Taking absolute values and using (4) yields

~~~math
  \mathbb E_V\sum_z p_V(z)^{q+1}
  \ \le\ \mathbb E_\xi \prod_{i:w_i>0}
                \left(2^{-q}\sum_v g_i(v)^{1/w_i}\right)^{w_i}.        \tag{5}
~~~

In fact discard zero-weight factors and write the remaining product of $g_i$ evaluated at the random columns of the $q$ words as the weighted geometric mean, over $J$, of $\prod_{i\in J}g_i^{1/w_i}$. Hölder bounds its expectation by the geometric mean of the expectations. On $J$ the columns are independent uniform vectors of $q$ bits. This proves (5).

## Eliminating one frequency at a time

Fix an integer $a\ge2$ and a small $\epsilon>0$. We use a fixed integer $K$ large enough that the largest mass of a sum of $2K$ fair signs is at most $1/a$, possible by the central binomial estimate. Fix a small $\tau>0$ to be chosen in terms of $q,K,\epsilon$ only. Write $`\|\cdot\|`$ for distance to the nearest integer.

For each $i$ mark the indices $j$ for which there exist $`b_l\in\{-1,0,1\}`$ satisfying

~~~math
               \left\|u_{ij}+\sum_{l\lt j} b_l u_{il}\right\|\le 2\tau .
~~~

Write $h_{ij}$ for the indicator of this mark. Crucially $h_{ij}$ involves just the first $j$ frequencies. Among the binary vectors $v$ with $`\|v\cdot u_i\|\le\tau`$, projection to the marked indices is injective. Indeed the **last** differing index of two such vectors is marked by subtracting them. There are at most $2^{\sum_j h_{ij}}$ such vectors. Every other vector has $g_i(v)\le\cos(\pi\tau)<1$ for $0<\tau<1/4$. Consequently for $w_i>0$,

~~~math
    \left(2^{-q}\sum_v g_i(v)^{1/w_i}\right)^{w_i}
      \le e^{o(w_i)}
           \prod_{j=1}^q\exp\left(-w_i\ln 2\,(1-h_{ij})\right).       \tag{6}
~~~

The error divided by $w_i$ in the log is at most $2^q(\cos(\pi\tau))^{1/w_i}=o(1)$ uniformly by (4).

Fix $\xi_1,\ldots,\xi_{j-1}$. For each $i$ there is an integer $1\le d_i\le B$, chosen independently of $\xi_j$, such that

~~~math
               h_{ij}\le \epsilon+
                         \cos^{2K}(2\pi d_i x^i\xi_j/p).              \tag{7}
~~~

Here $B$ is a constant depending just on $q,K,\epsilon$. To see this take $b$ large enough that $\cos^{2K}(\pi t)\ge1-\epsilon$ whenever $`\|t\|\le(q+1)/b`$. By putting the first $b^{j-1}+1$ multiples of the earlier $j-1$ coordinates in boxes of side $1/b$, choose $1\le d_i\le B=b^{q-1}$ with $`\|d_i u_{il}\|\le1/b`$ for every $l<j$. Take $\tau$ so small that $2B\tau\le1/b$. If marked, the new coordinate satisfies $`\|d_i u_{ij}\|\le q/b`$, as needed. This deals with all possible choices of the earlier coefficients by **one** bounded digit multiplier per site.

## A scalar estimate with different digit multipliers

We show, uniformly for any integers $1\le d_i\le B$ and real weights $0\le v_i\le\sigma$ of sum $M$,

~~~math
  \mathbb E_{z\in\mathbb F_p}
   \exp\left(-\sum_i v_i(1-\cos^{2K}(2\pi d_i x^i z/p))\right)
                     \le \exp\left(-(1-1/a)M+o(M)\right).             \tag{8}
~~~

The left side is convex in the weights. It suffices to check extreme points of the box with that sum, where at most one coordinate lies strictly between the endpoints since otherwise two can move in opposite directions. Discard that coordinate to increase the expectation. We are left with $m=\lfloor M/\sigma\rfloor$ sites at weight $\sigma$. Write $M_0=m\sigma=M+O(\sigma)$.

For $0\le t\le1$ use the chord bound $e^{-\sigma(1-t)}\le 1-\delta+\delta t$ with $\delta=1-e^{-\sigma}$. The product therefore gives an upper bound obtained by choosing a subset $U$ of the $m$ sites independently with probability $\delta$ and averaging

~~~math
                  \mathbb E_z\prod_{i\in U}
                      \cos^{2K}(2\pi d_i x^i z/p).
~~~

This last quantity is the probability of a zero sum with independent digits, at each site $d_i$ times a sum of $2K$ fair signs. Each integer digit law has masses at most $1/a$, so is a mixture of uniform laws on $a$ distinct digits. Indeed under that cap an extreme probability vector has no two interior entries, and the unit sum forces all nonzero entries to equal $1/a$. Translating the digits places them within $[0,4KB]$ and only changes the target. Thus for each $U$ the expression is at most the largest mass $`p_*(U)`$ allowing arbitrary alphabets of that fixed size and bound.

Conditional on $|U|=k$ we have a uniform $k$-set. For $k/M_0$ in a compact subinterval of $(0,\infty)$ the [largest fiber estimate (1)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at moment one gives

~~~math
 \ln\mathbb E[p_*(U)\mid k]\le
     \max_{0\le t\le1}\{k\ln((1+(a-1)t)/a)-M_0t\}+o(M_0).
~~~

Uniformity follows by passing to a convergent subsequence of the ratios. For any $k$ in this range, multiply by the probability of that size and use the binomial generating function at its maximizing $t$. The log contribution is at most

~~~math
 \begin{aligned}
     -M_0t+m\ln(1-\delta(1-1/a)(1-t))+o(M_0)
         &\le -(1-1/a)M_0+o(M_0),
 \end{aligned}
~~~

since $m\delta\sim M_0$. Summing $O(M_0)$ such terms costs $o(M_0)$ in the log. The range can be chosen to make the probability of the other sizes at most $\exp(-(1-1/(2a))M_0)$ for large $M_0$. Indeed the binomial Chernoff exponent at a fixed ratio $u$ to its mean, divided by the mean, is at least $1-u+u\ln u$, tending to one and infinity at the two ends. This proves (8).

## Combining the estimates

In (6) take the product over sites. For $j=q$ condition on all earlier frequencies. By (7) and (8) with $v_i=w_i\ln 2$, integrating the factors at this index costs at most

~~~math
                   \exp\left(-(1-1/a-\epsilon)M+o(M)\right).
~~~

All factors for earlier indices are fixed under this integration. Repeat in decreasing order of $j$, using the uniformity in the multipliers at each step. The errors in (6) total $o(M)$ by (4). Substitution into (5), followed by sending $\epsilon$ to zero and $a$ to infinity **after** taking the limit at fixed $q,a,\epsilon$, proves (3).

The argument also applies to a nontorsion algebraic unit of log measure $H\to0$ with $\sigma=H$ and any finite set of distinct integer exponents, using the algebraic version of the same largest fiber estimate. Use independent Haar characters on the additive group generated by the powers in place of the $\xi_j$. Take $u_{ij}$ equal to twice the character phase in turns at the $i$-th power. Orthogonality still detects equality and (7) uses only multiplication of the phases by integers.

For the first $n$ powers of a unit of degree $d$ with $d\ln(2n)=o(nH)$ the equal group conclusion is sharp on both sides of the transition. The total log count is at most $nH+d\ln(2n)$ by [embedding and packing](../2026-12-19/a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact), and $h$ free bits give at most $h\ln 2$. Neither upper bound uses random translation. Existence of units in this limiting regime is not assumed.

At primes the unconditional site price $\psi_n$ tends to zero. The uniform positive lower bound for the log count per position of the unrestricted word remains open.
