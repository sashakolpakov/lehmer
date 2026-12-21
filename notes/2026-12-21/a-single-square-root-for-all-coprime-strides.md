# A single square root for all coprime strides

In the additive group of a prime field put

~~~math
       A_v(x)=\left\{\sum_{i=0}^{v-1}e_i x^i:e_i\in\{0,1\}\right\},
            \qquad Y_v(x)=|A_v(x)|,\qquad S_v(x)=\ln Y_v(x).
~~~

For a stride $j\ge2$ put $`B_j=A_N(x^j)`$ and measure the expansion when the missing positions are restored,

~~~math
        R_j(N,x)=\frac{|B_j+xB_j+\cdots+x^{j-1}B_j|}{|B_j|}
                     =\frac{Y_{jN}(x)}{Y_N(x^j)}\ge1 .
~~~

Uniform growth means $`S_n(x)\ge cn`$ for some absolute $c>0$ at every sufficiently large $n$-bit prime and every multiplier of order at least $n$. For the test below take a nonempty fixed finite set $J$ of pairwise coprime integers at least two. Put $K=\max J$. Use $(K+1)N$-bit primes and call $x$ eligible if $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

## The expansion question

**Theorem.** Uniform growth is equivalent to the following assertion for **some** $J$. At arbitrarily large $N$, for every such prime and every eligible $x$,

~~~math
                  \boxed{\displaystyle
                  \prod_{j\in J} R_j(N,x)\ \ge\ \sqrt{Y_N(x)} .}       \tag{1}
~~~

Thus for $r$ coprime strides the required geometric mean expansion is just $`Y_N(x)^{1/(2r)}`$. One may discard a vanishing fraction of primes and divide the right hand side by a uniform $e^{o(N)}$. One may also restrict to $`S_N(x)/N`$ below any fixed positive cutoff and to inputs satisfying, for any fixed tolerance $\epsilon>0$,

~~~math
           \left|\frac{S_{kN}(x)}{S_N(x)}-\frac{k+1}{2}\right|
                       <\epsilon\qquad(1\le k\le K+1).                \tag{2}
~~~

In particular the doubling ratio of the **logs** can be required to be arbitrarily close to $3/2$.

Under uniform growth choose $K$ large. Since $`Y_{(K+1)N}(x)\le Y_{KN}(x)^2`$, we get $`\ln R_K\ge c(K+1)N/2-N\ln2`$. This proves (1) with an exponential margin for every list with sufficiently large maximum.

Conversely if uniform growth fails, for **each** fixed $J$, cutoff and tolerance there are constants $\delta,\eta>0$ such that at **every** sufficiently large $N$ a fraction at least $\eta$ of the primes have a single eligible $x$ meeting the restrictions and satisfying

~~~math
                    \sum_{j\in J}\ln R_j(N,x)
                                \le\tfrac12 S_N(x)-\delta N .         \tag{3}
~~~

The bound on the sum is the point. The estimate for a single stride separately would allow a factor $`|J|`$ on the right. The proof will give a common distribution of the losses among divisors even for lists that overlap.

## Choosing a width where the excess and the linear term agree

Extend $`S_v`$ to the same binary sums at algebraic units in characteristic zero. Suppose uniform growth fails. By the [degree record argument](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) there are nontorsion units $\alpha$ with minimal polynomial $P$ and degree $d$ such that

~~~math
           H=\ln M(P)=H_d\lt H_{d-1},\qquad H\to0 ,
~~~

where $`H_b`$ is the least positive log Mahler measure of a unit of degree at most $b$. All positive powers $\alpha^j$ have degree $d$, with minimal polynomial $`P_j`$ and log measure $jH$. This also gives distinct $j$-th powers of the roots of $P$.

We may insist that

~~~math
                   H'=H_{\lfloor d(\ln d)^5\rfloor}\sim H .
~~~

Indeed if the ratio were eventually bounded above by $1-\rho$ for a fixed $\rho>0$, iterate from a late record to the first subsequent record at or below that fraction. The log degree $u$ increases by at most $5\ln u$ per step and hence grows at most quadratically in the step count. Geometric decay of the measures contradicts the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) $H\gg(\ln d)^{-3}$. Take a subsequence.

Choose $\tau\to0$ positive and let $n$ be the first positive even length with

~~~math
                     S_n(\alpha)\le n(H+(1-\tau)H').
~~~

The [embedding bound (3)](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) gives $`S_v(\alpha)\le vH+d\ln(8v)`$, so $n=O(d\ln d/H)=O(d(\ln d)^4)$. The first $d$ positions are independent. Thus $n>d$ eventually, and with $T=nH$ we have $T\gg d$. By minimality and monotonicity,

~~~math
                S_n(\alpha)=(2+o(1))T,\qquad
                 d\ln(2n/d)=o(T).                                    \tag{4}
~~~

For the second relation, $n/d\to\infty$ and the [fourth root bound (1)](the-second-term-in-the-fourth-root-bound.md) gives $`S_n(\alpha)/d\gg(n/d)^{1/4}`$.

Use the [minimizing gcd and growth estimate (1)](controlling-the-growth-of-a-whole-word-by-one-of-its-strides.md#the-growth-estimate). At $n$ the gcd is a multiple of $P$ with log measure at most $`S_n(\alpha)/n<H+H'`$, so its remaining factors are cyclotomic. Indeed its degree is at most $n$, and every other nontorsion factor would cost at least $H'$, including a repeated copy. The growth estimate applies at stride two since $`S_{n/2}(\alpha^2)\le S_n(\alpha)`$ and its error is $o(T)$. Therefore for every fixed $C>1$, uniformly on $n\le v\le Cn$,

~~~math
                   S_v(\alpha)=vH+T+o(T).                            \tag{5}
~~~

Fix a small constant $\xi>0$ and take $m=\lceil(1+\xi)n\rceil$. For each fixed $j\ge1$,

~~~math
          S_m(\alpha^j)\le S_{jm}(\alpha)=jmH+T+o(T)\lt m(jH+H')
~~~

eventually, since $mH'/T\to 1+\xi$. The gcd for $\alpha^j$ at length $m$ is consequently $`F=P_j C_j`$ with $`C_j`$ cyclotomic, allowing multiplicities and the constant product. The slight increase of the width gives a strict inequality at every stride.

## The angular part gives the entire excess at this width

For a monic polynomial $A$ let $`E_A(v)`$ denote the log Euclidean volume of its first $v$ coefficient shifts minus $v\ln M(A)$. Abbreviate $`E_A=E_A(m)`$. We prove

~~~math
                   S_m(\alpha^j)=jmH+E_{P_j}+o(T)                    \tag{6}
~~~

for every fixed $j\ge1$. In particular $`E_P=T+o(T)`$.

Write $`B=P_j`$, $`C=C_j`$ and $F=BC$. Use the [ordinary volume formula (3)–(5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at the multiplier $\alpha^j$. The codimension $D$ of the minimizing lattice satisfies $f=\deg F\le D=o(T)$ and $`E_F=O(T)`$ since $`S_m(\alpha^j)=O_j(T)=o(m)`$. By [removal of cyclotomic factors (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md), $`E_B+E_C=O(T)`$. Throughout this argument the [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) changes such excesses by $o(T)$ between any two fixed multiples of $m$, since the degrees are $o(T)$ and $T=o(m)$.

For an upper bound take just $B$ in (5) of the volume formula. The projected cube lies in a ball of radius $\sqrt m/2$ in dimension $d$. Its log volume is at most $O(d\ln(2m/d))=o(T)$ by (4). For the lower bound take $F$ in (4) of that formula. Its projected cube modulo the remaining relations has volume at least $e^{-O(D)}$ by the [ball estimate after (16)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width). Thus

~~~math
           E_F-o(T)\le S_m(\alpha^j)-jmH\le E_B+o(T).                 \tag{7}
~~~

Here we replaced the number $m-f$ of fitting shifts by $m$ in the excess by monotonicity and the width estimate, and $fjH=o(T)$.

We show $`E_F\ge E_B-o(T)`$. We give details since a multiplicative comparison in (7) would cost a constant at each stride. Use the [scalar product rules (10)–(12)](../2026-12-19/the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) with error scale $T$ and width $m$. For a fixed finite list with degrees $o(T)$, excesses $O(T)$ and bounded log measures, the optimizing circle densities $`v_A`$ satisfy

~~~math
 \begin{aligned}
   \|v_A\|^2&=2E_A+o(T),&
   v_{AB}&=v_A+v_B+o(\sqrt T),
   \\ v_{A^{[q]}}&=\pi_q v_A+o(\sqrt T),&
   v_{A(z^q)}&=\pi_q^*v_A+o(\sqrt T).
 \end{aligned}                                                        \tag{8}
~~~

Here $A^{[q]}$ raises all roots to the $q$-th power with summed multiplicities, $`\pi_q`$ is pushforward by multiplication by $q$ in turns and the star denotes the adjoint. Roots can also be rotated, acting by translation on the densities. Coprime monic integer polynomials have pairing at most $o(T)$. Products and polynomial quotients of a fixed list stay within these bounds by the signed combination estimate in that proof.

For each fixed odd prime $q$, if $`C=\prod_l\Phi_l^{a_l}`$ write $`C'_q=\prod_l\Phi_l^{a_{ql}}`$. We have $`C(z)\mid C(z^q)C'_q(z^q)`$ by testing at every primitive root. Moreover

~~~math
       (q-2)E_{C'_q}\le E_C(2qm)=E_C+o_q(T),\qquad
                   E_{P_{jq}}\le E_B+o_q(T).                         \tag{9}
~~~

Indeed in [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2m$ every interior layer for $C$ is $`C'_q`$, since at least $q-1$ of the $q$ preimages of a primitive $l$-th root have order $ql$. For $B$ there is one nonconstant layer $`P_{jq}`$ and the measure error is at most $`djqH=o_q(T)`$. Apply the width estimate in both cases.

The cyclotomic quotient $`C(z^q)C'_q(z^q)/C(z)`$ is coprime to $B$. Move the substitutions to the other side in (8) to obtain

~~~math
   \langle v_B,v_C\rangle
       \ge \langle v_{P_{jq}},v_C\rangle+
                  \langle v_{P_{jq}},v_{C'_q}\rangle-o_q(T).
~~~

Average over $t$ fixed distinct primes $q\ge Q\ge3$. The $`P_{jq}`$ are distinct irreducibles by their measures, so the squared norm of the average of their densities is $`O(T/t)+o_{Q,t}(T)`$ for any fixed such list. By (9) and Cauchy–Schwarz the pairing on the left is bounded below by

~~~math
           -O\big((t^{-1/2}+(Q-2)^{-1/2})T\big)-o_{Q,t}(T).
~~~

The leading constant is independent of the primes by (9). First let the record tend to infinity, then let $t,Q$ grow. This proves the required lower bound on $`E_F`$ by (8) and proves (6).

## Grouping the losses by the exact order of a rotation

Let $L$ be any fixed common multiple of the tested strides. For $\zeta$ a root of unity let $P^\zeta$ be the monic polynomial whose roots are the roots of $P$ multiplied by $\zeta$. For each $a>1$ dividing $L$ put

~~~math
           b_a=-\tfrac12\sum_{\mathop{\mathrm{ord}}\zeta=a}
                           \langle v_P,v_{P^\zeta}\rangle .
~~~

The product of these rotations of order $a$ is integral by Galois invariance and coprime to $P$ by distinctness of the $a$-th powers. Thus $`b_a\ge-o(T)`$ by (8). For every $j\mid L$,

~~~math
    E_{P_j}=\tfrac12\langle v_P,\pi_j^*\pi_j v_P\rangle+o(T)
                  =E_P-\sum_{\substack{a\mid j\\a>1}}b_a+o(T).        \tag{10}
~~~

Indeed $`\pi_j^*\pi_j`$ is the sum of translations by the $j$-th roots of unity, as is seen on each Fourier coefficient. The equivalent polynomial identity is $`P_j(z^j)=\prod_{\zeta^j=1}P^\zeta(z)`$. In particular taking $j=L$ and using $`E_{P_L}\ge0`$ gives

~~~math
             \sum_{a\mid L,\ a>1}(b_a)_+\le T+o(T).                   \tag{11}
~~~

By (5)–(6), with the same definition of $`R_j`$ at algebraic inputs,

~~~math
             \ln R_j(m,\alpha)=\sum_{a\mid j,\ a>1} b_a+o(T).         \tag{12}
~~~

For pairwise coprime strides the sets of divisors greater than one are disjoint. This yields the promised total bound

~~~math
        \sum_{j\in J}\ln R_j(m,\alpha)\le T+o(T),\qquad
                S_{km}(\alpha)=(1+k(1+\xi)+o(1))T.                  \tag{13}
~~~

In particular half of $`S_m(\alpha)`$ exceeds the sum by at least $\xi T/3$ eventually.

## Returning to a single prime and multiplier

Choose $\xi>0$ so small that the ratios in (13) meet (2) strictly in the limit. Choose **one** sufficiently late record and its width $m$ so that the restrictions hold strictly, the margin above holds and $`S_{(K+1)m}(\alpha)<(K+1)m(\ln 2)/8`$. Keep both $\alpha,m$ fixed from here on.

Use [repetition at all large prime widths (6)](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#repetition-at-all-large-prime-widths). For every large $N$ a fixed positive fraction of the $(K+1)N$-bit primes admit a single eligible $x$ such that, simultaneously,

~~~math
      S_{kN}(x)=\frac Nm S_{km}(\alpha)+o(N),\qquad
      S_N(x^j)=\frac Nm S_m(\alpha^j)+o(N)
                       \quad (k\le K+1,\ j\le K).                    \tag{14}
~~~

Here all the exponents and lengths are positive. The repetition splits the positions by their residues modulo a prime asymptotic to $N/m$, and the smallness of the full support makes the entire binary partition survive reduction. All the tested readings occur inside that partition. Thus (13) gives (3), for instance with $\delta=\xi T/(4m)$. This proves the theorem.

More generally, one can prescribe any fixed $`0<\theta\le1/2`$ in place of $1/2$ in (1) and (3), with center $k-(k-1)\theta$ in (2). Take $\xi$ slightly larger than $1/\theta-2$ in (13), so $1/(2+\xi)$ is slightly below $\theta$.

## The prefix product and the Abel limit

For $`r=|J|`$ the same examples satisfy

~~~math
       \frac1r\sum_{j\in J}\ln\frac{Y_{(j+1)N}(x)}{Y_N(x^j)}
          \ \le\ \left(\frac{r+1}{2r}+\epsilon\right)S_N(x)          \tag{15}
~~~

for any prescribed $\epsilon>0$ by taking $\xi$ small enough. Indeed the left side at width $m$ is at most $((1+\xi)+1/r+o(1))T$ by (5) and (13). Hence for **any** fixed $a>1/2$, it suffices to find one list with $`(r+1)/(2r)<a`$ such that the geometric mean of the displayed quotients is at least $`Y_N(x)^a`$ on the tested inputs. Under uniform growth take a fixed number $r$ meeting the displayed restriction and choose $r$ sufficiently large primes in an interval $[K/2,K]$ with maximum $K$, and use $`S_{(j+1)N}(x)\ge S_{(K+1)N}(x)/2`$. This allows a loss of almost a square root of the prefix count in the [ordinary product test](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md).

For (1) let

~~~math
       a_N=\mathbb E_p\max_x
            \left(1-\frac{\prod_{j\in J}R_j(N,x)^2}{Y_N(x)}\right)_+,
                   \qquad G_J(z)=\sum_{N\ge1}a_N z^N ,
~~~

with the same restrictions and empty maximum zero. Under growth the coefficients vanish eventually for every sufficiently large $K$. Under failure (3) gives $`\liminf a_N\ge\eta`$ for every fixed list. Thus it suffices to prove

~~~math
                  \liminf_{z\uparrow1}(1-z)G_J(z)=0
~~~

for a single list. The [elementary Tauberian comparison (8)](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#a-bounded-abel-average-with-no-weights-on-the-positions) makes this equivalent to a zero lower limit of the initial Cesàro means. The reversal uses bounded nonnegative coefficients. The missing positive result is to force enough expansion in (1), even just in this averaged form.
