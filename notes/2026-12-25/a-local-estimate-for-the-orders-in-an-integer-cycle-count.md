# A local estimate for the orders in an integer cycle count

## Two bounds on one range of cycle lengths

For integers $\lambda_m$ through $N$ put

~~~math
 u_k=\sum_{m\mid k}m\lambda_m,\qquad E=\sum_{k\le N}\frac{|u_k|^2}k.
~~~

Let $U$ tend to infinity with $\ln\ln N\le C U$ and $E/N\le e^{CU}$, for a fixed positive $C$. Let $f$ be smooth and supported in $[1/2,2]$ with Fourier transform bounded by $C\exp(-c|t|^{2/3})$ for some $c>0$. Take $M\ge2$ and put

~~~math
    \chi(m)=\prod_{p\mid m,\ p>M}(1-1/p)^4,\qquad
    a_q=\sum_{\substack{m\le N\\q\mid m}}\lambda_m\chi(m)
                       f\left(\frac{\ln(N/m)}U\right),
~~~

where $p$ always denotes a prime. An $m$-cycle is the sum of all primitive orders $q\mid m$. Thus the trace of this part of the cycles at $k$ is $\sum_q a_q c_q(k)$, with $c_q$ the Ramanujan sum. Write $\phi$ for Euler's totient.

**Theorem.** With constants depending only on $C,c$,

~~~math
 \boxed{\begin{aligned}
    \sum_{q\le N}\phi(q)(U+\ln(N/q))|a_q|^2&\ll E,
    \\ \sum_{q\le N}\phi(q)|a_q|&\ll \ln(2M)\, E/U .
 \end{aligned}}                                                       \tag{1}
~~~

The estimates are local in $\ln(N/m)$. In particular the loss in the [initial segment estimate (3)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#a-finite-calculation-with-integer-cycles) for a transition of relative width $U/\ln N$ is avoided. The [application below the degree](the-distance-from-integer-cycle-counts-below-the-degree.md) uses the second bound to pay for the mass of the positive and negative parts separately.

We use cutoffs with the stated Fourier decay. For example, convolve an interval indicator with independent uniforms of radii $c_1 j^{-3/2}$ with small sum. The first $\gg |t|^{2/3}$ interval factors each give at least a constant saving at large $|t|$. This also works after multiplication by $e^{bx}$ with fixed real $b$, as in the [tilted interval calculation](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#a-finite-calculation-with-integer-cycles). More generally, to multiply any of these functions by $e^{bx}$ first cut the exponential off smoothly outside the support by this construction, then convolve the transforms. A transition of width $\delta\le1$ obtained by scaling the radii gives the bound $C\exp(-c(\delta|t|)^{2/3})$ on fixed bounded intervals.

## A comparison on a sparse set of integers

The following estimate will be used twice. Take a finite set of primes $p\le \exp(DU)$ for fixed $D$ and positive semidefinite Hermitian matrices $K_p,L_p$ on their nonnegative valuations. We can work with finite principal sections. Suppose $K_p\ge\kappa I$ for a fixed $\kappa>0$, the diagonal of $L_p$ is at most that of $K_p$, and for $i\ne j$,

~~~math
   |(L_p-K_p)_{ij}|\le h_p 2^{-|i-j|/8},\qquad
     h_p=C_1 p^{-1/2}\min(1,T\ln p/U),\qquad T\ge1 .
~~~

Then on any $n\le e^{D U}$ valuation tuples,

~~~math
          \bigotimes_p L_p\ \le
               \ \exp(O(T^{0.53}))\bigotimes_p K_p                     \tag{2}
~~~

in quadratic form order. The constants can depend on $D,\kappa,C_1$. We need this for both the identity and the kernels $p^{-|i-j|/2}$. In the latter case one may take $\kappa=(1-2^{-1/2})/(1+2^{-1/2})$ by the minimum of the Poisson kernel.

Put $\delta=\min(1/2,\sqrt T/U)$. We prove by induction over the primes the more precise bound with multiplier $n^\delta\prod_p c_p$ for local costs $c_p\ge1$. At prime $p$ split the input vector into $x_i$ by its valuation there. Let $n_i$ be the respective numbers of tuples and $b_i=n_i/n$, omitting empty blocks. Denote the remaining products by $K',L'$ and put $F=n^\delta\prod_{l\ne p}c_l$ over the remaining primes. On the union of the projected tuples $A=FK'-L'$ is positive semidefinite by induction. On each block we have the stronger estimate

~~~math
        A[x_i]\ge F(1-b_i^\delta)y_i^2,\qquad y_i^2=K'[x_i],
~~~

where brackets denote the quadratic form. Thus $K_p\otimes A$ contributes at least $\kappa F\sum_i(1-b_i^\delta)y_i^2$. By Cauchy–Schwarz for $L'$, the increase from $(L_p-K_p)\otimes L'$ costs at most

~~~math
          F h_p\sum_{i\ne j}2^{-|i-j|/8}y_i y_j .
~~~

Any excess over the preceding contribution can be paid by $(c_p-1)F K_p\otimes K'$, using the lower bound $\kappa\sum y_i^2$ for the latter product without its scalar.

If $p^{1/100}h_p>c_2\delta$ for a sufficiently small fixed $c_2$, use $c_p=1+C_2h_p$ by summability. Otherwise choose a maximal $b_{i_0}$. The other blocks have deficits $1-b_i^\delta\gg\delta$, absorbing their mutual interactions. If one such $b_i$ is at least $p^{-1/100}$, the largest block also has deficit at least $\delta p^{-1/100}$, so all costs are absorbed. In the remaining case every nonmaximal block has deficit $\gg\min(1,\delta\ln p)$. Completing squares for the interactions with $i_0$ permits

~~~math
              c_p=1+C_3 h_p^2/\min(1,\delta\ln p).
~~~

These choices prove the inductive step, with the empty product immediate.

When $\delta=\sqrt T/U$, the first case requires $p^{0.49}\ll\sqrt T\ln p$, hence $p^{0.48}\ll\sqrt T$. Summing even over integers costs $O(T^{25/48})$ in the logarithm. When $\delta=1/2$ only bounded primes can require the first case. For the other primes,

~~~math
 \sum_{p\le e^{DU}}h_p^2\ll 1+\ln(2T),\qquad
 \sum_{p\le e^{DU}}\frac{h_p^2}{\ln p}\ll T/U .
~~~

Split at $\ln p=U/T$ using $\sum_{p\le x}(\ln p)/p\ll\ln x$, then sum over doubled ranges of $\ln p$. When $\delta=1/2$ the first estimate suffices, otherwise the second costs $O(\sqrt T)$ upon division by $\delta$. Since $\delta\ln n\ll\sqrt T$, this proves (2).

## How far the primitive orders can fall

Take arbitrary complex coefficients $l_m$ supported on at most $e^{D U}$ integers $m\in[Ne^{-D U},N]$. Write

~~~math
 b_q=\sum_{q\mid m}l_m,\qquad x_m=\sqrt m\,l_m,\qquad
 G_{mj}=\frac{\gcd(m,j)}{\sqrt{mj}},\qquad
 A=\sum_q\phi(q)|b_q|^2=G[x] .
~~~

With $\sigma=1/U$ we claim

~~~math
             \sum_q\phi(q)(N/q)^\sigma |b_q|^2\ll_D A .               \tag{3}
~~~

Here and below constants may also depend on the initial $C$. Möbius inversion first gives a crude bound $`\|x\|_2^2\le e^{DU} O_D(U^2)A`$. Indeed for each selected $m$ use Cauchy–Schwarz with $\sum_{m\mid q,\ q\le N}m/\phi(q)\ll(1+\ln\ln N)(1+\ln(N/m))$. We use $q/\phi(q)\ll 1+\ln\ln N$ as in the [divisor estimate (5)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#a-finite-calculation-with-integer-cycles).

The left side of (3) is $H[D_1 x]$ for the diagonal multiplier $(D_1)_{mm}=(N/m)^{\sigma/2}$ and the matrix

~~~math
       H_{mj}=(mj)^{(\sigma-1)/2}
                    \sum_{q\mid\gcd(m,j)}\phi(q)q^{-\sigma}.
~~~

Its local matrix is $a^{|i-j|}h_{\min(i,j)}$ on valuations, with

~~~math
    a=p^{-(1-\sigma)/2},\qquad
    h_j=1+\frac{p^\sigma-1}p\frac{1-a^{2j}}{1-a^2}.
~~~

This follows by summing the finite geometric series. It is positive semidefinite by its divisor representation. Below $P_0=\exp(D_0 U)$ for sufficiently large fixed $D_0$ depending on $C,D$, the product of the $h_\infty$ is bounded since $\sum_{p\le P_0}(p^\sigma-1)/p\ll_{D_0}1$. Above $P_0$ the product on any one index is bounded since it has at most $(\ln N)/\ln2\le e^{CU}/\ln2$ prime factors.

Discard entries between integers differing in any valuation above $P_0$. Each such entry of $H$ or $G$ is $O_{D_0}(e^{-D_0 U/3})$. Thus even after applying $D_1$ the total discarded cost is $o(A)$ by the crude bound, choosing $D_0>10(C+D+1)$. On each remaining block large primes give only a bounded scalar. Apply (2) on the smaller primes with $K_p(i,j)=p^{-|i-j|/2}$ and $L_p$ the local matrix of $H$ divided by $h_\infty$. The hypotheses hold at $T=1$ by
$|a-p^{-1/2}|\ll_{D_0}p^{-1/2}\min(1,\ln p/U)$, the geometric difference formula and $a\le2^{-1/4}$. Thus on these blocks $H\ll G$ in form order.

To bound $D_1$ in the $G$ norm, first take diagonal phases $\exp(it\ln(N/m)/U)$. Their conjugation of $G$ changes the local entries by factors $\exp(it(i-j)\ln p/U)$ up to the choice of sign. This again satisfies (2) with $T=1+|t|$. Fourier inversion of a smooth function equal to $e^{y/2}$ on $[0,D]$, with the decay specified after (1), therefore gives $`\|D_1 x\|_G\ll_D\|x\|_G`$ within each block by the triangle inequality. Summing over blocks and restoring the discarded entries proves (3).

## The inverse on the selected rows

We now prove the first line of (1) without $\chi$. More generally allow the cutoff to be supported on $[1/4,3]$ with transform bounded by $C\exp(-c(\delta|t|)^{2/3})$ for $0<\delta\le1$. The implied constant will be at most $\exp(C'\delta^{-6})$.

First the number $n$ of nonzero $\lambda_m$ with $m\ge Ne^{-3U}$ is at most $e^{O(U)}$. To see this use the [restricted Möbius estimate (6)](../2026-12-22/a-restricted-bound-for-a-smooth-divisor-sum.md#two-variants) on these $n$ outputs. If $n>0$,

~~~math
 nNe^{-3U}\le\sum_{m\ge Ne^{-3U}}m|\lambda_m|^2
       \ll (1+\ln\ln N)\exp(C_2(\ln(2n))^{2/3}) E .                   \tag{4}
~~~

Indeed $`\sqrt m\lambda_m=\sum_{k\mid m}\mu(m/k)\sqrt{k/m}\,u_k/\sqrt k`$. The first inequality uses integrality. Taking logs proves the count.

Use (3) on $l_m=\lambda_m f(\ln(N/m)/U)$. For some fixed large $D$, the rows $q\ge Ne^{-D U}$ carry at least half of $\sum_q\phi(q)|b_q|^2$. The constant in (3) here uses the already fixed support bounds in (4), independently of this new $D$. Only $e^{O(U)}$ such rows can be nonzero since each selected $m$ has at most $e^{D U}$ divisors with $m/q\le e^{D U}$. We estimate on this fixed row set.

As in the [inverse calculation (4)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#a-finite-calculation-with-integer-cycles), for $s=(1-it)/U$ put

~~~math
  B(s)_{qk}=\sqrt{\phi(q)/k}
       \sum_{r\ge1,\ q\mid kr}\frac{\mu(r)}r(kr)^{-s}.
~~~

Fourier inversion of $e^{-y}f(y)$ superposes $N^s B(s)$ acting on $u_k/\sqrt k$ to give $\sqrt{\phi(q)}b_q$. The tilted transform retains a bound $C'\exp(-c'(\delta|t|)^{2/3})$ by the interval construction above for scaled cutoffs. For general $f$ this follows by convolution with the transform of a smoothly truncated exponential. In the convolution integral split at half the output frequency in absolute value, using half the exponential decay of the fixed kernel for integrability. The estimate is uniform in $\delta$.

The factors $(N/q)^s$ are bounded on the chosen rows. The [local matrices (4)](../2026-12-22/removing-frequencies-up-to-the-square-root-of-the-degree.md#smooth-cutoff-and-euler-factors) for $`\zeta(1+s)\mathop{\mathrm{diag}}(q^s)B(s)`$ have the following entries. Put $v=p^{-1/2}$, $x=p^{-s}$, $h_0=1$, $h_a=\sqrt{1-v^2}$ for $a>0$. The row of valuation $a$ has entries

~~~math
  h_a(vx)^{b-a}\quad(b\ge a),\qquad
     -h_a v/(1-v^2x)\quad(b=a-1)
~~~

and zero elsewhere. Primes through $N$ suffice. Extend the columns to all nonnegative valuations there before taking the row Gram matrix. This increases it in positive semidefinite order. The diagonal of the local Gram matrix is

~~~math
 h_a^2\left(\frac1{1-v^2|x|^2}
               +\mathbf1_{a>0}\frac{v^2}{|1-v^2x|^2}\right)
           =1+v^2|x|^2+O(v^4).
~~~

For $a<b$ the entry, up to conjugation, is

~~~math
       \frac{h_a h_b(vx)^{b-a-1}v(x-1)}
            {(1-v^2|x|^2)(1-v^2\bar x)} .
~~~

Divide by the upper diagonal envelope $1+v^2|x|^2+C_3v^4$ at each prime. Its product is $O(\zeta(1+2/U))=O(U)$. On primes through $\exp(D_0 U)$ for a sufficiently large fixed $D_0$, (2) applies to the normalized matrices with $K_p=I$ and $T=1+|t|$. On larger primes diagonal entries cost at most one. A pair differing in such a valuation has normalized entry $O(e^{-D_0 U/2})$ since every other entry has modulus at most one. This costs $o(1)$ in operator norm on the selected rows by taking $D_0$ large in terms of their count bound. Hence on these rows

~~~math
    \|N^s B(s)\|_{\rm op}
        \ll U^{-1/2} T^2 \exp(O(T^{0.53})),
~~~

using $|1/\zeta(1+s)|\ll T^2/U$ from the same local matrix reference. Fourier inversion now gives

~~~math
     \sum_q\phi(q)|b_q|^2\le e^{C_4\delta^{-6}}E/U .                  \tag{5}
~~~

Indeed for $T\ge C_5\delta^{-6}$ the Fourier decay dominates the positive exponent with half the decay left, since $6(2/3-0.53)>2/3$. For smaller $T$ direct integration suffices. We used that the selected rows carry at least half the squared norm. Finally (3) adds the factor $1+\ln(N/q)/U$ on the left at bounded cost.

## Using the integers without a loss from the totient

Let $\mathcal D(I)$ consist of all divisors of active $m$, meaning $\lambda_m\ne0$ and $\ln(N/m)/U\in I$. Set

~~~math
              V(I)=\sum_{q\in\mathcal D(I)}\phi(q)\chi(q).
~~~

Take $I_0=[1/2,2]$. Enlarge both ends successively by $\delta_i=1/(10(i+1)^2)$ to obtain $I_{i+1}$ from $I_i$. All intervals remain within $[1/4,3]$. Use (5) on a smooth interval cutoff supported in $I_{i+1}$ and one on $I_i$, with transition width $\delta_i$. For each $q\in\mathcal D(I_i)$ some active multiple $m$ satisfies

~~~math
           1\le|\lambda_m|\le\sum_{j:\,q\mid j}|b_j|
~~~

by inversion over multiples. Two elementary bounds are

~~~math
 \sum_{q\mid j}\phi(q)\chi(q)\ll j\chi(j),\qquad
                \frac j{\phi(j)}\sqrt{\chi(j)}\ll\ln(2M).
~~~

For $p>M$ write $c_p=(1-1/p)^4$. The ratio in the first estimate on $p^a$ for $a>0$ is $1+(1-c_p)/(p^a c_p)=1+O(p^{-2})$. In the second estimate only primes through $M$ can increase the product, with the claimed bound by the reciprocal prime estimate. It follows that

~~~math
   V(I_i)\ll\sum_j j\chi(j)|b_j|
       \ll\ln(2M)\sqrt{V(I_{i+1})}\ e^{C_6/\delta_i^6}\sqrt{E/U}.
~~~

As in the [initial segment iteration (5)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#a-finite-calculation-with-integer-cycles), iterate the square roots using $V(I_i)\le N^2$ and $\sum_i2^{-i}\delta_i^{-6}<\infty$. Thus $V(I_0)\ll\ln^2(2M)E/U$.

It remains to insert $\chi$ into the coefficient estimate. For the original $f$, the map from $b$ to $a$ on a valuation coordinate at $p>M$ sends $b_0$ to $b_0-(1-c_p)b_1$ and $b_j$ to $c_p b_j$ for $j\ge1$, by the definition as a sum over multiples. Take input weight $\sqrt{\phi(q)}$ and output weight $\sqrt{\phi(q)/\chi(q)}$. The normalized local matrix has diagonal $1,\sqrt{c_p},\sqrt{c_p},\ldots$ and only one off-diagonal entry, $-(1-c_p)/\sqrt{p-1}$ in row zero and column one. Its norm is at most $1+O(p^{-3/2})$. These costs have bounded product. Including also $\sqrt{U+\ln(N/q)}$ on both sides costs at most an extra factor $\sqrt{1+(\ln p)/U}$ on this off-diagonal entry, still summable. All maps only lower valuations, so intermediate indices remain at most $N$.

Consequently $\sum_q(\phi(q)/\chi(q))(U+\ln(N/q))|a_q|^2\ll E$. This proves the first bound of (1), and Cauchy–Schwarz on $\mathcal D(I_0)$ with the bound on $V(I_0)$ proves the second.
