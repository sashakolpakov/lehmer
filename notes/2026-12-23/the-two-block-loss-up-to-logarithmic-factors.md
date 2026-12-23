# The two-block loss up to logarithmic factors

Let $B=2^n$. In the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) the prime is in $(2^{B^3},2^{B^6}]$ and the multiplier $x$ has order at least $`\lceil\log_2 p\rceil`$. An input passes at $r$ if the log number of different arrays, obtained from **one** word of $B$ bits by reading all the residue lists at strides through $r$ at $x$, is at most $\lambda B$, where $\lambda=(\ln 2)/150$. Write $`t=T_n`$ for the largest passing stride and

~~~math
   S_m(x)=\ln\left|\sum_{i=0}^{m-1}\{0,x^i\}\right|,
   \qquad
   P_n(j)=\max_{\text{inputs passing at }t-j}
                 \frac{2S_B(x)-S_{2B}(x)}{S_B(x)} .
~~~

Use the same prime and multiplier at both lengths. We only use $`P_n(j)`$ when $`0\le j<t`$.

## The scale of the loss

Put

~~~math
       n^+=n+\lceil10\log_2(n+2)\rceil,\qquad
       K=T_{n^+}-t+1,\qquad J=1+\lfloor t/n\rfloor,\qquad Z=\ln t.
~~~

**Theorem.** Suppose uniform exponential growth fails, equivalently $`T_n\to\infty`$. Then outside a single set of indices of natural density zero,

~~~math
 \boxed{\displaystyle
     P_n(0)\le P_n(J),\qquad
     (1-o(1))\frac J{t^2}\le P_n(J)
           \ll\frac{J}{t^2}Z^{2100}.}                                  \tag{1}
~~~

The same assertion holds with $K$ in place of $J$. All logarithmic exponents here are chosen for convenience. The lower bound uses the indicated smaller number of strides, with the original cutoff and the original word length. We also obtain the upper bound at **every** input passing at the exact maximum.

In particular, along the indicated indices if $n=t^{b+o(1)}$ for fixed $b\ge1/3$, then

~~~math
                    P_n(J)=t^{-1-\min(b,1)+o(1)}.
~~~

The fastest allowed growth $t=n^{3+o(1)}$ gives exponent $-4/3$. On the same set of indices $`P_n(0)\ll t^{-4/3}Z^{2100}`$. Thus forcing a relative loss at least $t^{-4/3+\epsilon}$ for any fixed $\epsilon>0$ on **one** input passing at $t-J$ on a set of positive upper density suffices for uniform growth, allowing a bounded-$`t`$ alternative there. Alternatively it would suffice to force $`P_n(J)\ge (J/t^2)Z^{2101}`$ under those quantifiers. This last condition is separated from the proved lower bound by a power of the logarithm.

The proof gives a stronger upper bound at every shorter length. For a pass at $t-j$, $0\le j\le\max(J,K)$, write $H$ for the log Mahler measure of its lift. On the same indices,

~~~math
 \boxed{\displaystyle
    0\le S_m(x)-mH\ll
        B\,\frac{K+j}{t^3} Z^{2050}
                  \qquad (1\le m\le B).}                            \tag{2}
~~~

Consequently the normalized rate $`tS_m(x)/m`$ converges to $\lambda$ uniformly for $B/t^\gamma\le m\le B$ for each fixed $`0<\gamma<4/3`$. The same range holds for the ratio parameter in [the joint count for many powers](ordinary-counts-at-shorter-lengths-and-many-powers.md#finite-consequences) at the exact maximum.

## A local estimate

In the proof first use $t$ for **any** initial passing stride tending to infinity. Suppose stride $t+K$ fails everywhere at $n^+$, with $1\le K$, and $t\ll(n/\ln n)^3$. We write

~~~math
           Z=\ln t,\qquad R=Z^{20},\qquad \delta=\ln R/\ln t .
~~~

We prove the upper bound (2) at $j=0$ if

~~~math
           K\le R,\qquad\text{or}\qquad
       K\le t^{2/3}R\ \text{ and }\ nK\le tR .                         \tag{3}
~~~

The small case follows immediately from [the earlier estimate (3)](ordinary-counts-at-shorter-lengths-and-many-powers.md#finite-consequences). We can in fact use it through $K\le R^{20}$, since $K^2 Z^{26}\le K Z^{426}$ there. For using a later failure at $t+K$ instead of a maximum at the initial width see [the passage and failure argument](an-abel-limit-for-the-loss-from-joining-two-ordinary-blocks.md#when-the-maximum-grows-without-bound).

Henceforth use the second condition in (3) with $K>R^{20}$. We follow the [two-prime test](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#the-contradiction-assumption). Its starting estimates use only $K\le t^{7/10}$. The lift is $P(X^e)$ with $P$ irreducible of degree $d$ and log measure $H$, $L=\lceil B/e\rceil$, and

~~~math
    tH=\lambda+O(K/t),\qquad d\ll LK/t^3,\qquad
    H/h_B=1+o(1),\qquad h_B\asymp 1/t,
~~~

where $`h_B`$ is the least positive log measure of a unit through degree $B$. Every prime exponent preserves the degree of a root of $P$.

At $s\asymp t/Z$ use the fitted polynomial $G=QNC$ with $`Q=\prod_{i\le s}P(X^i)`$, $N$ entirely nontorsion and $C$ cyclotomic. Use

~~~math
     w=Ls^9,\qquad W=Ls^{11}t^8,\qquad
     D_0=LK/t,\qquad D=\deg G,\qquad X=s^2 J_P(w).
~~~

Here $`J_F(v)`$ is the log covolume of the first $v$ coefficient shifts of $F$ minus $`v H_F`$, with $`H_F=\ln M(F)`$. Write $`d_F=\deg F`$ and $`L_F=J_F(W)+d_F`$. The increase in $W$ by $t^8$ costs only an absolute factor by [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density), since $D\le L$. In particular

~~~math
          D\le L_G\ll D_0 Z^4,\qquad H_N\ll K/t .
~~~

Also $`D_0\gg t^2`$ since $d\ge1$. We claim

~~~math
                        X\lt D_0 R^{100}                               \tag{4}
~~~

for all sufficiently large $t$. Suppose the reverse along some sequence.

Use the [circle pairing, pushforwards and optimizer bounds](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) at $W$. Thus $\mathcal B$ uses the kernel $`-\ln|1-e^{2\pi i x}|`$ in turns, $`\|f\|^2=\mathcal B(f,f)`$, $`f_a`$ is pushforward by multiplication by $a$ and $`a^*f(x)=af(ax)`$. The measure $`\mu_F`$ is the sum of the Poisson measures at the folded roots. Its optimizer $`\nu_F`$ has mass $`d_F`$, cap $`W+d_F`$, squared norm at most $`2L_F`$ and potential error $`\delta_F\ll L_F/W`$. For a nonnegative test $f$,

~~~math
    -\|f\|_1\delta_F\le\mathcal B(\mu_F-\nu_F,f)
                                    \le\|f\|_\infty\delta_F .
~~~

Use $`\nu,\delta_P`$ for the optimizer of $P$ and its potential error at $w$. Set $`A=\|\nu\|^2`$, $`\xi=d(H+\delta_P)`$ and $`\rho=\sum_{i\le s}i^*\nu`$. We have

~~~math
  A\sim 2X/s^2,\qquad \delta_P\ll X/(Ls^{11}),\qquad
       \boxed{\xi/A\ll t^{-4/3}},\qquad
       \|\rho\|^2+L_Q+L_{NC}\ll X .                                 \tag{5}
~~~

For the boxed bound, the [angular lower estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) and $w\ge\lceil dH^{-9}\rceil$ give $`J_P(w)\gg d t^{1/3} Z`$. This supplies the extra power saving for projected frequencies. The other bounds follow as in the starting estimates of the two-prime test, since $s^3\xi\ll Xt^{-1/3}$, $D=o(X)$ and the width comparison applies. In particular $`L_{NC}\ll L_G+L_Q`$ by product comparison.

One can also dispense with the angular lower estimate in this proof. The assumption $`X\ge D_0R^{100}`$ and $`d\ll D_0/t^2`$ give $\xi/A\ll 1/(tR^{100})$ directly. In the estimates below one may substitute this for $t^{-4/3}$, using $U^2=o(t)$ and the weaker variant of the overlap bound.

## Separating the factors only to the accuracy needed

We first prove

~~~math
                 L_N+L_C\ll X+D_0\sqrt K\,Z^6 R .                        \tag{6}
~~~

Use [the proof by averaged correlations](separating-cyclotomic-factors-by-averaging-powered-correlations.md#the-mean-of-the-pushed-densities) with $T=t/\sqrt K$. Here $\ln W\ll n$, $T\le t$ and $`n/T\le R/\sqrt K<R^{-9}`$. The number of irreducibles in $N$ with multiplicities is $O(K)$ by the bound on $`h_B`$. With $`Y=X+L_N`$, the squared norm of the average of $`(\nu_N)_p`$ over primes in $[T,2T]$ is

~~~math
  o(Y)+O\left(TDK/t+nDK Z^2/T+W^{-1}\right)
        \le o(Y)+O(D_0\sqrt K\, Z^6 R).
~~~

The diagonal error in the first term is $`O(n Z^2 L_N/T)=o(Y)`$. In the separation argument the auxiliary term divided by $Y$ is $O(\sqrt{nZ/T})+o(1)$, and the remaining errors are $o(Y)+O(TDK/t)$. It follows by the same absorption that $`L_N+L_C\ll X+D_0\sqrt K\, Z^6 R`$.

We need an identical separation on a short list of other polynomials. Put $`P_*=R^{1/2}`$ and use primes $`l\in[P_*,2P_*]`$. For any polynomial $F$, sort the multiplicities of the $l$ preimages of each point in decreasing order, including zeros. The $`j`$th powered layer has as multiplicity at that point the $`j`$th entry. For a fixed $j$ the layer of $NC$ is the product of the corresponding layers of $N,C$, since their powered roots are disjoint. At every $l/2\le j\le 3l/4$ the torsion layer is $`C'_l`$ with multiplicity $`c_{li}`$ at order $i$, where $`c_i`$ is the original multiplicity at order $i$. Indeed at most one of the preimages has order different from $li$.

Choose **the same** middle index for $NC,N$, writing $`R_l=N_l C'_l`$ for the corresponding layer of $NC$. Then we can arrange

~~~math
 \begin{aligned}
     L_{R_l}&\ll X/l,\qquad
     L_{N_l}\ll (X+D_0\sqrt K\,Z^6 R)/l,
     \\ d_{N_l}&\le 2D/l,\qquad H_{N_l}\le 2H_N .
 \end{aligned} \tag{7}
~~~

Indeed the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at row length $2W$ and width comparison give a summed cost $`O(L_F+l D H_N)`$ for $F=NC,N$. This uses that the layer degrees sum to $`d_F`$ and their log measures to $`l H_N`$. Both lists decrease, giving the last two bounds at every middle index. The extra term is $o(X)$ by the contradiction assumption. Averaging the two costs divided by their respective bounds gives the common choice.

## Testing two ranges of primes

Put

~~~math
         U=t^{1/3}R^{10},\qquad V=s/U .
~~~

Take primes $q\in[U,1.1U]$ and $r\in[.6V,.8V]$. The ranges are disjoint for large $t$, with $`s/2<qr<s`$. Apply the [nonfull fiber estimate (1)–(2)](compressing-nonfull-fibers-before-averaging-prime-powers.md#statement) in the $q$ interval simultaneously to $M=N$ and to all $`M=N_l`$. Each satisfies $`d_M\le D`$, $`H_M\ll K/t`$, $`L_M\ll X+D_0\sqrt K\,Z^6 R`$. At most $O(R^{1/2})$ lists are used. After their exclusions we retain a common set $\mathcal P$ of $\asymp U/Z$ primes. Let $\mathcal R$ be all the $\asymp V/Z$ primes of the second interval. Put

~~~math
        \psi=\sum_{r\in\mathcal R}r^*\nu,\qquad
        \chi=\sum_{q\in\mathcal P}q^*\psi .
~~~

For distinct integers $a,b$ we have $`\mathcal B(\nu_a,\nu_b)\le(a+b)\xi`$ by the distinct heights of powers. For any prime $p$ the rotation bound gives $`\|\nu_p\|^2\le A+2p\xi`$ and for any integer $a\ge1$ we have $`\|\nu_a\|^2\le aA`$. The [diagonal and gcd calculation](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#a-test-on-products-of-two-primes) now gives

~~~math
    \|\chi\|^2\ll X,\qquad \|\psi\|^2\ll X/U^2,\qquad
                     \mathcal B(\mu_{NC},\chi)\le -cX/Z^2.          \tag{8}
~~~

To see the parameter dependence, the diagonal of $\mathcal B(\rho,\chi)$ contributes $\sum qr A\gg X/Z^2$. The coprime terms lose at most
$O(X\sqrt{1/U+s^3\xi/X})$ up to $O(X/U+s^3\xi)$. The terms of gcd $q$ or $r$ lose $O(X\sqrt{1/V+V\xi/A}+X\sqrt{1/U+U\xi/A})$. These estimates only use the two prime counts, $UV=s$ and $2qr>s$. All losses are $o(X/Z^2)$ by (5). The lower potential error for $`\mu_Q`$ is $`O(Ds\delta_P)`$. The upper bound on the pairing of $`\mu_G`$ uses the cap $O(Ls^{11})$ of $\chi$ and gives $`O(\sqrt{XL_G}+L_G)=o(X/Z^2)`$.

## The nontorsion contribution at all the required powers

We claim, for $M=N$ or any $`N_l`$ and $a=1$ or any prime in $`[P_*,2P_*]`$,

~~~math
                    |\mathcal B(\mu_M,\chi_a)|\ll X/R.              \tag{9}
~~~

Since $a$ is coprime to all test strides the pairing is
$`\sum_{q,r}\mathcal B((\mu_M)_{qr},\nu_a)`$. Call an irreducible full at $p$ if it is a polynomial in $X^p$.

**Nonfull at $q$.** Write $`U_q`$ for the product of these factors of $M$ with multiplicities. Apply the nonfull fiber estimate to $`\sum_q\mathcal B((\mu_{U_q})_q,\psi_a)`$. Its cost parameter satisfies

~~~math
   Y=U L_M+U^3 DK/t+nDK R^2 Z/U,\qquad
                   Y+U^2/W\ll U^2 X R^{-7}.
~~~

Indeed $`L_M/(UX)\ll 1/U+Z^6 R^{-99}\sqrt K/U`$,
$UDK/(tX)\ll R^{11} Z^4/R^{100}$, and $nK/U^3\le R^{-29}$. Since $`\|\psi_a\|\ll\sqrt{a X}/U`$ and $`\|\psi_a\|_\infty\ll w V^2\ll W/U^3`$, the contribution is $O(X/R)$.

**Full at $q$ but nonfull at $r$.** For each irreducible $F\mid M$ write $`m_F`$ for its multiplicity and $`k_F`$ for the number of retained $q$ at which it is full. Fix one such $q$. If $`k_F\ge3`$ take $b$ to be the product of two other such primes, otherwise take $b=1$. Then $`F=F_0(X^{qb})`$ for an irreducible $`F_0`$ of degree $`d_F/(qb)`$ and log measure $`H_F`$. Let $`\mathcal R_F`$ be the $r$ at which $F$ is nonfull. They are also nonfull for $`F_0`$. By coprimality with $b$ the contribution before multiplying by $`m_F`$ is

~~~math
                      q\sum_{r\in\mathcal R_F}
                              \mathcal B((\mu_{F_0})_r,\nu_{ab}).
~~~

Set $`u_F=H_F/h_B`$. Each powered root of $`F_0`$ has at most $`u_F`$ preimages for each $r$ by the relative norm argument. Different $r$ give disjoint images by height. Therefore the [powered correlation bound (2)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) gives

~~~math
   \left\|\sum_{r\in\mathcal R_F}(\nu_{F_0})_r\right\|^2
            \ll V(n+V^2/t)\,\frac{d_F u_F}{qb}.
~~~

Here $`L_{F_0}\ll n d_{F_0}`$ by irreducibility and the multiplicity bound, so the potential term is absorbed, as is $V^2/W$. Also $`\|\nu_{ab}\|^2\le a(A+2b\xi)`$ because powering by $b$ preserves the degree by [the coprime degree bound](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#how-many-powered-images-have-to-be-separated) and $`H/h_B<2`$.

The replacement errors summed over all $q,r,F$ cost $O(UV^2(w+d)nD/W)$, using $`\|\nu_{ab}\|_\infty\le w+d`$. For the main terms use $`\sum_F m_F\sqrt{d_F u_F}\ll\sqrt{DK}`$. The squared cost divided by $X^2$ is at most a constant times

~~~math
      a\,\frac{D}{X}
         \left(\frac{nK}{s}+\frac K{U^2}\right)
                  \max_F k_F^2(1/b+t^{-4/3}).
~~~

This is $o(R^{-2})$. The maximum is bounded since $`k_F\le O(U)`$ and $b\asymp U^2$ for $`k_F\ge3`$. The other factors use (3) and $D/X\ll Z^4 R^{-100}$.

**Full at both primes.** The [overlap bound for the two Fourier projections](overlapping-fourier-projections-at-two-full-primes.md) gives, in absolute value,

~~~math
        O\left(\sqrt{a A s n D K}
                         + nD s^2(w+d)/W\right)=O(X/R).
~~~

Indeed the square of the first term divided by $X^2$ is $O(a Z nKD/(tX))$. The overlap estimate counts which of $q,r$ can be recovered from the Fourier frequency. This step permits a single factor full at many primes in both intervals. These three estimates prove (9).

## Cancelling the cyclotomic layers

For $`P_*\le l\le 2P_*`$ prime, use divisibility
$`C\mid C(X^l) C'_l(X^l)`$ as in [the cyclotomic comparison (15)](the-ordinary-rate-at-every-maximizing-input.md#the-remaining-factors-cannot-give-the-required-cancellation). The quotient is cyclotomic of degree $O(lD)$. Its upper pairing against $\chi$ costs $`O(lDs(H+\delta_P))`$ by the folded resultant and the potential estimate for $P$. Consequently

~~~math
 \begin{aligned}
  \mathcal B(\mu_C,\chi)
   &\ge \mathcal B(\mu_C+\mu_{C'_l},\chi_l)
                       -O(lDs(H+\delta_P))
   \\ &=\mathcal B(\mu_{NC}+\mu_{R_l}-\mu_N-\mu_{N_l},\chi_l)
                       -O(lDs(H+\delta_P)) .
 \end{aligned}                                                       \tag{10}
~~~

In the last line use (7). The terms with $`N,N_l`$ cost $O(X/R)$ by (9). The quotient cost is $o(X/Z^2)$.

The [small prime calculation](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#the-cyclotomic-part) applies unchanged since these primes are below both windows. For two such primes $l,h$ it gives

~~~math
         \mathcal B(\chi_l,\chi_h)
                     \le O(X)\mathbf1_{l=h}+O(P_*s^3\xi).
~~~

In particular $`\|\chi_l\|\ll\sqrt X`$, and the squared norm of the average is $`O(X\ln P_*/P_*+P_*s^3\xi)=o(X/Z^4)`$. Replace the two remaining measures in (10) by their optimizers from below. The errors are $O(DX/W)$. The $`R_l`$ term costs $O(X/\sqrt l)=o(X/Z^2)$ individually by (7), and the $NC$ term costs $o(X/Z^2)$ after averaging since $`L_{NC}\ll X`$. Thus $`\mathcal B(\mu_C,\chi)\ge-o(X/Z^2)`$. This uses both layers of (7), avoiding a loss from the potentially large bound (6) on $`L_C`$.

Combining with (9) for $M=N,a=1$ contradicts (8). This proves (4).

## From the estimate to the two counts

Since $s\asymp t/Z$, (4) gives $`J_P(w)\ll LK Z^{2002}/t^3`$. The [projected cube and residue list argument](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#back-to-binary-counts) adds $O(d\ln(2L/d))=O(LK Z/t^3)$ before multiplying by $e$. Since $eL\le2B$, this proves (2) at $j=0$ under (3). The same error parameter $K Z^{2050}/t^3$ can be used in the [joint estimate (11)](ordinary-counts-at-shorter-lengths-and-many-powers.md#reading-the-same-word-at-different-powers), which uses only this ordinary estimate after concatenation and the exact norm test.

Return to $`t=T_n\to\infty`$ and $`K=T_{n^+}-t+1`$. Outside a set of natural density zero,

~~~math
                 K\le 1+\frac{t\ln^4 n}{n}.                          \tag{11}
~~~

In fact the sum through $N$ of $\min(1,(K-1)/t)$ with $t>0$ is $O(\ln^2(2N))$ by [summing log increments](from-the-maximal-stride-to-one-ordinary-sum.md#the-logarithmic-weight). A late violation contributes at least $\ln^4 N/N$ for $n\le N$ by eventual monotonicity.

For $0\le j\le\max(K,J)$ put $r=t-j$ and $k=K+j$. If $K=J=1$ then $k\le2$. Otherwise $n\le t\ln^4 n$, so $\ln n=O(Z)$ and $k\ll (t/n)Z^4$. Also $n\gg t^{1/3}$, so $k\ll t^{2/3} Z^4$ and $r\sim t$. Thus (3) holds with $r,k$ in place of $t,K$. The later stride $r+k=t+K$ fails, so the local bound proves (2) uniformly, and $`S_B/B\sim H\sim\lambda/t`$. Since $`S_{2B}\ge 2BH`$ by the norm and volume bounds, and $K\ll J Z^4$, we obtain both upper bounds in (1). For the version with $K$ use $k=2K$ directly. The length and joint consequences follow from $t^{1+\gamma} K Z^{2050}/t^3=o(1)$ for $`\gamma<4/3`$.

Finally take either $j=J$ or $j=K$. The [lower construction for the shorter stride](an-abel-limit-for-the-loss-from-joining-two-ordinary-blocks.md#producing-the-loss-at-the-shorter-stride) uses only $1\le j=o(t)$ and the rate and measure floor estimates at the original maximum. Starting from a stripped minimizing input at $t$, it takes successive square roots until the ordinary excess per position reaches $(1-o(1))jH/(r(r+1))$, unless that threshold already holds. The input still passes at $r$ and the loss from joining two blocks recovers at least $1-o(1)$ times this excess multiplied by $B$. The lower bound in (1) follows.

Thus the positive bound for the shortened list has the correct power of $t$ up to logarithmic factors under failure. The unresolved step is to rule out the simultaneous behavior of these finite counts as $t$ grows without bound.
