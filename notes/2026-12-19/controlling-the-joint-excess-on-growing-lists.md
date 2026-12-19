# Controlling the joint excess on growing lists

The cost of all dependencies in a growing family of prime progressions is still at most one two-block loss, up to a vanishing relative error, when the logarithm of the product of the primes is sufficiently small. This strengthens the [fixed-list bound](one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md) and allows all the powers in the list to tend to infinity. There is also a uniform estimate for **every subset** of a longer interval if any power in that interval has a collision on the nontorsion roots.

## Finite counts and range

At $n=2^j$ take any ordinary minimizing prime and multiplier $(p,x)$ as in [the fixed-list theorem](one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md#finite-data-and-the-result). Thus $p$ has $n^2$ bits, $x$ has order at least $n^2$, and we minimize the number $Y_n(x)$ of distinct subset sums of the first $n$ powers, beginning with one. Put

~~~math
 \begin{aligned}
    S&=\ln Y_n(x),\qquad s=S/n,\qquad b=1-\frac{\ln Y_{2n}(x)}{2S},
      & Q&=2\ln Y_{n/2}(x)-S,
    \\ \Lambda&=\ln(1/s),\qquad L=\min(\Lambda,1/b),
      & K&=L^{1/10000}.
 \end{aligned}
~~~

The statements are uniform for sufficiently small positive $s,b$. The small exponent is chosen to keep ample room in all error estimates. Write $V_m(I)$ for the log number of joint values of $(W(x^i))_{i\in I}$ when $W$ ranges over binary polynomials of width $m$. For any nonempty set $I$ of distinct integers in $[1,K]$ use widths

~~~math
                 n/K^2\le m\le n,\qquad (m-1)\max I\lt n .
~~~

Put

~~~math
 \begin{aligned}
    D(I)&=\sum_{i\in I}(S-\ln Y_{\lceil n/i\rceil}(x^i)),
    \\ B_m(I)&=\sum_{i\in I}\ln Y_m(x^i)-V_m(I),
    \\ M(I)&=\max\left\{
          \max_{d\ge2}\#\{i\in I:d\mid i\},
          \max_{a>b'\ge1}\#\{(i,k)\in I^2:i/k=a/b'\}
                           \right\}.
 \end{aligned}
~~~

Both losses $D(I), B_m(I)$ are nonnegative. For the first one insert zeros into the progression and use width $n$.

**Theorem 1.** Suppose all members of $I$ are coprime to six. For every integer $t\ge2$ such that $(\prod_{i\in I}i)^t\le K$,

~~~math
       \boxed{\displaystyle
        D(I)+\cos^2\!\left(\frac{\pi}{t+1}\right) B_m(I)
                         \le M(I)Q+O(Q/K^{20}).}                      \tag{1}
~~~

In particular if $I$ is pairwise coprime with $\sum_{i\in I}\ln i=o(\ln L)$, then $D(I)+B_m(I)\le(1+o(1))Q$. The list can consist of **all** primes from five through any $y=o(\ln L)$, by the elementary Chebyshev bound. The stronger joint support conclusion in this case is

~~~math
       \boxed{\displaystyle
         V_m(I)\ge \frac mn(S-Q)\sum_{i\in I}i+(|I|-1-o(1))Q.}        \tag{2}
~~~

For example $m=\lfloor n/y\rfloor$ works for the growing prime interval. The linear term and the error scale in (2) are both measured at the original multiplier. The loss in (2) is bounded in absolute units of $Q$ as the number of terms increases.

Use $P$ for the nontorsion part, with multiplicities, of the common polynomial at the minimizing lift as defined below. The same results hold if we replace the condition on six by injectivity on the distinct roots of $P$ at $`\mathop{\mathrm{lcm}}(I)`$. For (2) retain the pairwise coprimality and product conditions. On the [nonexceptional small-loss indices](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths) we can also use $m=n$ in all the count estimates.

**Theorem 2.** Every power through $K$ coprime to six acts injectively on the distinct roots of $P$. If **any** power through $K$ fails injectivity, then simultaneously for all $I\subseteq[1,K]$ and the indicated widths,

~~~math
                       \boxed{B_m(I)\ll Q/K^{20}.}                     \tag{3}
~~~

Here there is no product, coprimality or injectivity condition on the list itself. In this case (1) with coefficient one on $B_m(I)$ holds whenever $`\mathop{\mathrm{lcm}}(I)\le K`$ acts injectively.

## Estimates with room for growing powers

Use the [lift and power fiber notation](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound). At the minimizing unit $\alpha$ let $P$ be the nontorsion part of the full gcd at threshold $\ln\sqrt2$. Set

~~~math
       H=\ln M(P),\qquad X=S-nH,\qquad D=\deg P,\qquad a=X/S.
~~~

Write $`d_A,h_A,E_A(w)`$ for degree, log Mahler measure and log volume of $w$ coefficient shifts minus $w h_A$. Abbreviate $`E_A=E_A(n)`$. The [two-block estimates (3), (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [removal of the cyclotomic factors](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) give

~~~math
                 D\ll X/\Lambda,\qquad E_P\ll X,\qquad a\le3b.
~~~

In particular $X\gg\Lambda$ and $n\ge X/s$. For all $v\le K^{103}$, $va=o(1)$ and $v s=o(1)$. Thus the [fiber theorem (1)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound) and [powers comparison (13)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers) give a common fiber size $r(v)\mid v$ and equal multiplicities inside each fiber. Denote by $G_v$ the polynomial on the powered roots with maximum multiplicities. Then

~~~math
     d_{G_v}=D/r(v),\qquad h_{G_v}=vH/r(v),\qquad E_{G_v}\ll X,
     \qquad \gcd(G_v,G_w)=1\quad(v\ne w).                             \tag{4}
~~~

The last assertion uses the same range for both indices. Put

~~~math
      U=\frac12\sum_{P(z)=0}\ln^+\left(
                          \frac{\min(n,1/|\ln|z||)}{D}\right)
~~~

with repetitions and $1/0=\infty$.

### Angular errors

Use the densities $w_A$ and the real scalar product of [the angular comparison (10)–(12)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess). Denote angular pushforward by $\pi_v$, with adjoint $`\pi_v^* f(t)=v f(vt)`$. We give the quantitative bookkeeping for the uses below. Allow polynomials of degree at most $K^{300}X/\Lambda$, excess at most $K^{300}X$, and log measure at most one. These conditions are imposed separately at each embedding when averaging over a cyclotomic field.

For each such polynomial the folded root measure $\mu_A$ and optimizing density satisfy

~~~math
 \begin{aligned}
    0\le w_A&\le 2n,\qquad
    \tfrac12\|w_A\|^2=E_A+O(K^{300}X/\Lambda),
    \\ |\langle\mu_A-w_A,f\rangle|
          &\ll K^{300}(X/\Lambda)\|f\|_\infty/n .
 \end{aligned}                                                        \tag{5}
~~~

The latter is the pairing by logarithmic potential. These are (11) in that comparison with the [saturated-interval bound (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals), since $\ln(n/d_A)\gg\Lambda$. The [additive width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives, for $n/K^{105}\le u\le K^{105}n$,

~~~math
        |E_A(u)-E_A|\ll d_A+(E_A+d_A)(1+\ln K)/\Lambda .             \tag{6}
~~~

For smaller widths than $n$ use monotonicity to bound the earlier excess.

Any exact signed sum identity between the root measures with at most $K^{300}$ terms, each optionally translated or transformed by one of $`\pi_v,\pi_v^*`$ for $v\le K^{300}$, holds between densities up to norm $O(K^{-3000}\sqrt X)$. Indeed pair the difference with itself and replace each measure in one slot using (5). Moving a transformation onto the other slot costs at most $K^{300}$ in supremum norm, and the test before moving it is bounded by $2K^{600}n$. Thus the squared error is $O(K^{1500}X/\Lambda)$. The folded measure identities are exact for products, summed root powers, and substitutions. We use these estimates also for constant polynomials with zero density.

For coprime monic integral polynomials in this range, provided their product is in range too,

~~~math
                   \langle w_A,w_B\rangle\le O(K^{-2000}X).           \tag{7}
~~~

The same holds after averaging over embeddings for a pair of coprime monic polynomials over cyclotomic integers. Use the [common-width inequality](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) at $2n$ and drop the nonnegative average log resultant. Its degree correction is $O(K^{300}X/\Lambda)$, and (6) applies to both inputs. Use the product formula just established. Below we check size bounds before using these rules. Pairs with each degree and excess bounded by $K^{200}$ times $X/\Lambda$ and $X$, respectively, have a product satisfying the required degree and excess bounds by the signed estimate (6) of the common-width reference.

### A quantitative projected volume formula

At any native reading used here, of width $w$, log support $S'$ and rate $\sigma=S'/w$ tending to zero, write $F'$ for its full gcd at threshold $\ln\sqrt2$ and $X'=S'-wh_{F'}$. Then the [projected volume formula (4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) has error

~~~math
      S'=D_w^{F'}+\ln V_w^{F'}+O\left(X'(\ln(1/\sigma))^{-1/4}\right), \tag{8}
~~~

where $D_w^{F'}$ is log determinant of the fitting multiples and $V_w^{F'}$ is projected cube volume modulo the projected relations. The same proof works for a remainder reading modulo a monic integral polynomial with unit constant term, as verified in [the remainder version](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess).

For detail on the rate, put $T=\ln(1/\sigma)$ in the proof of the projected volume formula. Use its notation (6)–(15) locally. Set

~~~math
      \epsilon=T^{-1/4},\qquad b_0=\lceil T^{1/4}\rceil,\qquad
      \lambda=e^{-\sqrt T},\qquad J=\lceil C/\epsilon\rceil .
~~~

Here $b_0$ is the repetition number called $b$ there. In the [relative Gaussian estimate (2)–(4)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), the coefficient at $a=1/\sqrt2$ and Gaussian width of order $b_0^{-1/2}$ is $O(e^{-c b_0})$. This follows from both the geometric logarithm and the derivative series in its proof. The weakly stable lattice bound at width of order $\sqrt{b_0}$ costs $O(\ln(2b_0))$ per codimension. Thus (6) there holds with $C_\epsilon=O(\ln(2b_0))$, and $(1+C_\epsilon)/\ln(1/(2\lambda))\le\epsilon$ eventually.

The first active length is $O(X'/\lambda)$ by (7) there, since $\sigma\le\lambda/96$. The longest length tested in (9) there is $O(X'\exp(O(\sqrt T)))$, below $w$ and with linear contribution $o(\epsilon X')$ since $h_{F'}\le\sigma$. The total increase after subtracting the linear term is $O(X')$ with absolute constant. Thus $J$ as chosen suffices for (9) with $C$ a large absolute constant. The subsequent entropy and rounding estimates (10)–(15) have absolute constants, with the selected codimension $O(\epsilon X')$ and original codimension $O(X'/T)$. This proves (8).

## Uniform joint count formula

For **every** $I\subseteq[1,K]$ as above let $l=|I|$, $`A=\prod_{i\in I}G_i`$. We claim

~~~math
    \boxed{\displaystyle
      V_m(I)=mH\sum_{i\in I}\frac{i}{r(i)}
                +E_A+U\sum_{i\in I}\frac1{r(i)}
                +O(X/K^{40}).}                                      \tag{9}
~~~

In particular the error is per list. There is no need to assume injectivity, even at a single index of $I$.

### Discarding the extra cyclotomic factors

First consider $L_m[A]$, the log number of binary remainders modulo $A$. We have $h_A\le K^2s$, $d_A\le KD$, and $E_A\ll K^2X$ by (4) and the signed combination bound. The [recurrence estimate (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) applied to each factor separately gives $L_m[A]\le m h_A+O(KX)$. Hence $L_m[A]/m\ll K^3 s$ and the logarithm of the reciprocal rate is at least $\Lambda/2$. The full gcd $F'$ for these remainders is a multiple of $A$. Using the [full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), its excess $X'=L_m[A]-m h_{F'}$ and its minimizing codimension $D'$ satisfy

~~~math
     0\le X'\ll KX,\qquad d_{F'}\le D'\ll KX/\Lambda,
      \qquad E_{F'}(m)\ll KX,\qquad E_{F'}\ll KX .
~~~

The last step uses the width comparison starting at $m$, as in (6). For $C=F'/A$ we have $E_C\ll K^2X$ by the signed estimate and $n h_C\ll K^3X$. A nontorsion root would give $S\ll K^3X$ by the [minimality comparison (4)](one-representative-per-power-fiber-at-a-binary-minimum.md#statement), impossible since $K^3a=o(1)$. Thus $C$ is cyclotomic, possibly one.

We show

~~~math
                       E_C+|E_{F'}-E_A|\ll X/K^{44}.                 \tag{10}
~~~

The issue is a possible negative angular pairing between $A$ and $C$. We use a large collection of auxiliary primes $p'$ between $K^{100}$ and $4K^{100}$. There are $\gg K^{100}/\ln K$ by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Let $A_{p'}$ raise the roots of $A$ to the power $p'$ with **summed** multiplicities. We have

~~~math
            A_{p'}=\prod_{i\in I}G_{ip'}^{\,r(ip')/r(i)},
                    \qquad r(ip')\mid i .
~~~

Indeed the first identity counts original roots per fiber using equal multiplicities. For the second, $r(ip')\mid ip'$ and by [the arithmetic bound (1)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound) each prime factor of $r(ip')$ is either two or divides $\ell-1$ for some prime $\ell\mid ip'$. Hence $p'$ cannot divide $r(ip')$. This avoids any need to impose simultaneous injectivity at the auxiliary primes. In particular $E_{A_{p'}}\ll K^4 X$ by (4) and the signed estimate. These polynomials are pairwise coprime by (4), since $ip'=jp''$ would force $p'=p''$ for such primes and $i,j\le K$.

For clarity use $r=p'$ locally in the cyclotomic splitting. Write $`C=\prod\Phi_u^{a_u}`$ and $`K_j=\prod_u\Phi_u^{a_{r^ju}}`$, with $K_{j,0}$ its part of orders prime to $r$ and $`C_0=K_{0,0}`$. The [splitting proof (13)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#splitting-a-cyclotomic-product-at-one-prime) gives

~~~math
       d_{K_j}+E_{K_j}\ll
         K^2 X r^{-j}\left(1+\frac{1+j\ln r}{\ln(n/d_C)}\right)
                                                        \quad(j\ge1).
~~~

For $C=1$ take (10) directly. This estimate uses the middle $r^j-2r^{j-1}$ identical layers and the log width comparison for arbitrary larger widths. Its constant is absolute. The exact identity
$`K_j K_{j+1,0}=K_{j,0}K_{j+1}(T^r)`$
expresses $C_0$ as $C$ times the product of $`K_j/K_j(T^r)`$ for $j\ge1$, and similarly starting at $K_1$. The signed estimate gives

~~~math
          E_{C_0}\ll K^2X,\qquad E_{K_1}+E_{K_{1,0}}\ll K^2 X/r ,
~~~

since the sum of square roots of the bounds for $K_j(T^r)$ starting at $j=1$ is $O(K\sqrt X)$ and starting at $j=2$ it is $O(K\sqrt{X/r})$. The degrees of $K_j(T^r)$ are $O(d_C)$ by the same layer count. The polynomials $C/C_0$ and $`J_r=C_0(T^r)/C_0`$ have degree at most $O(r d_C)$ and excess $O(rK^2 X)$ by orthogonal residue classes and the signed estimate. All the bounds are inside the ranges of (5)–(7).

Using $`C/C_0=K_1(T^r)/K_{1,0}`$, the adjoint rule and (7), we obtain

~~~math
 \begin{aligned}
   \langle w_A,w_{C/C_0}\rangle
      &=\langle w_{A_r},w_{K_1}\rangle
           -\langle w_A,w_{K_{1,0}}\rangle+O(K^{-2000}X)
           \ge -O(K^3 X/\sqrt r),
   \\ \langle w_{A_r},w_C\rangle
      &\le\langle w_{A_r},w_{C_0}\rangle+O(K^{-2000}X)
      \\ &\le\langle w_A,w_{C_0}\rangle+O(K^{-2000}X).
 \end{aligned}
~~~

For the final step move the power onto $C_0$ and use (7) with $J_r$. Consequently the left side of the second line is at most $`\langle w_A,w_C\rangle+O(K^{-47}X)`$. If there are $h$ auxiliary primes then (7) gives $`\|\sum_r w_{A_r}\|^2\ll h K^4 X`$, since $h\le4K^{100}$. Cauchy–Schwarz against $w_C$, followed by averaging, gives

~~~math
          \langle w_A,w_C\rangle\ge
             -O((K^3/\sqrt h+K^{-47})X)\ge -O(K^{-46}X).
~~~

Together with (7) this gives $`E_{F'}=E_A+E_C+O(K^{-46}X)`$. Finally the lattice of fitting multiples of $A$ is a trial at threshold $\ln\sqrt2$. By [the fitting determinant estimate (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial), the log determinant for $F'$ in width $m$ is at most the trial cost plus $O(D')$. The two measures agree, so (6) yields $E_{F'}\le E_A+O(K^2 X(1+\ln K)/\Lambda)$. This proves (10).

### Projection and transfer

Here are the errors in passing from (10) to counts, following [the projected volume argument for (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess). Write $k=\deg C$. With all expressions involving $k\ln(n/k)$ taken as zero at $k=0$, the [disjoint block determinant bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md) gives $k\ln(n/k)\ll E_C\ll K^{-44}X$. The projected relation lattice off fitting multiples of $F'$ has rank $k$. Every sublattice there has log determinant at least $-O(D')$ by lifting it and using the threshold trial inequality and the fitting determinant estimate. The [projected Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) with width $\sqrt{m/k}$ for positive $k$ therefore bounds the log multiplicity in the projected cube by $O(D'+k+k\ln(m/k))$. The reduction of log volume modulo this lattice costs at most that amount.

Apply (8) and [the ordinary volume estimate (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). The error in (8) is $O(KX/\Lambda^{1/4})$. The volume estimate costs $O(KX(1+\ln\Lambda)/\Lambda)$ since $d_{F'}\ll KX/\Lambda$ and $E_{F'}(m)\ll KX$. By (6) and (10) the fitting determinant is $`m h_A+E_A+O(K^{-43}X)`$. The extra $k$ roots in the radial sum contribute at most $(k/2)\ln(n/k)$. Changing the common denominator from $d_{F'}$ to $d_A$ for the other roots costs at most $k/2$. Replacing $d_A$ by $D$, the width $m$ by $n$ and each radial distance $i|\ln|z||$ by $|\ln|z||$ costs $O(KD\ln K)$ in total, since $D/K\le d_A\le KD$. The radial sum thus gives $U\sum_{i\in I}1/r(i)$ to the required accuracy. This proves (9) for the remainders.

For the native readings and prime cycle, use the [higher threshold transfer (8)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#recovering-the-full-measure-from-the-projected-volume). At width $n$ a single reading at $\alpha$ allows at most $\exp(O(X/\Lambda))$ remainders modulo $P$, by its codimension bound. Pad each $W(T^i)$ to $n$. Agreement modulo $P$ there is equivalent to agreement of the original polynomials modulo $G_i$, by multiplicities at the nonzero roots. Thus agreement on all readings costs at most $O(K X/\Lambda)$ in log count compared with agreement modulo $A$, using coprimality. Conversely the remainders determine the readings. The partitions agree with their reductions at $p$ by the original lift.

For $m=n$ on the indicated nonexceptional indices, pad to $w=2^{\lceil\log_2 K\rceil}n$ instead. The [unchanged polynomial and norm comparison](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths) apply since $2K$ is eventually below the stride cutoff. The hypotheses of the higher threshold transfer hold there. The excess at $w$ is at most $2KX$ by concatenation and the unchanged measure. The codimension cost summed over the list is thus $O(K^2 X/\Lambda)$. This completes (9). In particular at $`I=\{1\}`$ and the two widths $n,n/2$,

~~~math
            X=E_P+U+O(X/K^{40}),\qquad Q=X+O(X/K^{40}).               \tag{11}
~~~

## A collision anywhere in the interval

We first obtain a quantitative version of [the first-collision comparison (15)–(18)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five). Suppose $q\le K$ is minimal under divisibility among noninjective exponents. Write $p_0$ for its least prime factor. Then

~~~math
                p_0\in\{2,3\},\qquad
                         E_{G_q}+U\ll X/K^{40}.                       \tag{12}
~~~

Here are the details needed for a moving $q$. In the notation of that comparison there are at most $q^2$ occupied sets. For even $q$ these are pairs. For odd $q=p_0 L_0$ they are graphs of the form
$x\mapsto c+b' t_0^x$ modulo $L_0$ with at most $p_0$ choices for $t_0$ by the [common subgroup assertion (3)](composite-powers-at-a-minimizing-multiplier.md#result). Hence at most $p_0 L_0^2$ choices altogether. The linear cost hypothesis holds since $qa=o(1)$. Each occupied set $J$ has size $p_0$.

With $\zeta$ a primitive $q$-th root form $V_J$ as the gcd of the $p_0$ rotations $\zeta^{-iD}P(\zeta^i T)$ indexed by $i\in J$. Its degree is at most $D$ and log measure at most $H$ in every embedding. Its averaged excess is $O(qX)$ by sorting these rotations at common width $2n$, using [the whole sorting estimate after (5)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations). Indeed the total degree is at most $qD$ and the terminal correction at most $q^2 DH$. Thus the excess in any single embedding is $O(q^2X)$. The $V_J$ are pairwise coprime. Their total product $W$ equals $G_q(T^q)$ and has excess at most $q E_{G_q}$. The center polynomial $R=B(T^{p_0})$ has degree $D$, log measure $H$ and excess $O(qX)$ by [the center estimate (4)](composite-powers-at-a-minimizing-multiplier.md#result).

Consequently all angular products in the [incidence calculation (16)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#measuring-the-cost-of-the-centers) satisfy (5)–(7). Explicitly put $`M_{JJ'}=\frac12\mathbb E_\sigma\langle w_{\sigma V_J},w_{\sigma V_{J'}}\rangle`$ over the cyclotomic embeddings, and write $C_J$ for the $p_0$ center positions in that calculation. Then, each to error $O(K^{-1000}X)$,

~~~math
 \begin{aligned}
      E_P &=q^{-1}\sum_{J,J'} |J\cap J'|M_{JJ'},
      \\ E_R &=q^{-1}\sum_{J,J'} |C_J\cap C_{J'}|M_{JJ'},
      \\ E_W &=\sum_{J,J'} M_{JJ'} .
 \end{aligned}
~~~

Indeed for each position the products over sets containing it and over sets whose centers contain it are rotations of $P$ and $R$, respectively, with a common extra half-step rotation in the even case. There are at most $K^4$ ordered pairs of sets. Off the diagonal (7) bounds $M_{JJ'}$ above by $O(K^{-2000}X)$.

Take $h=2$ for $p_0\ge5$ and $h=1$ otherwise. Distinct sets meet in at most $p_0-h$ positions by the [graph intersection bound](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-saving-at-odd-primes). Thus the coefficient $`|J\cap J'|-(h/p_0)|C_J\cap C_{J'}|`$ equals $p_0-h$ on the diagonal and is bounded above by that number elsewhere. We obtain

~~~math
      E_P\ge (h/p_0)E_R+((p_0-h)/q) E_W-O(K^{-900}X)
            \ge h E_B+(p_0-h)E_{G_q}-O(K^{-800}X).
~~~

For the last step use the orthogonal residue classes and (6) at $\lfloor n/p_0\rfloor$ and $\lfloor n/q\rfloor$. The size requirement for $B$ follows already from $p_0 E_B(\lfloor n/p_0\rfloor)\le E_R$ and the width comparison. In particular $E_B\ll X$ now.

The log measure of $B$ is $H$ and its roots have the moduli of the $p_0$-th powers of the original roots, counted once per fiber. By [the remainder upper bound (2)](what-one-common-root-forces-at-two-minimizing-widths.md#the-radial-term-in-the-support-count) and ordinary minimality at a root of $B$,

~~~math
       X\le E_B+U/p_0+O(X(1+\ln\Lambda)/\Lambda).
~~~

Indeed changing the radial denominator to $D/p_0$ and multiplying the radial distances by $p_0$ costs $O(D\ln(2p_0))$ at most. Combining with (11) yields

~~~math
     (h-1)X+(p_0-h) E_{G_q}+(1-h/p_0)U\ll X/K^{40}.
~~~

This excludes $h=2$ and proves (12). Every noninjective integer has such a first divisor, giving injectivity through $K$ for all exponents coprime to six.

### Suppressing every cross term

Keep $q$ as above. For every $i\le K$, $G_{qi}$ is the first powered layer of $G_q$ at stride $i$, with the maximum rule for multiplicities. Thus [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), (6) and (12) give

~~~math
           E_{G_{qi}}\le E_{G_q}(2in)+D i q H\ll X/K^{40}.
~~~

The polynomial $`W_i=G_{qi}(T^q)`$ has excess at most $q E_{G_{qi}}\ll X/K^{39}$. It is divisible by $G_i$, and $`J_i=W_i/G_i`$ has excess $O(X)$ by the signed estimate. For $i\ne k$ the polynomial $G_k$ is coprime to $W_i$ by (4), since a common root would give coinciding roots at $qk,qi$. Using (5)–(7) gives an upper bound on $`\langle w_{G_i},w_{G_k}\rangle`$ and, by subtracting the pairing with $J_i$ from that with $W_i$, a lower bound. To avoid a square-root loss in the second bound, use both full products at once. We have

~~~math
 \begin{aligned}
     \langle w_{W_i},w_{W_k}\rangle
          &=\langle w_{G_i},w_{G_k}\rangle+\langle w_{G_i},w_{J_k}\rangle
          \\ &\quad+\langle w_{J_i},w_{G_k}\rangle
                     +\langle w_{J_i},w_{J_k}\rangle+O(K^{-2000}X).
 \end{aligned}
~~~

All four terms on the right are bounded above by $O(K^{-2000}X)$ since $`W_i,W_k`$ are coprime. The left side is $O(K^{-39}X)$ by Cauchy–Schwarz. Hence $`|\langle w_{G_i},w_{G_k}\rangle|\ll X/K^{39}`$, with no assumption on $r(i),r(k)$. By (9) and (5),

~~~math
       B_m(I)=-\sum_{\substack{i,k\in I\\i>k}}\langle w_{G_i},w_{G_k}\rangle
                                                  +O(X/K^{39}).        \tag{13}
~~~

The linear and radial contributions cancel. In particular (13) applies to every list in (9) whether or not a collision occurs. In the collision case summing the pair bounds proves (3).

## A finite weighted box for the joint bound

Suppose $`N=\mathop{\mathrm{lcm}}(I)\le K`$ acts injectively. Write $`e_i=\frac12\|w_{G_i}\|^2`$ and $`c_{ik}=-\langle w_{G_i},w_{G_k}\rangle`$ for $`i>k`$. These quantities are unnormalized. By (9), (11) and (5),

~~~math
 \begin{aligned}
       D(I)&=\sum_{i\in I}(e_1-e_i)+O(X/K^{39}),
       \\ V_m(I)&=mH\sum_{i\in I}i+|I|X-D(I)-B_m(I)+O(X/K^{39}).
 \end{aligned}                                                        \tag{14}
~~~

All $r(i)$ here equal one. In the first line rounding $\lceil n/i\rceil$ costs at most $iH$ per term, negligible since $X\gg\Lambda$.

### The divisors

The [positive divisor formula](additivity-at-every-power-after-a-first-collision.md#a-positive-divisor-formula) holds in this range with power saving. For $v\mid N$, put $`A_v=G_v(T^v)=\prod_{d\mid v} C_d`$, where $C_d$ is the product of the monic rotations of $P$ by roots of unity of exact order $d$. Injectivity gives pairwise coprimality of these rotations. Each $C_d$ is integral of log measure at most $KH$, degree at most $KD$ and excess $O(K^2X)$ by the signed estimate applied to the rotations themselves. Since $A_v$ uses the adjoint of the $v$-th power map, (5)–(7) give

~~~math
    e_1-e_v=\sum_{\substack{d\mid v\\d>1}}\lambda_d+O(K^{-1500}X),
          \qquad
    \lambda_d=\max(0,-\tfrac12\langle w_P,w_{C_d}\rangle).
~~~

Indeed $`2e_v=\langle w_P,w_{A_v}\rangle+O(K^{-2000}X)`$ and $C_1=P$. Summing and applying the formula also at $N$ gives

~~~math
                     D(I)\le M(I)(e_1-e_N)+O(X/K^{38}).                \tag{15}
~~~

This proves the additional claim following (3) in the collision case, using $0\le e_N$ and $e_1\le Q+O(X/K^{40})$ by (11). For the rest of the proof assume injectivity at **all** integers through $K$.

### Ratios with many occurrences

For $`i>k`$ and $ui\le K$,

~~~math
           c_{ui,uk}\ge c_{ik}-O(K^{-1500}X),\qquad
                         c_{ik}\ge-O(K^{-2000}X).                     \tag{16}
~~~

The latter follows from (7). For the former, $`G_{uk}(T^u)=G_k J`$ for a monic integral $J$ coprime to $G_i$, by (4) at $ui,uk$. Its degree is at most $KD$ and its excess $O(KX)$ by orthogonal residue classes and the signed estimate. Move one power onto the other slot as an adjoint in the scalar product, then use the product rule and (7) on $G_i,J$. Likewise $e_v\le e_N+O(K^{-1500}X)$ for every multiple $v\le K$ of $N$, by the divisor formula with $v$ in place of $N$.

For each distinct ratio $`\rho>1`$ among members of $I$ let $c(\rho)$ be the maximum of zero and all $c_{ik}$ at this ratio. If $u,v$ are multiples of $N$ through $K$ with $u/v=\rho$, then

~~~math
                       c_{uv}\ge c(\rho)-O(K^{-1500}X).                \tag{17}
~~~

Indeed the maximizing pair $i,k$ divides $u,v$ with the same multiplier, since both $i,k$ divide $N$. The zero option in the maximum is covered by (16).

### Sine weights and coinciding products

Put $`I_0=I\setminus\{1\}`$, and take $t$ as in (1). On $`\{0,\ldots,t-1\}`$ use the weights

~~~math
        f(a)=\sqrt{\frac{2}{t+1}}\sin\frac{(a+1)\pi}{t+1}.
~~~

Extend by zero. Then $\sum_a f(a)^2=1$ and $\sum_a f(a)f(a+1)=\cos(\pi/(t+1))$ by the sine addition rule. For $`z\in\{0,\ldots,t-1\}^{I_0}`$ put

~~~math
     F(z)=\prod_{i\in I_0} f(z_i),\qquad
     u(z)=N\prod_{i\in I_0}i^{z_i},\qquad
     w(u)=\left(\sum_{z:\ u(z)=u}F(z)^2\right)^{1/2}.
~~~

Every label $u$ is a multiple of $N$ at most $K$, and $\sum_u w(u)^2=1$. The labels need not be distinct before collecting the weights. For any $`\rho=i/k>1`$ from the list,

~~~math
              \sum_{u/v=\rho} w(u)w(v)
                     \ge \cos^2\!\left(\frac{\pi}{t+1}\right).        \tag{18}
~~~

To see this, shift a box index by $\mathbf e_i-\mathbf e_k$, taking $\mathbf e_1=0$. Keep pairs of indices lying in the box both before and after the shift. The sum of products of their $F$ weights is $\cos^2(\pi/(t+1))$ or $\cos(\pi/(t+1))$ if $k=1$. For each pair of labels the shift is one-to-one between the contributing subsets. Cauchy–Schwarz bounds their sum by the product of the two collected weights. This proves (18) without any multiplicative independence assumption.

The squared norm of $\sum_u w(u)w_{G_u}$ is nonnegative. Expanding and using (16)–(18) gives

~~~math
  \cos^2\!\left(\frac{\pi}{t+1}\right)\sum_{\rho}c(\rho)
    \le \sum_{u>v} w(u)w(v)c_{uv}+O(K^{-1400}X)
    \le \sum_u w(u)^2e_u+O(K^{-1400}X)
    \le e_N+O(K^{-1400}X).
~~~

Here the first sum is over distinct ratios of the original list. All other pairs of labels have a one-sided bound by (16), and the square of the sum of the collected weights is at most $K$. Equation (13) gives $B_m(I)\le M(I)\sum_\rho c(\rho)+O(X/K^{39})$. Combining with (15) and (11) proves (1).

When $I$ is pairwise coprime, $M(I)\le1$ because a reduced ratio determines its two entries. For product $L^{o(1)}$ we can take $t\to\infty$. Thus the loss in (14) is at most $(1+o(1))Q$. Replacing $X$ by $Q$ and $nH$ by $S-Q$ costs $O(X/K^{38})$ in total by (11), proving (2). The estimates give no upper bound on the accumulated losses over all original widths.
