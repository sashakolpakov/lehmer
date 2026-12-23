# One series with an exact adjacent ratio and an Abel limit

## The coefficients at the original primes

Use natural logarithms. For each $n\ge3$ take all $n$-bit primes $p$ and all $x$ of order at least $n$. At any such input let $`c_y(i)`$ count the subsets of $[0,i)$ whose powers of $x$ sum to $y$ in the prime cycle. For every $i\ge1$ put

~~~math
     H_i=i\ln2-2^{-i}\sum_{y:c_y(i)>0}c_y(i)\ln c_y(i).
~~~

This is the entropy of the sum with independent fair bits. Fix $`0<\tau\le10^{-5}`$, for instance $\tau=2^{-17}\ln2$. Define

~~~math
   f_n=\min\big(\{\tau n\}\cup\{H_n(p,x):p,x\text{ as above}\}\big),
   \qquad b_n=e^{-f_n},\qquad B(z)=\sum_{n\ge3}b_n z^n.
~~~

For the indicated multiple of $\ln2$, $`b_n^{2^n}`$ is rational for $n\ge17$. Each coefficient uses just one bit length. For a minimizer let $`a_n=H_n-H_{n-1}`$ **at that same input**, or $\tau$ for a winning cap. A genuine winner may be used in a tie. No difference of minima over different families of primes is required.

For $P$ the minimal polynomial of a nontorsion algebraic unit, write $`E_j(P)`$ for entropy of the binary polynomial of length $j$ modulo $P$. Put

~~~math
      r(P)=\lim_{j\to\infty}E_j(P)/j,\qquad
      L=\min\big(\tau,\inf_P r(P)\big).
~~~

The limit defining $r(P)$ exists since the entropy increments decrease and are nonnegative. Neither the computation of $`b_n`$ nor the choice of $`a_n`$ uses $P$ or $L$.

**Theorem.** Let $\mathcal R$ be the radius of $B$. Every derivative at one is finite from the left. Write $`T_k=B^{(k)}(1^-)/k!`$. Then

~~~math
   \boxed{\displaystyle
        \lim_n a_n=\lim_n\frac{f_n}n=\ln\mathcal R=L,\qquad
        \lim_k\frac{T_k}{T_{k+1}}=\mathcal R-1 .}                     \tag{1}
~~~

In particular **uniform exponential growth is equivalent to a positive upper limit of either $`a_n`$ or the adjacent Taylor ratio**. All minimizers have the same limit of $`a_n`$. The second limit works even at radius one. There is a finite version using only

~~~math
          \widehat T_i(k)=
             \sum_{n=k}^{\lceil k(\ln k)^4\rceil}\binom ni b_n,
                       \qquad i\in\{k,k+1\}.                          \tag{2}
~~~

Replacing the two $`T_i`$ by these sums changes the ratio by $O(e^{-ck})$ for some $c>0$. The test leaves an unbounded quantifier over $k$.

An additional conclusion holds for the [binomial mean using a common prime interval](a-pointwise-binomial-mean-for-one-prime-interval.md#a-count-on-lengths-from-j-to-2j). With the same cap in both definitions,

~~~math
             \lim_j G_j^{\rm ent}=\tanh(L/2),\qquad \lim_j R_j=L .
                                                                         \tag{3}
~~~

The conclusions in (1) and (3) do not require assuming that $L$ is zero. We also determine the Abel limit at the true radius below.

## Paying for reduction with the independent initial bits

The following finite inequality gives the lower limit with no multiplicative error. Allow $p>2^{n-1}$ and order at least $n$. Suppose $`H_n\le\tau n`$. There exists a nontorsion unit polynomial $P$ irreducible and marked by $P(x)=0\bmod p$, of degree $`d_P`$, such that

~~~math
   \boxed{\begin{aligned}
          H_n&\ge n r(P)+\tfrac12 d_P ,
          \\ H_{2n}&\ge 2n r(P)+\tfrac12 d_P .
   \end{aligned}}                                                       \tag{4}
~~~

The second width uses the same input, with no extra order hypothesis. In fact the degree charge can use the full degree $D$ of a common polynomial containing $P$.

Use the [lattice cost and projection inequality (4)](the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection) with fixed price $v=5$. Write $`C_v(i)`$ for the minimum of log covolume plus $v$ times codimension in the modular relation lattice at width $i$, and $`k_v(i)`$ for the codimension of the greatest rank minimizer. The [largest atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) at price $\ln\sqrt2$, tested at the new price, gives

~~~math
     C_v(n)\le(48v/\ln\sqrt2) H_n<0.007n .
~~~

Indeed the log covolume is nonnegative and the negative log of the largest atom is at most Shannon entropy. Use two disjoint copies at width $2n$ to get $`C_v(2n)\le2C_v(n)`$, hence $`k=k_v(2n)\le0.0028 n`$. Padding through $2n+k$ keeps cost below $`0.028n<\ln p`$.

By the [consecutive-width argument](the-rank-and-the-common-factor-from-one-entropy-increment.md#one-factor-and-one-rate), the codimensions in that range are positive and nonincreasing. At some width $l$ before its end the codimension $D$ equals the next one. The minimizing lattice there is saturated in the integer lattice and consists of the fitting multiples of a primitive integral $F$ of degree $D$ vanishing at $x$ modulo $p$. Indeed the consecutive-shift span uses both endpoints by maximality under translations. A missing endpoint would allow translating the whole optimizer to get a different optimizer of the same cost and rank, contradicting uniqueness. Thus $l-D$ consecutive shifts span it. The determinant lower bound by orthogonalizing gives

~~~math
       (l-D)\ln M(F)\le C_v(l)<0.028n .
~~~

Both endpoints are units since the measure is below two and $F(0)\ne0$. Normalize to be monic and choose an irreducible factor $P$ marked at $x$. It is nontorsion. Otherwise its root of unity has order at least $n$, and all the padded relations of the optimizer at width $n$ would vanish at its first $n$ distinct powers by nesting. This violates the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), since their log covolume per rank is at most $`0.007/(1-0.007/5)<(\ln2)/3`$.

At width $l$ the projected dimension is exactly $D$. The projected bits determine the remainder modulo $F$, which determines the residue. Apply the projection inequality with all but the first $i$ bits fixed to zero. For every $i\le2n$,

~~~math
       0\le E_i(F)-H_i\le\epsilon D,\qquad
       \epsilon=-\ln(1-\exp(-e^{10}/(4\pi\mathrm e)))<10^{-6}.        \tag{5}
~~~

Here $`E_i(F)`$ uses the same definition for a reducible polynomial. The displayed constant follows from the [weak stability bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). The entropy increments modulo $F$ decrease because multiplication by $X$ is invertible and independent noise decreases information about the first bit. Each increment is at least the limiting rate, which is at least $r(P)$ by the factor map. The first $D$ bits are independent in the reading, so

~~~math
                E_i(F)\ge D\ln2+(i-D)r(P) \qquad(i\ge D).
~~~

In particular $r(P)\le\tau+\epsilon D/n$ by (5) at $n$. We obtain (4) with $D$ in both lines since $\ln 2-r(P)-\epsilon>1/2$. Keeping the full dimension in the independence estimate absorbs the entire error in (5).

## The last bit and the common binomial window

For a genuine minimizing input the increments decrease, and hence

~~~math
          2L-f_n/n\le(H_{2n}-H_n)/n\le a_n\le f_n/n .                \tag{6}
~~~

The outer bounds on $`a_n`$ hold also for the cap. By (4), $`f_n/n\ge L`$.

For the upper limit, take any fixed $P$ in the definition of $L$ with $`r(P)<\tau`$ when $`L<\tau`$. It has $`\ln M(P)<\ln 2`$. Indeed the [linear prediction bound](the-rank-and-the-common-factor-from-one-entropy-increment.md#what-a-second-factor-at-the-same-residue-must-cost) gives $r(P)\ge(1-M(P)^{-2})/2$. In the fixed number field, the [degree-one prime argument](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) gives a root at every sufficiently large bit length $m$. The field and the polynomial are fixed here, so the prime count applies directly with fixed discriminant. For $`1\le t<m`$ the nonzero norm of $\alpha^t-1$ at a root $\alpha$ of $P$ has modulus at most $`2^{d_P} M(P)^m<2^{m-1}`$ eventually. Thus the order condition holds. Reducing never increases entropy, so $`f_n\le E_n(P)`$ eventually. Taking the infimum proves convergence to $L$, including the immediate case $L=\tau$. Equation (6) and the root test give the first part of (1).

The same argument is uniform if the prime family at width $n$ uses $m$-bit primes with order at least $m$, for any $m\ge n$. Thus in the common window the two extreme slopes in [comparison (4)](a-pointwise-binomial-mean-for-one-prime-interval.md#comparing-adjacent-weights) converge to $L$. For the lower slope use the winning input at $2j$ as in (6), since the increment of the minimum there is at least the increment of that input. The lower slope is at most the upper one by concavity. If $L>0$, the comparison now gives (3). If $L=0$, the restricted binomial mean at slope $t$ is at most $\tanh(t/2)+O(j^{-1/2})$ by its standard deviation and conditioning on an event of probability at least half. This gives (3) in that case too.

Finally the [support and atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`H_n\le\ln|\mathrm{supp}\,Y_n|\le96 H_n`$ at each input, with $`Y_n`$ its binary sum. Thus $L>0$ is exactly the required uniform exponential growth.

## An Abel limit at the critical radius

For each $P$ with $r(P)=L$ let

~~~math
         K(P)=\sup_{j\ge1}\{E_j(P)-jL\}.
~~~

Define $`K_*=0`$ when $L=\tau$. Otherwise let $`K_*`$ be the infimum of $K(P)$ over these $P$, using $+\infty$ for an empty set. With $e^{-\infty}=0$ we have

~~~math
   \boxed{\displaystyle
       \lim_n b_n \mathcal R^n
          =\lim_{u\uparrow1}(1-u)B(u\mathcal R)=e^{-K_*}.}            \tag{7}
~~~

Indeed if $L=\tau$, (4) forces the cap at every length. Otherwise the cap eventually loses. For each $P$ with $r(P)=L$, the numbers $`E_j(P)-jL`$ increase weakly to $K(P)$. The fixed-field reduction gives $`\limsup_n(f_n-nL)\le K_*`$. Conversely on any subsequence with bounded $`f_n-nL`$, (4) forces $`d_P`$ bounded for the selected lifts, and $\ln M(P)$ is bounded by the determinant argument. Only finitely many such monic polynomials exist, by expanding the product of their linear factors. Pass to a further subsequence with fixed $P$. Then (4) forces $r(P)=L$. Every nonzero difference of two length-$`n`$ readings at a root has norm of modulus at most $`n^{d_P}M(P)^n<2^{n-1}`$ eventually. Thus reduction preserves the full binary partition, so $`f_n-nL=E_n(P)-nL\to K(P)`$ there. This proves convergence in the extended reals to $`K_*`$. Taking the geometric weighted average proves (7).

In particular if $`L<\tau`$ a positive Abel limit characterizes attainment of $L$ by a unit with bounded excess entropy. A zero Abel limit alone gives no such attainment conclusion.

For instance, a minimizing $P$ with no root on the unit circle has bounded excess. More generally, if $P$ has $s$ roots of modulus one, counting both members of a complex pair, then

~~~math
                0\le E_m(P)-m r(P)\le \tfrac s2\ln m+O_P(1).
~~~

To see this, concatenate readings $U,V$ of independent words of lengths $m,j$ at a root $\alpha$, obtaining $Y=U+\alpha^m V$. Draw a conditionally independent second pair $U',V'$ given $Y$. Relative to this second pair the first pair is determined by the algebraic integer

~~~math
                   C=\alpha^{-m}(U-U')=V'-V .
~~~

Thus $\mathsf H(U,V\mid Y)=\mathsf H(C\mid Y,U',V')\le\mathsf H(C)$. At a conjugate $z$ off the unit circle its modulus is bounded by $`1/\big||z|-1\big|`$, using the first expression for $`|z|>1`$ and the second for $`|z|<1`$. At a unit-circle conjugate with embedding $\sigma$, conditional independence gives

~~~math
          \mathbb E|\sigma(C)|^2
            =2\mathbb E\mathop{\mathrm{Var}}(\sigma(U)\mid Y)
            \le 2\mathop{\mathrm{Var}}(\sigma(U))=m/2.
~~~

Here complex variance uses squared modulus. Consequently $`\mathbb E\|C\|_\infty^2=O_P(m)`$ in the maximum embedding norm. Distinct possibilities have distance at least one by the norm of their difference. Packing disjoint open balls of radius $1/2$ shows that at most $`O_P((1+t)^s)`$ possibilities have norm at most $t$, since all other coordinates are bounded. Summing in shells of thickness $\sqrt m$ gives

~~~math
       \sum_{c\in\mathrm{supp}\,C}\exp(-\|c\|_\infty^2/m)
                           \ll_P m^{s/2}.
~~~

By nonnegativity of relative entropy against the normalized weights in this sum, $`\mathsf H(C)\le(s/2)\ln m+O_P(1)`$. This bounds the entropy loss on concatenation uniformly in $j$. Iterate with blocks of length $m$ and divide by their number to prove the estimate. If $`L<\tau`$ is attained by this $P$, we obtain $`b_m\mathcal R^m\gg_P m^{-s/2}`$. Since the unit is nontorsion, $s$ is even. Thus the derivative of order $\max(0,s/2-1)$ diverges on approach to $\mathcal R$ from below. In particular for $s\le2$ the series itself diverges there.

## Taylor coefficients from finite sums

By (4), the linear prediction estimate and the [unconditional degree estimate](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant), for all sufficiently large $n$,

~~~math
     \frac{f_n}{n}\gg \left(\frac{\ln\ln n}{\ln n}\right)^3 .
                                                                         \tag{8}
~~~

For the genuine winner use $`d_P\le n`$, $r(P)\ge(1-e^{-2\ln M(P)})/2$. This proves finiteness of all the derivatives by termwise monotone convergence. In particular

~~~math
     T_k=\sum_{n\ge k}\binom nk b_n,\qquad
     \frac{T_{k+1}}{T_k}=
       \mathbb E_k\frac{n-k}{k+1},\qquad
     \Pr_k(n)=\binom nk b_n/T_k                                      \tag{9}
~~~

for $k\ge3$. To bound the discarded terms let $J=\lceil k(\ln k)^4\rceil$. For $i=k,k+1$ and $n\ge J$,

~~~math
       \ln\binom ni\le i\ln(\mathrm e n/i)
                       =o\left(n(\ln\ln n/\ln n)^3\right)
~~~

uniformly. Indeed $i\ln(\mathrm e n/i)(\ln n)^3/n$ decreases in $n$ on this range for large $k$, and at $J$ it is $O(\ln\ln k/\ln k)$. Each discarded term is at most $\exp(-c n/(\ln n)^3)$. Sum over the intervals $[2^aJ,2^{a+1}J)$, $a\ge0$, using $2^aJ/(\ln(2^aJ))^3\gg 2^{a/2}k\ln k$. The two tails are $O(e^{-c' k\ln k})$. Both retained sums exceed $e^{-\tau(k+1)}$ by their first nonzero terms. Also $`\widehat T_k(k)/\widehat T_{k+1}(k)\le (k+1)+e^{\tau(k+1)}`$ by separating $n=k$ and comparing the remaining terms. This gives the absolute ratio error in (2).

If $L>0$, compare the law in (9) with the one obtained by replacing $`b_n`$ with $q^n$, $q=e^{-L}$. For the latter,

~~~math
             \sum_{n\ge k}\binom nk q^n
                              =q^k(1-q)^{-k-1}.
~~~

Under this normalization $n-k$ is a sum of $k+1$ independent variables of law $(1-q)q^j$, $j\ge0$. Its mean per summand is $q/(1-q)$, and the tails outside any fixed tolerance about this mean per summand are exponentially small in $k$ by the moment generating function. On every interval $[k,Ck]$ the actual weights are between $e^{-o(k)}$ times the comparison weights and the comparison weights, by (4) and the limit of $`f_n/n`$. Choose $C>2/(1-q)$. Thus the total normalizing factor changes by at most $e^{o(k)}$. The tails of the first moment divided by $k+1$ stay negligible by Cauchy–Schwarz and the bounded second moment of the normalized comparison variable. This proves (1) when $L>0$.

If $L=0$, fix $A>1$. The total weight in $[k,Ak]$ is at most $`Ak\,2^{Ak}`$. At $n=\lceil D k\rceil$ for fixed $D>2^{A+1}$, a single weight is at least $D^k e^{-o(k)}$ since $\binom nk\ge(n/k)^k$. Thus $`\Pr_k(n\le Ak)\to0`$ for every $A$, giving $`T_{k+1}/T_k\to\infty`$ by (9). This proves (1) also when $L=0$.

## Which lengths dominate when the ratio vanishes

Write $`h_m`$ for the least positive log measure of a unit of degree at most $m$. Suppose $L=0$. Let

~~~math
       J=\lceil k(\ln k)^4\rceil,\qquad
       h_-=h_J,\qquad h_+=h_{\lfloor k/(\ln k)^6\rfloor}.
~~~

Then $`h_-\le h_+\to0`$ by the linear prediction inequality. Uniformly for $k\le n\le J$,

~~~math
          (1-o(1))h_-\le f_n/n\le (1+o(1))h_+.                       \tag{10}
~~~

Indeed the lower bound follows from (4) and $`r(P)\ge(1-e^{-2h_-})/2`$. The upper bound follows by reducing a unit attaining $`h_+`$ at each of those lengths, using [the degree-one prime estimate and embedding packing](a-sharp-threshold-for-many-disjoint-coset-matchings.md#comparing-the-three-ordinary-rates). Its degree times the logarithm of twice its degree is $o(k)$ and the packing error divided by $n$ is $`O((\ln k)^{-5})=o(h_+)`$ by the degree estimate used for (8).

In particular at **every** sufficiently large $k$ in this regime,

~~~math
    \boxed{\displaystyle
       \frac{c}{h_+}\le\frac{T_{k+1}}{T_k}
                   \le \frac{C(1+\ln(h_+/h_-))}{h_-}.}               \tag{11}
~~~

For the lower bound take $`n=\lceil k/h_+\rceil`$, within the interval by the degree bound. The single term is at least $`(e^{-2}/h_+)^k`$ for large $k$. All terms at $`n\le c_0 k/h_+`$ are at most $`(\mathrm e c_0/h_+)^k`$ each by the elementary binomial bound. For sufficiently small fixed $`c_0`$ this range has negligible probability in (9). For the upper bound put $`y=nh_-/k`$. Each term in $[k,J]$ divided by the same lower bound on $`T_k`$ is at most

~~~math
             \exp\{k(3+\ln y+\ln(h_+/h_-)-y/2)\}.
~~~

For $`y\ge C_0(1+\ln(h_+/h_-))`$ this is at most $e^{-ky/4}$ with $`C_0`$ sufficiently large. The number of terms and the factor in (9) on the truncated interval cost only powers of $k$. Beyond $J$ use the two tail estimates already proved. This gives (11).

Whenever $`h_+/h_-\to1`$, the sharper conclusion is

~~~math
      \boxed{\displaystyle
        \frac{T_k}{T_{k+1}}\sim h_k,\qquad
                     \frac{nh_k}{k}\to1
                    \quad\text{in probability under }\Pr_k .}         \tag{12}
~~~

To see this, on $[k,J]$ replace $`b_n`$ by $`e^{-nh_k}`$. On the range $`n\le C k/h_k`$ the factor changes by $e^{o(k)}$ uniformly by (10). Under the normalized replacement law, $`h_k(n-k)`$ is a sum of $k+1$ independent scaled geometric variables with moment generating function per summand

~~~math
       \frac{1-e^{-h_k}}{1-e^{-(1-t)h_k}}\longrightarrow\frac1{1-t}
                     \qquad(t<1).
~~~

Using a fixed sufficiently small positive and negative $t$ gives exponential concentration of $`nh_k/k`$ about one for every fixed tolerance. This persists under the indicated weight change on the truncated range, which contains the concentration interval for large fixed $C$. The proof of (11) bounds the remaining probability and normalized first moment by $o(1)$ for sufficiently large fixed $C$. This proves both assertions.

For example, (12) holds uniformly for $`2^r\le k<2^{r+1}`$ outside $O(\sqrt R\ln^2(2R))$ of the first $R$ dyadic bands. In fact the ratio $`h_+/h_-`$ throughout one band is bounded in logarithm by the drop of $`\ln h_{2^v}`$ over $`|v-r|\le C\ln(2r)`$. The sum of these drops through $R$ is $O(\ln^2(2R))$, by the degree bound and counting the overlaps. Discard bands with a drop above $r^{-1/2}$. This is the only exclusion needed here. Equations (1), (2) and (11) have no exceptional bands.

A fixed positive lower bound on the ratio in (2) at infinitely many $k$ would prove uniform exponential growth. Neither the Abel limit nor the localization in (12) supplies this bound.

## Two finite Taylor sums on a single interval

One can also use the very same $`b_n`$ on $k\le n\le2k$, with a Taylor expansion about $1/2$. Put

~~~math
      U_i(k)=\sum_{n=k}^{2k}2^{i-n}\binom ni b_n,\qquad
      Q_k=\frac{U_k(k)}{U_{k+1}(k)}-\frac12 .
~~~

Then

~~~math
             \boxed{\displaystyle \lim_k Q_k=\mathcal R-1.}           \tag{13}
~~~

Moreover, if $L=0$, there is a set $\mathcal D$ with $`\sum_{r\in\mathcal D}1/r<\infty`$ such that, uniformly for $`2^r\le k<2^{r+1}`$ outside these dyadic indices,

~~~math
               \boxed{\displaystyle
                    Q_k\sim\ln(b_k/b_{k+1})\sim h_k .}                 \tag{14}
~~~

Here the ordinary adjacent ratio compares **different prime sizes**. The calculation in (13) uses neither the common-family convention in (3) nor any choice of an entropy minimizer in a tie.

Indeed $`U_{k+1}/U_k`$ is twice the mean of $(n-k)/(k+1)$ with weights from $`U_k`$. Replace $`b_n`$ by $e^{-tn}$ for $t\ge0$. Then $n-k$ is distributed as a sum of $k+1$ independent geometric variables of parameter $q=e^{-t}/2$ in the convention of (9), conditioned to be at most $k$. The retained probability is at least half, by comparison with $q=1/2$ where it is exactly half by symmetry of $2k+1$ fair tosses. At each fixed $t$ the sum divided by $k+1$ concentrates exponentially about $q/(1-q)$ at any fixed tolerance. This persists for $t=L$ after restoring the actual weights by $`f_n/n\to L`$, since the factors on this interval are $e^{o(k)}$ uniformly. Boundedness gives convergence of the mean. Thus $`Q_k`$ tends to $(1-q)/(2q)-1/2=e^L-1$ with $q=e^{-L}/2$.

For (14), omit the [exceptional dyadic bands of the exact entropy comparison (17)](a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers) and their immediate predecessors. Also omit the exceptional indices at the end of the proof of (12). These last indices have finite harmonic sum by summing the counting bound on $[2^a,2^{a+1})$ over $a$. In the remaining bands $`h_-/h_+\to1`$, so (10) gives $`f_k/k\sim h_k`$. On all of $[k,2k]$, $`f_n`$ is the minimum of $`E_n(P)`$ over units, by (17) of the cited note. The cap is inactive. This minimum is concave starting from zero when considered over all widths. Thus each $`f_n-f_{n-1}`$ for $`k<n\le2k`$ is at most $`f_k/k`$. It is at least the last increment at an algebraic winner at $n$. That winner has degree below $n$ by a binary collision, so the increment is at least its rate, hence at least $`(1-e^{-2h_{2k}})/2\sim h_k`$. This proves the adjacent coefficient assertion.

The true weighted mean of $(n-k)/(k+1)$ lies between the two means with constant slopes equal to these upper and lower bounds, by monotonicity of the ratios of weights. At either slope the unconditioned geometric sum divided by $k+1$ has variance $O(1/k)$, so conditioning changes its mean by $`O(k^{-1/2})=o(h_k)`$. Inverting the resulting bounds proves (14). In particular a uniform positive margin in (13) along a subsequence would suffice even if the subsequence lay entirely in exceptional bands.
