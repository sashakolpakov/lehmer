# Binary sums in every neutral direction

Let $`1<\beta<2`$ be real and let $l\ge1$. Let $`z_1,\ldots,z_l`$ be distinct points on the open upper semicircle. Write

~~~math
       u_i=(\Re z_1^i,\Im z_1^i,\ldots,\Re z_l^i,\Im z_l^i)
            \in\mathbb R^{2l}.
~~~

**Theorem.** There are constants $c,C>0$ depending only on this fixed data with the following property. For every $n\ge1$ and every $v\in\mathbb R^{2l}$ with $`|v|\le cn`$, the set of real $r$ admitting signs $`s_i\in\{-1,1\}`$ such that

~~~math
       \left|r-\sum_{i=0}^{n-1}s_i\beta^{-i}\right|\le C\beta^{-n},
       \qquad
       \left|v-\sum_{i=0}^{n-1}s_i u_i\right|\le C                     \tag{1}
~~~

has Lebesgue measure at least $c$. We use Euclidean norms. Thus one can prescribe a whole vector of linear size in the neutral coordinates with bounded error and still obtain $\gg\beta^n$ different real readings for that target.

For a Salem number in this range of degree $d$, put $H=\ln\beta$ and $\nu=d-2$. Its binary sums satisfy

~~~math
 \boxed{\displaystyle
   S_\beta([0,n))=\ln\left|\left\{\sum_{i=0}^{n-1}b_i\beta^i:
                        b_i\in\{0,1\}\right\}\right|
                =nH+\nu\ln n+O_\beta(1).}                            \tag{2}
~~~

Indeed, take one member of each conjugate pair on the unit circle in (1). Equality of two real readings at $\beta^{-1}$ implies equality in every neutral coordinate by conjugation. A grid of $`\gg_\beta n^\nu`$ targets more than $2C$ apart gives disjoint sets of readings. Reversing the signs in time and multiplying by $\beta^{n-1}$ gives the same count for positive powers. Passing from signs to bits is an invertible affine change. For the upper bound, a nonzero binary difference has integral absolute norm at least one. Its contracting reading is bounded by $1/(1-\beta^{-1})$ and each neutral reading by $n$, so real readings at $\beta$ are separated by at least $(1-\beta^{-1})n^{-\nu}$ in an interval of length $`O_\beta(\beta^n)`$.

For $H\le1/100$ the [uniform interval bound](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) has an absolute $O(d\ln(2d))$ error and allows several expanding conjugates. We prove the same error bound with a constant depending only on $\sigma>0$ for **all Salem numbers $`1<\beta\le 2-\sigma`$**. The proof below handles the range away from one and allows arbitrary distinct neutral frequencies, including roots of unity.

The idea is to keep the real remainder bounded while making small changes in the mean digits. Each change starts and ends with the same remainder distribution. This permits steering the neutral readings toward a prescribed target. We correct each coordinate on its own time scale, so a close pair of frequencies only costs precision in the affected coordinates.

## A process on a real interval

Choose $`2<R<\beta/(\beta-1)`$ sufficiently close to the upper endpoint as specified below and write $D=(-R,R)$. Use the residual update

~~~math
              r_{i+1}=\beta(r_i-s_i).
~~~

With $a=R/\beta-1>(2-\beta)/\beta$, the sign $+1$ is allowed on $(-a,R)$ and $-1$ on $(-R,a)$. Choose smooth symmetric probabilities $`p_s`$ on the real line, positive on the allowed sets in $D$ and zero on the disallowed sets. For example take $`p_+`$ to be a smooth step increasing strictly from zero to one on $(-a,a)$ with $`p_-(r)=p_+(-r)`$. The outer ends map strictly inside $D$ under their allowed signs by the upper bound on $R$.

All densities are extended by zero. For branch probabilities $`p_s`$ the children of a density $h$ and their sum are

~~~math
        P_s h(y)=\beta^{-1}(h p_s)(s+y/\beta),
                     \qquad P h=P_+h+P_-h.
~~~

The masses of nonnegative children sum to that of the parent. For variation on the line,

~~~math
       \sum_s\mathop{\mathrm{Var}}(P_s h)
          \le\beta^{-1}(\mathop{\mathrm{Var}}h+C_0\|h\|_1).             \tag{3}
~~~

Indeed the terms from the derivative measure of $h$ are weighted by nonnegative functions summing to one. The others are bounded by $`C_0=\sum_s\|p_s'\|_\infty`$. The same estimate works for all the Lipschitz probabilities below with a common $`C_0`$.

There is an even Lipschitz probability density $f$ supported on $\overline D$, strictly positive on $D$, with $P f=f$. Start with a smooth even probability density compactly supported inside $D$. Its iterates have bounded variation by (3), and bounded second derivative in $L^1$ by iteration of

~~~math
      \|(P h)''\|_1\le\beta^{-2}
                  (\|h''\|_1+C_1\|h'\|_1+C_1\|h\|_1).
~~~

Smoothness on the line is preserved. This gives a common Lipschitz bound, so a subsequence of the Cesàro means converges uniformly to an invariant density.

Every open subinterval of $D$ reaches all of $D$ after finitely many steps by paths using positive probabilities. While it lies in a single allowed interval take that branch, increasing its length by a factor $\beta$. When an interval of length $u$ extends across both switch points $-a,a$, the longer allowed image has length at least $\beta(u/2+a)$. For $u\le2$ this increases length by at least $\beta a-(2-\beta)>0$. Eventually the interval crosses both switches with length greater than two. Then the two allowed images have outer ends $-R,R$ and overlap. This also shows that $D$ reaches itself. Applying this to an interval on which $f$ is positive proves the assertion about $f$.

For every $\delta>0$ there is a fixed $M$ such that

~~~math
        \|P^M h-f\textstyle\int h\|_1
                 \le\delta(\mathop{\mathrm{Var}}h+\|h\|_1)              \tag{4}
~~~

for all densities of bounded variation supported on $\overline D$. In fact a nonzero real function of bounded variation with zero integral has positive and negative parts each bounded below by a positive constant almost everywhere on some open interval. This follows by taking continuity points of a representative of bounded variation. Their iterates eventually overlap on $D$, so the $L^1$ norm of the signed function strictly decreases at some iterate. The entire orbit is precompact in $L^1$ by (3) and compact support. For instance approximation by averages on intervals of length $b$ costs at most $b$ times the variation in $L^1$. A limit point has bounded variation and its iterates all have the same norm, the limiting norm of the orbit, by $L^1$ contraction. Thus the only limit point is zero. The convergence is uniform on bounded sets in the variation and $L^1$ norms by the same precompactness and contraction. Apply it to $h-f\int h$ to obtain (4).

## A change of digit means that preserves the endpoint density

Take $k$ minimal such that

~~~math
     b_k=\beta^k-\beta^{k-1}-\cdots-\beta\le1,
          \qquad b_1=\beta,\quad b_{k+1}=\beta(b_k-1).
~~~

This exists since $`b_1<\beta/(\beta-1)`$, the repelling fixed point of this recursion. Thus $`0<b_k\le1`$. Abbreviate $`b=b_k`$. The word $d=(1,-1,\ldots,-1)$ of length $k$ sends $r$ to $\beta^k r-b$, and its negative sends $r$ to $\beta^k r+b$.

For $t>0$ let $`U_t`$ be the uniform probability density on $[-t,t]$ convolved with a common smooth even probability bump supported in $[-\eta,\eta]$. The identity

~~~math
      g(r)=\frac{U_b(r-1)-U_b(r+1)}2
           =\frac{U_1(r-b)-U_1(r+b)}{2b}                             \tag{5}
~~~

follows by differentiating the convolution of the two uniform densities, with a minus sign, and smoothing.

Start at density $f$ and consider the joint densities of initial state and the first $k$ signs under the base process. For a small real $c$ subtract from the density of the word $d$, and add to that of $-d$, the function

~~~math
                     \frac{c}{2b}\beta^k U_1(\beta^k r).
~~~

The initial density is unchanged and the density after the words is $f+c g$. For the next step split this density between signs using

~~~math
                 f(r)p_s(r)+\frac{s c}2 U_b(r-s).                  \tag{6}
~~~

Under the two updates the corrections cancel identically. The final density is exactly $f$.

All modifications are supported strictly inside the allowed regions. For the first $k$ steps, the terminal states on the modified paths have absolute value at most $1+b+\eta$. Choose $\eta$ so small that this bound and $\beta(b+\eta)$ are both less than $\beta/(\beta-1)$. Every intermediate state on these paths is strictly inside the same maximal open interval by the backward recursion $r=s+r'/\beta$. There are finitely many compact supports, so taking $R$ sufficiently close to that endpoint places them inside $D$. For (6) the same two bounds control the input and output. Thus the base joint densities being modified are bounded below on the respective supports.

For all $`|c|\le c_*`$ with a fixed sufficiently small $`c_*>0`$ the new densities are nonnegative. Divide the first set of densities by $f$ to get conditional word probabilities and (6) by $f+c g$ to get the last sign probabilities. These are uniformly Lipschitz, using the base probabilities off the compact sets of modification. The word probabilities play the same role as the two signs in (3), now with factor $\beta^{-k}$ since all maps have slope $\beta^k$. Increasing $`C_0`$ once suffices for both kinds of steps.

The mean sign vector of these $k+1$ steps, starting at $f$, is $c(-d/b,1)$ by integrating the changes. Its polynomial after removing $c$ is

~~~math
       D(z)=z^k-(1-z-\cdots-z^{k-1})/b.                              \tag{7}
~~~

It has no unit zero. Indeed $D(1)=1+(k-2)/b>0$. In fact a zero would give $2z-1=z^k(1-b+bz)$, impossible for $`|z|=1`$, $z\ne1$, since the left side has modulus greater than one and the right at most one.

## Uniformity on a compact range of bases

In the rest of the proof assume $1+\sigma\le\beta\le 2-\sigma$ with $`0<\sigma<1/2`$. Constants may depend on $\sigma$ alone. Use the polynomial

~~~math
          F(z)=bD(z)=bz^k-(1-z-\cdots-z^{k-1})
~~~

and take $c=b u$ in the preceding construction. The integer $k$ is bounded on this range since $`b_j=\beta/(\beta-1)-\beta^{j-1}(\beta/(\beta-1)-\beta)`$. The modulus argument after (7) also works at $b=0$, and $F(1)=b+k-2$ is bounded below since $k=2$ implies $b=\beta(\beta-1)$. Thus

~~~math
              0\lt c_1\le |F(z)|\le C_1'\qquad(|z|=1).                 \tag{8}
~~~

All the support margins can be made uniform. Use one sufficiently small $\eta$, then $R=\beta/(\beta-1)-\eta'$ with $\eta'>0$ sufficiently small. A backward step reduces the guaranteed distance from the outer endpoints of the maximal interval by at most a factor $\beta$ and only boundedly many are taken. Choose the base probabilities by scaling one smooth step to $(-a,a)$.

The invariant densities have uniformly bounded Lipschitz norms by the derivative estimates, using one initial bump. They vary continuously in the uniform norm with $\beta$. Indeed along any convergent parameter sequence every uniform subsequential limit is invariant at the limit parameter, by the formula for $P$, and the zero integral argument gives uniqueness. Consequently their positive lower bounds on the supports of the modifications are uniform by compactness, as are the bounds for the required branch probabilities. The smoothed $`U_b`$ are uniformly Lipschitz even as $b$ tends to zero. Since $c/b=u$, the construction works for $`|u|\le u_*`$ with one positive $`u_*`$ and a common variation bound (3).

In (4) one may take $M=O(1+\ln(1/\delta))$ for $`0<\delta<1`$. To see this, first consider functions of integral zero in the unit ball of the norm $`\|h\|_1+\mathop{\mathrm{Var}}h`$. Uniform convergence to zero in $L^1$ over the bases follows by compactness. Otherwise take a convergent subsequence of bases and an $L^1$ convergent subsequence of inputs with norms of ever later iterates bounded below. The lower bound persists at every fixed iterate by contraction, contradicting convergence at the limit base. Here the limit input is supported in the limiting closed interval, and continuity at each fixed iterate follows by $L^1$ continuity of affine changes of variables and uniform convergence of the probabilities. Once the $L^1$ norm is sufficiently small, a fixed number of further steps in (3) makes the full norm at most $1/2$. Iteration gives the claimed rate, applied to $h-f\int h$.

## Correcting different coordinates on different time scales

Write $m=2l$ for the number of real neutral coordinates. For a coordinate $i$ let $`\zeta_i`$ be its upper semicircle frequency and let $`\delta_i`$ be the smaller of one and its distance to the nearest **other point** in the list of all $`z_h,\bar z_h`$. Define $`v_i(t)`$ to be the real or imaginary part, according to the coordinate, of $`F(\zeta_i)\zeta_i^t`$. A stretch of $k+1$ steps starting at $t$ with parameter $u$ and input $f$ contributes exactly $`u v_i(t)`$ in expectation to coordinate $i$.

We work in blocks of $B$ digits, with $B$ bounded by a polynomial in $m$. At the start of each block a sign $`\sigma_i\in\{-1,1\}`$ is available for each coordinate. It may depend on all earlier digits. The rule for updating the signs is given below. For a block starting at $j$ use $M$ unperturbed digits, then pick one residue class modulo $k+1$ uniformly and independently. At every start $t$ in this class with $`j+M\le t<j+B-k`$ use the preceding construction with

~~~math
               u=-\frac{\rho}{m}\sum_{h=1}^m\sigma_h v_h(t).
~~~

Fix $\rho>0$ small enough for the allowed amplitude by (8). The stretches are disjoint. Use base probabilities elsewhere. With density $f$ after the first $M$ digits, the expected contribution of the remaining digits to coordinate $i$ is

~~~math
 -\frac{\rho}{m(k+1)}
           \sum_{j+M\le t\lt j+B-k}\sum_h\sigma_h v_h(t)v_i(t).         \tag{9}
~~~

Each selected stretch restores $f$, which accounts for the exact expectation.

Let an initial history have unnormalized residual density $`h_0`$ of mass $`p_0`$. For this history the expected contribution of the **entire** block, integrated with its mass, differs from $`p_0`$ times (9) extended to all $`j\le t<j+B`$ by at most

~~~math
        C(M+k)p_0+B\delta(\mathop{\mathrm{Var}}h_0+p_0).                \tag{10}
~~~

This follows from (4), the bound one on every digit contribution, and (8). Conditional on a history, the chosen signs for this block are fixed before the first $M$ digits. For each descendant history keep its own unnormalized density, including any choices of residue classes. The sum of variations after $j'$ full blocks is at most

~~~math
              \beta^{-j' B}\mathop{\mathrm{Var}}h_0+C_2 p_0             \tag{11}
~~~

by (3), for a constant $`C_2`$ independent of the parameters $M,B$. Averaging over a residue class choice splits the density by constant weights, which preserves the sum of variations. A word step of length $k$ has the stronger contraction factor $\beta^{-k}$ in (3).

For each $i$ use consecutive intervals of length

~~~math
                  L_i=B\lceil A m/\delta_i\rceil
~~~

starting from time zero, with $A$ a sufficiently large constant. The sign $`\sigma_i`$ stays constant throughout each such interval. Whatever the choices on other coordinates, on one full interval $J$ for $i$ we have

~~~math
 \begin{aligned}
     \sum_{t\in J} v_i(t)^2
        &=\tfrac12|F(\zeta_i)|^2 L_i+O(1/\delta_i),
     \\ \left|\sum_{t\in J}\sigma_h(t)v_h(t)v_i(t)\right|
        &\le \frac{C(2+L_i/L_h)}{\max(\delta_i,\delta_h)}
                                  \qquad (h\ne i).
 \end{aligned}                                                       \tag{12}
~~~

These are geometric sums. Between sign changes the mixed frequencies are products or quotients of two points, at distance at least $`\max(\delta_i,\delta_h)`$ from one. For the real and imaginary coordinates of the same frequency the constant term vanishes, leaving only the doubled angle. There are at most $`2+L_i/L_h`$ constant pieces. The sum of the off-diagonal bounds is $`O(L_i/A)`$ by the choices of the lengths. This estimate applies to every realized sequence of signs.

Choose $A$ large using (8). Sum (10) over the blocks of $J$, conditional on its initial history, and use (11). Given any fixed small $\xi>0$, take $\delta$ a sufficiently small multiple of $\xi/m$, then $M$ from (4), then $B$ a sufficiently large multiple of $m(M+k)/\xi$. Thus $`B=O_\xi(m\ln(2m))`$. The total error is at most $`\xi L_i(\mathop{\mathrm{Var}}h_0+p_0)/m`$. The extended sums in (9) add in expectation over the histories, and (12) holds path by path. With $`Y_i`$ the total signed reading in coordinate $i$ over $J$, we obtain, for some $`b_0>0`$ independent of $\xi$ and sufficiently small $\xi$,

~~~math
       \mathbb E_{h_0}(\sigma_i Y_i)
          \le -\frac{b_0 L_i}{m}p_0+
                     \frac{\xi L_i}{m}\mathop{\mathrm{Var}}h_0.         \tag{13}
~~~

The initial sign $`\sigma_i`$ in this formula is fixed by the history. We do not condition on the later choices in other coordinates.

## Keeping all errors bounded

Start at density $f$. Fix a target $v\in\mathbb R^m$ with $`|v_i|\le b_0 n/(4m)`$ in every coordinate, decreasing $`b_0`$ below one if needed. At each time $t$ let $`E_i`$ be the accumulated reading in coordinate $i$ minus $`tv_i/n`$. At each boundary for $i$ set $`\sigma_i`$ to the sign of $`E_i`$, taking $+1$ at zero. Use that sign until the next boundary for $i$. During this period the change in absolute error is bounded in magnitude by $`2L_i`$. When $`|E_i|>2L_i`$ at the start, this change equals $`\sigma_i(Y_i-L_i v_i/n)`$.

At successive boundaries for coordinate $i$ write

~~~math
   W=\sum e^{\lambda |E_i|}p_0,\qquad
   V=\sum e^{\lambda |E_i|}\mathop{\mathrm{Var}}h_0,
               \qquad \lambda=\frac{\theta}{m L_i},
~~~

summing over histories with data at that boundary. For a fixed sufficiently small $\theta>0$, the next values satisfy

~~~math
 \begin{aligned}
       W'&\le (1-b_0\theta/(2m^2))W
                         +(\xi\theta/m^2)V+C_3,
       \\ V'&\le e^{2\theta}(\beta^{-L_i}V+C_2W).
 \end{aligned} \tag{14}
~~~

Indeed on large errors (13) bounds the linear term in the exponential by $`-3b_0\theta p_0/(4m^2)+(\xi\theta/m^2)\mathop{\mathrm{Var}}h_0`$. The remainder before multiplying by the old weight is $`O(\theta^2/m^2)p_0`$. For small starting errors the entire new weight is bounded by $e^{4\theta}$ and the total probability is at most one. The second line uses (11).

Choose $`a_0>0`$ so that $`a_0 e^{2\theta} C_2\le b_0/4`$, then choose $`\xi\le a_0/4`$ and $B$ large enough above that $e^{2\theta}\beta^{-B}\le1/4$. The quantity $`W+(a_0\theta/m^2)V`$ contracts by a factor at most $`1-c_2/m^2`$ up to an additive constant for some $`c_2>0`$. It starts uniformly bounded, so $W=O(m^2)$ at all boundaries for $i$.

Continue the process through the block containing time $n$ and read only the first $n$ digits. The last partial interval for each coordinate changes its error by at most $`2L_i`$. The exponential bound and a union bound therefore give, with probability at least one half, simultaneously

~~~math
        |E_i(n)|\le C m\ln(2m)L_i
                  \le C' m^3\ln^2(2m)/\delta_i .                    \tag{15}
~~~

Every trajectory satisfies the real bound in (1) with constant $R$ by telescoping the residual update. The probability estimate implies a set of starting points of measure at least $`1/(2\|f\|_\infty)`$. For fixed data this proves (1).

## The cost of the nearest distances

For Salem data take a rectangular grid of targets in the preceding box with spacings three times the bounds in (15). Each coordinate contributes at least one grid point and at least a constant times the ratio of its allowed range to its spacing. As in the proof following (2), the real readings for different targets are disjoint. This yields

~~~math
         S_\beta([0,n))\ge nH+\nu\ln n
                   -O_\sigma(d\ln(2d))-\sum_i\ln(1/\delta_i).       \tag{16}
~~~

The last sum is $O(d\ln(2d))$. To see it, join each point in the full neutral list to its nearest neighbor if the distance is below one. The edges are between cyclic neighbors, so the distinct edges split into at most three matchings. Each edge occurs at most twice when the two ends make their choices, and the sum over the full list equals the sum over real coordinates by conjugation. For each matching subtract paired rows in the Vandermonde determinant of all conjugates. An altered row has norm at most $d^{3/2}$ times the pair distance by the geometric sum identity. The other rows have norm at most $\sqrt d$ except for the expanding row, which has norm at most $`\sqrt d\,\beta^{d-1}`$. The determinant has modulus at least one by the integral nonzero discriminant, giving the claim by Hadamard's inequality.

The upper bound following (2) is uniform on the compact range. Combining with the small-measure estimate cited there, for every fixed $\sigma>0$ and every Salem number $`1<\beta\le2-\sigma`$ we have

~~~math
 \boxed{\displaystyle
            S_\beta([0,n))=n\ln\beta+(d-2)\ln n+O_\sigma(d\ln(2d)).} \tag{17}
~~~

The constants for the process itself were uniform only away from both endpoints. The earlier small-measure result supplies the range near one in (17).

## Abelian and Tauberian estimates

Let $`a_n=\beta^{-n}\exp S_\beta([0,n))`$, $`a_0=1`$, and $`G(t)=\sum_{n\ge0} a_n t^n`$. Uniformly for $`0\le t<1`$ in the range of (17),

~~~math
    \boxed{\displaystyle
       \ln G(t)=(d-1)\ln\frac1{1-t}+O_\sigma(d\ln(2d)).}             \tag{18}
~~~

For the Abelian direction compare $`a_n`$ with $\binom{n+\nu}{\nu}$ using (17). The log ratio is $`O_\sigma(d\ln(2d))`$ for all $n$, and the comparison series sums exactly.

For the converse the binary counts have the following regularity for **every** real $`1<\beta<2`$,

~~~math
                         a_{n+j}\ge a_n/2 .                          \tag{19}
~~~

Put $`R_*=1/(\beta-1)>1`$. The $j$-digit readings range from zero to $`(\beta^j-1)R_*`$ with all gaps at most one. Indeed when adding the digit at $\beta^{j-1}$ the new copy starts at most one beyond the old endpoint, by $`R_*\ge1`$. Greedily select readings from zero onward, each time taking the first more than $`R_*`$ above the preceding choice. Each jump is at most $`R_*+1\le2R_*`$ and the final uncovered length is at most $`R_*`$. Thus the number of choices is at least $\beta^j/2$. They distinguish all combinations with lower $n$-digit readings, whose diameter in units of $\beta^n$ is below $`R_*`$. This proves (19).

There is a sharper comparison with binomial coefficients. Write $P=d-1$ and $`B_n=\binom{n+P-1}{P-1}`$. Suppose $`|\ln G(t)-P\ln(1/(1-t))|\le E`$ for $`0\le t<1`$. Then

~~~math
                |\ln a_n-\ln B_n|=O(E+P)                            \tag{20}
~~~

with an absolute constant. In the other direction an error bound on the left works unchanged for the series.

Indeed for $n\ge1$ take $t=n/(n+P)$. Summing the terms from $n$ through $2n$ and using (19) gives

~~~math
       a_n\le 2e^{E+2P}(1+n/P)^P/(n+1)\le 2e^{E+2P}B_n ,
~~~

where the product for $`B_n`$ gives $`B_n\ge(1+n/P)^{P-1}`$. For the lower bound take $T=6(E+P+1)$. Then

~~~math
     \sum_{j>n} a_j e^{-Tj/n}
       \le e^{-T/2}G(e^{-T/(2n)})
       \le e^{-T/2+2E}2^P G(e^{-T/n})
       \le \tfrac12 G(e^{-T/n}).
~~~

By (19), $`2(n+1)a_n\ge \tfrac12 e^{-E}((1+n/T)/2)^P`$, since $(1-e^{-x})^{-1}\ge\max(1,1/x)$. Now $(T/P)^P\le12^P e^E$, $(1+n/P)/(n+1)\ge1/P$ and $`B_n\le e^P(1+n/P)^{P-1}`$ by the factorial bound. This proves (20), including $n=0$ by inspection.

This recovers (17) from (18) with the same order of error in the degree. The argument gives two-sided bounds. It does not establish convergence of $`a_n/n^{d-2}`$ or a pole in a meromorphic continuation, and it leaves open the existence of a uniform positive lower bound for $H$.
