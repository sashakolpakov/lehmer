# Almost linear contraction of binary projection deficits

Suppose the expected entropy deficit on every projection of a random law on a binary vector space is at most a fraction $\lambda$ of the dimension of that projection. Convolving two independent samples from this family saves a factor $O_a(\lambda^a)$ in expected deficit for **every $a<1$**. This is sharp at the level of the exponent.

The proof uses an arbitrary number of samples, taking their offsets from the first sample. A three-variable entropy bound gives a **second difference** lower bound on the deficit of these offsets. This allows us to use arbitrarily large fixed blocks in the variational argument.

## Statement and application

Use bits throughout. Let $V$ be a finite binary vector space. A family $\mathcal P$ consists of a finite random index $I$ and a law on $V$ for each index. Take $(I,X)$ according to the family, then take an independent copy $(J,Y)$. For a subspace $U$ of the dual write $X_U$ for evaluation on $U$. Put

~~~math
 \begin{aligned}
      F_{\mathcal P}(U)&=\dim U-\mathsf H(X_U\mid I),
      \\ h(\mathcal P)&=F_{\mathcal P}(V^*),
      \\ e(\mathcal P)&=\dim V-\mathsf H(X+Y\mid I,J).
 \end{aligned}
~~~

Say $\mathcal P$ has projection bound $\lambda$ if $F_{\mathcal P}(U)\le\lambda\dim U$ for every $U$.

**Theorem.** For every $0<a<1$ there is a constant $C_a$ independent of the family and the dimension such that

~~~math
              \boxed{e(\mathcal P)\le C_a\lambda^a h(\mathcal P).}      \tag{1}
~~~

Indeed one cannot take $a>1$. Choose an index specifying a point mass at zero with probability $\lambda$ and the uniform law with the remaining probability. The projection deficits equal $\lambda\dim U$ and $e/h=\lambda$.

This strengthens the [earlier power bound (2)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#a-convolution-theorem-for-random-laws). We will use that bound only with a single fixed positive exponent, via its consequence for a single law. The underlying four-sample method is due to [Park, Sections 3–8](https://arxiv.org/pdf/2610.38525#page=5).

The quantitative form (9) gives **exponential decay in the number of independent rows** even with an averaged projection bound. We use it to strengthen the [theorem prescribing actual coefficients](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#the-binary-replacement-theorem). At the entropy minimizers with $b=O((\ln j/j)^3)$ we get every prescription on a fixed interval of $d-o(d)$ actual coordinates modulo a power of two of order $j^2/(\ln j)^{4+\eta}$ for any fixed $\eta>0$.

## Offsets and posteriors

Write $h=h(\mathcal P)$, $e=e(\mathcal P)$. Take $t$ independent indexed samples and put

~~~math
 \begin{aligned}
    O_t&=(X_2+X_1,\ldots,X_t+X_1),\qquad T_t=(I_1,\ldots,I_t),
    \\ f(t)&=(t-1)\dim V-\mathsf H(O_t\mid T_t).
 \end{aligned}
~~~

Let $\mathcal Q_t$ be the family of conditional laws of $X_1$ given $T_t,O_t$, with those data as indices. Thus $\mathcal Q_1=\mathcal P$, $f(1)=0$, $f(2)=e$ and

~~~math
                  h(\mathcal Q_t)=t h-f(t).                            \tag{2}
~~~

For two families the notation $`\mathcal A*\mathcal B`$ uses independent samples from them and keeps both indices. Then

~~~math
      h(\mathcal Q_t*\mathcal Q_s)=f(t+s)-f(t)-f(s).                    \tag{3}
~~~

Indeed first reveal the offsets within each block. The single missing observation to obtain all offsets is the sum of the two first samples. Given the within-block data, its law is the indicated convolution. In particular $g_t=f(t+1)-f(t)\ge0$ and $e(\mathcal Q_t)=f(2t)-2f(t)$.

For $`U\le V^*`$, let $\mathcal P^U$ condition further on $X_U$ and translate the samples to $U^\perp$ by a fixed representative of each fiber. As in the [conditioning identity](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#conditioning-to-preserve-the-ratio), the $t$-sample posterior of $\mathcal P^U$ is $\mathcal Q_t^U$ up to translations and relabeling. In fact from all the original offsets and the first evaluation we know every evaluation on $U$. Conversely all evaluations and the translated offsets give the original offsets. Writing $f^U$ for the function for $\mathcal P^U$, (2) gives

~~~math
       f^U(t)=f(t)+F_{\mathcal Q_t}(U)-t F_{\mathcal P}(U).              \tag{4}
~~~

Suppose the projection bound of $\mathcal P$ is $\rho$. For a fixed $t$ maximize $F_{\mathcal Q_t}(U)-t\rho\dim U$ over $U$. Then $f^U(t)\ge f(t)$ by comparison with zero. Also $h(\mathcal P^U)\le h(\mathcal P)$. Every posterior $\mathcal Q_s^U$ for $1\le s\le t$ has projection bound $t\rho$. For $s=t$ this follows since the deficit on $W/U$ for $W\supseteq U$ is $F_{\mathcal Q_t}(W)-F_{\mathcal Q_t}(U)$. For smaller $s$ the same bound follows by dropping conditioning information in the translated experiment.

## A doubling estimate for two different families

Write $\delta(Z)=\dim V-\mathsf H(Z)$ for an individual law on $V$, and $D(Z)=\delta(Z)-\delta(Z+Z')$ for an independent copy $Z'$. Take independent indices $i,l$ of families $\mathcal A,\mathcal B$ and let $Z_{i,l}$ have the convolution of those two component laws. Only $\mathcal B$ is required to have projection bound $\rho$. For every $0<\epsilon<1/4$,

~~~math
      \mathbb E D(Z_{i,l})\ge
          (1-2\epsilon)h(\mathcal A*\mathcal B)
                              -C_\epsilon\rho h(\mathcal A).           \tag{5}
~~~

To prove this, apply the [single-law estimate (8)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#improving-the-power-with-a-single-law-estimate) separately to each $Z=Z_{i,l}$. It gives $W=W(i,l)$ of dimension at most $\delta(Z)/c_\epsilon$ with $\delta(Z+Z')\le F_Z(W)+\epsilon\delta(Z)$ for some $c_\epsilon>0$. The [sampling bound (3)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#sampling-subspaces-determined-by-two-indices) works unchanged for these two different families. Indeed keeping $i$ fixed and sampling fresh $l$ repeatedly costs only the projection bound of $\mathcal B$. For the span $S$ of the preceding choices, the single-step inequality is

~~~math
          F_Z(W)\le F_{\mathcal B_l}(S)
                          +F_{\mathcal A_i}(S+W)-F_{\mathcal A_i}(S).
~~~

The differences telescope. Hence for every positive integer $M$,

~~~math
      \mathbb E F_Z(W)\le h(\mathcal A)/M
                +\frac{\rho(M-1)}{2c_\epsilon}h(\mathcal A*\mathcal B).
~~~

Use $M=1+\lfloor 2\epsilon c_\epsilon/\rho\rfloor$ to prove (5), taking a limit when $\rho=0$.

We can take $C_\epsilon\ll\epsilon^{-3}$ for $0<\epsilon<1/4$. Indeed the [previous power estimate (2)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#a-convolution-theorem-for-random-laws) with exponent $1/2$ gives $c_\epsilon\gg\epsilon^2$ in the proof of its single-law consequence. The sampling cost above is $1/(2\epsilon c_\epsilon)$.

## The second difference of the offset deficit

Suppose $\mathcal Q_2$ has projection bound $\rho$. Independently take $X$ from $\mathcal Q_t$ and $Y,Z$ from $\mathcal P$, retaining all three indices as $T$. Put

~~~math
                B=X+Y,\quad C=X+Z,\quad W=B+C=Y+Z.
~~~

The individual deficits given $T$ are $g_t,g_t,e$ respectively by (3). The joint deficit of $(B,C)$ given $T$ is $f(t+2)-f(t)=g_t+g_{t+1}$ since $B,C$ complete the first $t$ samples' offsets to those of all $t+2$ samples. Thus

~~~math
 \begin{aligned}
          \mathsf I(B;C\mid T)&=g_{t+1}-g_t,
          \\ \dim V-\mathsf H(B\mid W,T)
               &=g_t+g_{t+1}-e=h(\mathcal Q_t*\mathcal Q_2).
 \end{aligned}
~~~

In fact $W$ supplies exactly the offset needed to turn the law of $Y$ into a component of $\mathcal Q_2$, independently of $X$.

Apply the [conditional doubling inequality](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#four-samples) to $B,C$ at fixed $T$ and average. This gives

~~~math
 \begin{aligned}
    \mathbb E D(\mathcal L(B\mid W,T))
      &\le 3\mathsf I(B;C\mid T)
                    +2\mathsf H(W\mid T)-\mathsf H(B\mid T)-\mathsf H(C\mid T)
      \\ &=3g_{t+1}-g_t-2e .
 \end{aligned}
~~~

The same left side has the lower bound (5) with $\mathcal A=\mathcal Q_t$, $\mathcal B=\mathcal Q_2$. Since $h(\mathcal Q_t)\le th$, comparison yields

~~~math
          2(g_{t+1}-g_t)\ge e-2\epsilon(g_t+g_{t+1}-e)
                                  -C_\epsilon\rho t h .                  \tag{6}
~~~

For any $k\ge4$ take $\epsilon=k^{-2}$. We have $g_t+g_{t+1}-e\le f(k)$ for $1\le t\le k-2$. Multiply (6) by $(k-1-t)/2$, sum over this range and use

~~~math
          f(k)=(k-1)e+\sum_{t=1}^{k-2}(k-1-t)(g_{t+1}-g_t).
~~~

The error from the term with $\epsilon$ is at most $f(k)/2$. The coefficient of $e$ on the right after summing, including the initial $(k-1)e$, is $(k-1)(k+2)/4$. Hence for absolute constants $c_0=1/8$ and $C$,

~~~math
                   f(k)\ge c_0 k^2 e-Ck^9\rho h .                       \tag{7}
~~~

## Large blocks in the variational argument

Start with a family of positive ratio $r=e/h$ and projection bound $\lambda>0$. For any dyadic $k\ge4$ we show that

~~~math
 \begin{gathered}
    r>B k^7\lambda \quad\Longrightarrow\quad
       \text{some family with projection bound }2k\lambda
              \text{ has ratio at least } A_k r,
          \\ A_k=\frac{c_0 k}{\log_2 k},
 \end{gathered}                                                          \tag{8}
~~~

where $B\ge1$ is absolute.

First condition as in (4) at $t=2$. This preserves or increases $e=f(2)$ and puts projection bound $2\lambda$ on the new input and its second posterior. Use (7) with $\rho=2\lambda$. For $B\ge 4C/c_0$ the new $f(k)$ is at least $c_0 k^2 e/2$ under the premise of (8). Condition once more at $t=k$ using (4). Again the resulting $f(k)$ is at least $c_0 k^2 e/2$ and now **all** posteriors through $k$ have projection bound $2k\lambda$.

For this last family denote its posteriors by $\mathcal Q'_t$ and its offset deficit function by $f'$. Using (3) on dyadic blocks gives

~~~math
              f'(k)=\sum_{t=1,2,4,\ldots,k/2}\frac{k}{2t}e(\mathcal Q'_t).
~~~

Since $h(\mathcal Q'_t)\le t h$ for the original $h$, one term of positive deficit must have ratio at least $A_k r$. This proves (8).

Fix any $0<a<1$ and choose $k$ so large that $A_k\ge(2k)^a$. Iterate (8), multiplying the current projection bound by $2k$ at each step. The iteration stops since ratios are bounded by one. At the stopping step $s$ we have

~~~math
    (2k)^{as} r\le A_k^s r\le\min(1,B k^7(2k)^s\lambda)
                           \le (B k^7 (2k)^s\lambda)^a .
~~~

This gives (1). Zero deficits and $\lambda=0$ satisfy the theorem directly.

## Exponential decay in the number of rows

There is a useful quantitative improvement over simply fixing $a$. For $0<\lambda\le1$ put $R=2+\ln(1/\lambda)$. Then

~~~math
           e\le \lambda\exp(C_1\sqrt{R\ln R})h                            \tag{9}
~~~

for an absolute $C_1$. Indeed for large $R$ take $\ln k$ within one of $\sqrt{R\ln R}$ and use the preceding iteration with $a=\ln A_k/\ln(2k)$. Then $1-a=O(\ln\ln k/\ln k)$ and $\ln(B k^7)=O(\ln k)$. Bounded $R$ is covered by increasing $C_1$.

**Corollary.** Suppose $\nu_1,\ldots,\nu_L$ are independent random laws on $V$ satisfying

~~~math
       L^{-1}\sum_{l=1}^L\mathbb E F_{\nu_l}(U)\le\lambda_0\dim U
                      \qquad(U\le V^*)
~~~

for a sufficiently small absolute $\lambda_0>0$. Then for some absolute $c>0$,

~~~math
       \boxed{\mathbb E\delta(\nu_1*\cdots *\nu_L)
                                \ll (\dim V)\exp(-cL).}                 \tag{10}
~~~

First sample laws independently with replacement, choosing $l$ uniformly and drawing a fresh copy of $\nu_l$ each time. Use $\lambda_s$ for the maximum mean projection deficit divided by the projection dimension after $s$ draws, over all positive-dimensional projections. Assume $\dim V>0$ and omit the trivial case of vanishing deficits. By applying (9) on every projection with the common bound $\lambda_s$ we have, for $u_s=-\ln\lambda_s$ sufficiently large,

~~~math
                   u_{2s}\ge 2u_s-C_2\sqrt{u_s\ln u_s}.
~~~

Choose $\lambda_0$ small enough that at dyadic steps we have $u_{2s}\ge 3u_s/2$ inductively. Then $u_s\gg s$ at these steps. Indeed $u_s/s$ loses at most a fraction $(C_2/2)\sqrt{\ln u_s/u_s}$ at each doubling. These fractions are at most $1/4$ and are uniformly summable by geometric growth of $u_s$. Their complementary factors thus have product bounded away from zero.

This proves mean deficit at most $(\dim V)\exp(-c_1 s)$ with replacement for dyadic $s$. For $s\le L/2$, the probability all indices are distinct is at least $\exp(-s^2/L)$ by the [sampling argument](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#many-rows). Choose $s$ the largest power of two at most $\min(1/2,c_1/2)L$. Conditioning on distinct indices costs at most $\exp(c_1s/2)$. Adding the unused independent laws cannot increase deficit, proving (10) after adjusting for bounded $L$.

## Prescribing actual coefficients with fewer colors

Keep the setup of the [binary replacement theorem](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#the-binary-replacement-theorem). Thus $N/d\to\infty$, $d\to\infty$, $b$ is the fair binary entropy in nats per site at length $N$, and the independent fair starting words occupy $[-N-d,-d)$ and $[2d,2d+N)$. Let $m=2^r$ for an integer $r\ge1$ and $L\ge1$ an integer. Suppose

~~~math
       r L m b=o(1),\qquad
       s=\max(1,\lceil C r L m b d\rceil),\qquad I=[s,d-s)
~~~

with a sufficiently large absolute $C$.

**Interval theorem.** With probability at least $1-C r d\exp(-cL)$, for every $y\in(\mathbb Z/m\mathbb Z)^I$ one can increase both readings by the same $z(x)$ by replacing the starting words, where

~~~math
       z(X)=\sum_{i=0}^{d-1} z_i X^i,\qquad
       |z_i|\le L(2m-2-r),\qquad z_i\equiv y_i\pmod m\quad(i\in I).
                                                                        \tag{11}
~~~

The extra saving in $r$ comes from using a different number of color pairs for each digit. Digit $l$ only requires the row alphabet $[0,2^{l+1})$. Set

~~~math
           q_l=2^{l+1}-1,\qquad
           Q=L\sum_{l=0}^{r-1} q_l=L(2m-2-r).
~~~

Use the [same chunk and paired-color construction](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#producing-the-rows-from-the-outside-bits) with $2Q$ pairs of colors and auxiliary words of width $w=d-s$. Before grouping into rows the expected deficit $w-\log_2 |F|$ of each feasible binary family $F$ is $O(Qdb)$ by the same thinning calculation. Choose a deterministic coloring attaining this bound on average and keep $Q$ pairs with individual expected deficit at most twice the average. This selection uses expectations over the bits at fixed coloring and hence retains independence of the chosen families.

Allocate $L$ rows of $q_l$ pairs to each digit $l$. Within a row use the uniform law on the ordinary sumset of its families. It is supported on $[0,2^{l+1})^w$, and the [binary sumset inequality](../2026-12-18/quadratic-entropy-loss-for-integer-sums-and-short-shifts-at-every-small-modulus.md#sums-of-different-binary-families) gives expected deficit from $(l+1)w$ bits at most

~~~math
                  O((l+1)Q d b)=O(r L m d b).
~~~

Reveal the lower $l$ digits throughout the row. By the chain rule this same bound holds for the mean deficit of the conditional law of its top digit. Independently translate each row by an integer uniform from $0$ through $s$. By the [translation estimate](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#translation-on-an-ordinary-interval), each top-digit row restricted to $I$ has projection bound $O(r L m d b/(s+1))\le\lambda_0$ for our choice of $C$. The shifted exterior chunks remain disjoint and inside the stipulated intervals.

By (10), except with probability $O(rd\exp(-cL))$, the convolution in every digit group has support larger than half the binary space on $I$, so its differences give that entire space. Indeed support of size at most half forces deficit of at least one bit. Now [correct the digits successively](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#prescribing-the-digits-successively), including carries. The two points taken in any row have equal sampled lower digits at every coordinate, so their difference preserves all previously corrected digits. Its integer coefficients are bounded in absolute value by $q_l$. Paired colors realize it by a common change on the two outside words. Summing the heights gives $Q$, proving (11).

## At the entropy minimizers

Use the [minimizers and lifts](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#the-binary-replacement-theorem) with $n=2^j$, $N=2n$, and $d$ the degree of the lifted unit. Suppose $b=O((\ln j/j)^3)$. For any fixed $\eta>0$ choose

~~~math
      L=\lceil A j\rceil,\qquad
      m=\text{largest power of two at most } j^2/(\ln j)^{4+\eta}.
~~~

Then $r L m b=O((\ln j)^{-\eta})$, giving $s=o(d)$ in (11). Since $d\le N$, choosing $A$ large enough depending on a fixed $B>0$ gives failure probability at most $\exp(-Bj)$ for all sufficiently large $j$. The heights are polynomial in $j$, so the [same norm calculation](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#returning-to-the-two-outside-words) lifts the changes to the unit. The prescribed coordinates are actual coefficients in its power basis.

For the [full ideal theorem](full-ideals-of-binary-changes-modulo-growing-powers-of-two.md#statement-at-one-finite-multiplier) take instead $m$ the largest power of two at most $j^2/(\ln j)^{6+\eta}$ and the same $L$. Keep its original $m-1$ pairs per row. Its argument uses the restriction on $r$ only to control the number of groups and heights, for which $r=O(\ln j)$ and polynomial $m,L$ suffice. In that proof use (10) with its absolute threshold $\lambda_0$ in each group. The index estimate stays $\log_2[G:H]\ll r^3 Lm b d=o(d)$ and the failure bound becomes $O(rd\exp(-cL))$, again at most $\exp(-Bj)$ for $A$ large. Thus at this second modulus one obtains an entire invariant ideal at once.

Both conclusions concern actual binary replacements. They leave open the integer multiples of the modulus in the resulting changes, as well as uniform exponential growth.
