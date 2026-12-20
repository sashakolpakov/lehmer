# The least overlap and the upper tail for two lists with equal sums

## Two finite tests

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and $m=\lfloor n/2\rfloor$. On $[0,m)$ choose two ordered lists of length $h$ with repetitions allowed, uniformly subject to equal sums of powers of $x$ modulo $p$. Write $A_h$ for the number of such pairs and $L_h$ for the number of **distinct** indices occurring on both sides. Put

~~~math
   \mu_h=h^2/m,\qquad
   q=\min\{h\ge1:(2h)^{2h}A_h\ge(2h)!\,m^{2h}\}.
~~~

The [two-colour theorem](two-colours-for-an-equal-sum-and-doubling-the-interval.md#an-equivalent-question-without-a-crossing) shows that a fraction $e^{-o(h)}$ of pairs with linearly many common indices would suffice for uniform exponential growth of ordinary subset sums. We can allow any fixed exponential loss. In fact uniform growth is equivalent to either of these assertions.

* There are absolute $\eta>0$ and $C<\infty$ such that for all sufficiently large eligible inputs and all $1\le h\le m$,
  $\Pr(L_h\ge\eta h)\ge e^{-Ch}$.
* There is an absolute $\delta>0$ such that at all sufficiently large eligible inputs with $q\le\delta m$,
  $\Pr(L_q\ge 2\mu_q)\ge e^{-\mu_q/3}$.

In the second test one can replace $2$ by any fixed $a>1$ and $1/3$ by any fixed positive number below $a\ln a-a+1$. The tests are open.

## The extremum and the distribution forced by failure

If uniform growth fails, there is a sequence with $S\to\infty$, $S=o(n)$, where $S$ is the log number of ordinary subset sums on the full $n$ positions, such that

~~~math
   \boxed{\displaystyle
      \min_{1\le h\le m}\frac{\mathbb E L_h}{h}
                 \sim \frac{S}{2n},\qquad q\sim S/4 .}                  \tag{1}
~~~

A sequence of lengths attains the minimum to relative error $o(1)$ **if and only if** $h\sim S/4$.

For every such choice of lengths, put $\mu=\mu_h$. Then $\mu\to\infty$, $\mu=o(h)$ and $L_h/\mu\to1$ in probability. We have the Poisson upper tail on scale $\mu$,

~~~math
   \boxed{\begin{aligned}
       \ln\mathbb E e^{t L_h}&=\mu(e^t-1)+o(\mu) &&(t>0),
          \\ \ln\Pr(L_h\ge a\mu)&=-\mu(a\ln a-a+1)+o(\mu) &&(a>1),
   \end{aligned}}                                                       \tag{2}
~~~

for fixed $t,a$. At larger thresholds the formula extends all the way up to the entire list. For any integers $j\le h$ with $j/\mu\to\infty$,

~~~math
          \boxed{\displaystyle
          \ln\Pr(L_h\ge j)=j\ln(\mu/j)+j+o(j).}                         \tag{3}
~~~

In particular any positive fraction of shared indices costs more than every fixed exponential rate in $h$. Also $\ln\mathbb E 2^{L_h}\sim\mu$. The colourings obtained by matching one pair at every shared index therefore contribute this much to the logarithm of the mean.

## Finding the minimizing length

Use the [sequence in the Fourier transition](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). There is a nontorsion algebraic unit reducing to $x$ with degree $d\le\sqrt n$ and log measure $H\sim S/n$ tending to zero, with $H\gg 1/\ln^3(2n)$. All the counts $A_i$ for $i\le 2m$ agree with their counts at the unit. A nonzero algebraic reading of such a difference would have log absolute norm at most $d\ln(4m)+mH=o(n)$, excluding divisibility by $p$.

Write $A_0=1$, $M_i=A_i/m^{2i}$ and $B_i=A_i/A_{i-1}$. The [walk limit (6)](two-colours-for-an-equal-sum-and-doubling-the-interval.md#a-sequence-with-almost-no-gain-from-doubling) gives $q\sim S/4$ and, for $2h/(mH)\to v>0$ finite,

~~~math
    \frac{\ln M_h}{mH}\to f(v)=v\ln u-u,\qquad
    \frac{B_h}{m^2}\to u^2,\qquad u=\min(1,v).                         \tag{4}
~~~

For the second limit use log convexity of $M_i$ and secants from $v\pm\epsilon$, since $f'(v)=\ln u$ even at $v=1$. At $v=0$ the first limit extends with $f(0)=0$ by monotonicity. The [marked-slot estimate (5) and its proof](two-colours-for-an-equal-sum-and-doubling-the-interval.md#how-many-distinct-indices-coincide) give

~~~math
       (1+C\sqrt{h/m})^{-2}\frac{hm}{B_h}
       \le\frac{\mathbb E L_h}{h}\le\frac{hm}{B_h}\qquad(1\le h\le m).
                                                                         \tag{5}
~~~

Hence in (4) the mean fraction divided by $H$ tends to $v/(2u^2)$, which has unique minimum $1/2$ at $v=1$. If $h/(mH)\to\infty$ the same quotient tends to infinity by $B_h\le m^2$.

## Excluding all shorter lengths

Consider the remaining case $\rho=h/(mH)\to0$. We show $B_h/m^2=o(\rho)$, completing (1) by (5). The point is uniformity even when $h$ is much smaller than $d$.

With $R=\ln(e/H)$, the [inverse cube pressure estimate (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives, for $0<t\le H$ and $k\le 2m$,

~~~math
        A_k \frac{(t/2)^{2k}}{(k!)^2}
          \le \exp\big(Cm(t^2+H\exp(-c(H/t)^3))\big).                \tag{6}
~~~

Indeed the exponential of $t$ times the sum of the $m$ character cosines at the unit has nonnegative contributions after integration. Keeping $k$ positive and $k$ negative slots gives the left side. Supermultiplicativity bounds the integral by the exponential of $m$ times the limiting pressure. For $t\le c_0 H/R^{1/3}$ with $c_0$ sufficiently small, the second term inside the bound is $O(t^2)$, since $y^2 e^{-c y^3}\ll H$ at $y=H/t\ge R^{1/3}/c_0$.

First suppose $\rho\le R^{-4}$. Take $b=\lceil R\rceil$, $k=bh$ and $t=c_0\min(\sqrt{k/m},H/R^{1/3})$. Here $k\le 2m$ eventually. By (6),

~~~math
      A_k^{1/k}\ll m k+k^2R^{2/3}/H^2=:D .
~~~

Also $A_h^{1/h}\ge mh/(2e)$ by counting multiplicity vectors as in the two-colour proof. Log convexity then gives

~~~math
   B_h\le(A_k/A_h)^{1/(k-h)}
       \ll D\big(C' D/(mh)\big)^{1/(b-1)}\ll D ,
~~~

since $D/(mh)=b+b^2\rho R^{2/3}/H\le e^{O(R)}$. Consequently
$B_h/(m^2\rho)\ll b H+b^2\rho R^{2/3}=o(1)$.

Next suppose $R^{-4}<\rho=o(1)$. Now $d\ln(4m)=o(h)$ by the degree and measure bounds above. Restrict both lists to the first $w=\lfloor h/H\rfloor$ positions. Conjugate readings of one list have modulus at most $h\max(1,|z|^w)$ at a conjugate $z$. The [norm packing argument](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) gives at most $(10h)^d e^{wH}$ sums. Cauchy–Schwarz gives $A_h^{1/h}\gg(h/H)^2$. Use (6) with $k=2h$ and $t=c_1 H/\ln^{1/3}(e/\rho)$ at sufficiently small absolute $c_1$. Then $mt^2=o(h)$ and $mH\exp(-c(H/t)^3)\ll h$. This gives

~~~math
       B_h\le(A_{2h}/A_h)^{1/h}
                  \ll (h/H)^2\ln^{4/3}(e/\rho)=o(m^2\rho) .
~~~

These estimates complete the exclusion.

## Marking several common indices

From now on $h\sim S/4$. For $0\le j\le h$ let $F_j=\mathbb E\binom{L_h}j$ and use the falling factorial $(b)_j=b(b-1)\cdots(b-j+1)$. We have

~~~math
   \binom hj^2 j! (m-2(h-j))_j\frac{A_{h-j}}{A_h}
      \le F_j \le
   \binom hj^2 j! m^j\frac{A_{h-j}}{A_h}.                             \tag{7}
~~~

For the upper bound mark $j$ slots on each side, pair them by a bijection, and give each matched pair the same index. This counts every choice of $j$ common indices at least once. For the lower bound fill the remaining slots with an equal-sum pair first and then give the marked pairs distinct indices avoiding all the remaining entries. Every marked index occurs exactly once on each side, so there is no overcount for a given choice of marked indices. The two bounds differ by a factor at most $\exp(O(jh/m))$.

For every sequence $1\le j\le h$ we claim

~~~math
                   \ln F_j=j\ln\mu-\ln(j!)+o(j).                     \tag{8}
~~~

If $j=o(h)$, all the ratios $B_i/m^2$ for $h-j<i\le h$ tend uniformly to one by (4). Substitute in (7) and use $(h)_j=h^j\exp(O(j^2/h))$. Otherwise pass to a subsequence with $j/h\to\theta\in(0,1]$. Then

~~~math
 \begin{aligned}
        \ln(M_{h-j}/M_h)
          &= 2h((1-\theta)\ln(1-\theta)+\theta)+o(h),
        \\ 2\ln((h)_j/h^j)
          &=-2h((1-\theta)\ln(1-\theta)+\theta)+o(h).
 \end{aligned}
~~~

The first identity follows from (4), including $f(0)=0$, and the second from Stirling with $0\ln0=0$. These terms cancel in (7), proving (8) uniformly by the subsequence argument.

## From the marked counts to the tail

Since $\mu\sim mH^2/4\to\infty$, the first two cases of (8) give the claimed convergence in probability by the second moment method. For $z=e^t-1>0$,

~~~math
         \mathbb E e^{tL_h}=\sum_{j=0}^h F_j z^j .
~~~

By (8) this lies between the exponential series through order $h$ at $\mu z e^{\pm\epsilon_h}$ for some $\epsilon_h\to0$. The upper bound follows from the whole series and the lower from the term nearest $\mu z$ by Stirling, since $\mu=o(h)$. This proves the first limit in (2).

Exponential Markov at $t=\ln a$ gives the upper bound on the tail. For the lower bound take $b>a$ and tilt the law by $b^{L_h}$, normalized to probability. The scaled log moment generating function under the tilt converges to $b(e^s-1)$ for $s$ in a neighborhood of zero. Its derivative at zero is $b$, so exponential Markov at small positive and negative $s$ puts probability tending to one on $[a\mu,(2b-a)\mu]$. Removing the tilt gives lower log rate $b-1-(2b-a)\ln b$. Let $b\downarrow a$.

For (3) use $\Pr(L_h\ge j)\le F_j$. Fix $\epsilon>0$ and put $k=\lceil(1+\epsilon)j\rceil$. If $k\le h$, the contribution to $F_j$ from $L_h\ge k$ is at most $\binom kj F_k$. By (8) its ratio to $F_j$ is at most

~~~math
           \frac{\mu^{k-j}}{(k-j)!}\,e^{o(j)}=o(1).
~~~

For $k>h$ that contribution is zero. Thus $\Pr(L_h\ge j)\ge(1-o(1))F_j/\binom kj$. The logarithm of the binomial factor divided by $j$ tends to $(1+\epsilon)\ln(1+\epsilon)-\epsilon\ln\epsilon$. Let $\epsilon$ decrease to zero and apply Stirling to (8) to prove (3).

## Checking both directions of the tests

Failure of growth contradicts both tests by (2) and (3) at $h=q$, since $2\ln2-1>1/3$. Under uniform growth, the [translated dissociated set bound](two-colours-for-an-equal-sum-and-doubling-the-interval.md#how-many-distinct-indices-coincide) gives $A_h\le(Cmh)^h$ for a fixed $C$. Pairs with $L_h=h$ alone contribute $(m)_h h!\ge(mh/e^2)^h$, proving the first test even with $\eta=1$. Also $A_h/m^{2h}\le(Ch/m)^h$ cannot reach $(2h)!/(2h)^{2h}\ge e^{-2h}$ for $h\le\delta m$ if $C\delta<e^{-2}$. This proves the second test.
