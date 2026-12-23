# Sparse intersections that recover the drop in the minimum

## A count at one multiplicative shift

Let $A$ be the binary subset sums of $1,x,\ldots,x^{n-1}$ at a [winning input](summing-the-loss-on-shortening-a-minimizing-word.md#the-finite-counts). Thus the prime has $n^3$ bits, the order is at least $n^3$, and

~~~math
        S=\ln|A|=F(n)=nr(n),\qquad s=r(n),\qquad \ell=\ln(1/s).
~~~

Assume $n$ sufficiently large and $s$ sufficiently small. Fix a sufficiently small absolute $\beta>0$ and set $b=\lfloor\exp(s^{-\beta})\rfloor$. Among the subsets $J\subseteq[0,n)\cap\mathbb Z$ with

~~~math
         B=\sum_{j\in J}\{u x^j:0\le u\le b,\ u\in\mathbb Z\},\qquad |B|\ge|A| ,
~~~

take one of least size. For $\lambda\ne0$ use either of the counts

~~~math
 \begin{aligned}
  T_B(\lambda)&=\max_t |B\cap(t+\lambda B)| ,
  \\ T_B^{(2)}(\lambda)&=\frac1{|B|^2}\sum_t |B\cap(t+\lambda B)|^2 .
 \end{aligned}
~~~

The second is the expected intersection size at the difference of two independent uniform points, the second scaled by $\lambda$.

**Theorem.** Every such choice satisfies

~~~math
 \boxed{\displaystyle
       |J|\ll s^\eta S+\frac{n(s-r(2n))}{\ell}}                       \tag{1}
~~~

for some absolute $\eta>0$. For **every** nonzero slope, both versions $T$ satisfy

~~~math
 \boxed{\displaystyle
       \ln T(\lambda)=2S-\ln|A+\lambda A|
                     +O\big(s^{2\beta} n(s-r(2n))\big).}             \tag{2}
~~~

In (2) one can drop minimality of $J$ and use any subset $B\subseteq bA$ with $`|B|\ge|A|`$, where $bA$ denotes a sum of $b$ copies. In particular one can use $A$ itself.

For each $i$ put $N=2^i$, $`s_i=r(N)`$, $`L_i`$ the smallest power of two at least $`s_i^{-\beta}`$ capped at $N$, and $`h=N/L_i`$. At the **left endpoints** $n=N+jh$ for $`0\le j<L_i`$, choose any winner and corresponding $B$. Put

~~~math
  V_{i,j}=\left(\frac{\ln T(x^h)/S-(1-h/n)}{1+h/n}\right)_+,
         \qquad W_i=\sum_{j=0}^{L_i-1} V_{i,j}.
~~~

For every sufficiently large $I$ with $`s_I`$ sufficiently small,

~~~math
 \boxed{\displaystyle
 \sum_{i\ge I}\sum_{j=0}^{L_i-1}
    \max_{\text{choices}}\left|
         V_{i,j}-\ln\frac{r(n)}{r(n+h)}\right|\ll s_I^\beta .}         \tag{3}
~~~

Thus the positive excess of a single intersection over the reference value $`|A|^{1-h/n}`$, measured on the indicated log scale, recovers the total drop with coefficient one. The [Abel formula with its constant term](the-constant-term-in-the-abel-sum-of-ordinary-losses.md#one-window-and-the-individual-rates) applies unchanged. Bounding the sum of the $`W_i`$ on the small-rate tail would give uniform growth. The estimate (3) does not prove that bound.

## An elementary way to reduce the number of positions

We first work in an arbitrary abelian group. On a list $`(g_j)_{j\in U}`$ of $n$ elements write $`A_R(a)`$ for sums on $R\subseteq U$ with digits zero through $a$. Fix a starting set $`J_0`$ and integers $a\ge1$, $q\ge16$. Define the cost

~~~math
        C=\ln|A_U(a+q)|-\ln|A_{J_0}(a)|.
~~~

For any $`1\le m_0\le n`$ there are $`J\supseteq J_0`$, positive integers $M,b'$ and a translation $v$ such that

~~~math
 \begin{gathered}
     M\cdot A_U(1)\subseteq v+A_J(b'),\qquad
     |J|\le|J_0|+m_0+4C/\ln q,
     \\ \ln(Mb')\ll\ln(2a)+(1+\ln(n/m_0))q\ln q .                      \tag{4}
 \end{gathered}
~~~

Here $M\cdot$ denotes scalar multiplication. The estimate pays only for log support still missing at the starting set.

Start with $`R=U\setminus J_0`$ and iterate while $`m=|R|`$ exceeds both $`m_0`$ and $4C/\ln q$. A single translate of $`-A_{J_0}(a)`$ contains the readings of at least $q^m e^{-C}$ of the $q$-ary words on $R$. Indeed form the sum with each distinct point on the starting set, then keep a largest fiber. A word determines its partner at a fixed sum.

Some $E\subset R$ with $`|E|>m/8`$ has two fixed digits at each of its sites for which **every combination** is the projection of a word in this fiber. To see this, if the largest such size is $d$, a family of words has size at most

~~~math
              \sum_{k=0}^d \binom mk\binom q2^k .
~~~

Split into sections by the last digit. Count the union once and each pairwise intersection once, an upper bound since $r\le1+\binom r2$ for $r\ge1$. The union has parameter at most $d$, every intersection at most $d-1$, proving the estimate by induction starting at zero sites, with empty intersections when $d=0$. For $d\le m/8$ the bound is at most $`2^m q^{m/4}<q^{3m/4}`$, a contradiction.

Let $`c_j`$ be the positive difference of the two digits at $j\in E$. Subtraction of pairs of completed words represents every sum

~~~math
            \sum_{j\in E}\epsilon_j c_j g_j,\qquad
                                      \epsilon_j\in\{-1,0,1\}
~~~

on $R\setminus E$ with coefficients of magnitude at most $q$ and on $`J_0`$ with coefficients of magnitude at most $a$. Write $Q=q!$. To replace each $`c_j`$ by $Q$, expand $`Q/c_j`$ in binary and apply the preceding representation **in parallel** for all sites in each bit plane. The sum of the bit weights is at most $2Q$. This gives bounds $2Qq$ and $2Qa$ respectively for all signed sums at scale $Q$.

Begin with coefficient bounds $1$ on $R$ and $a$ on $`J_0`$. If the current bounds are $D$ and $Da$, multiply the whole expression by $Q$, replace the eliminated sites by the preceding representations using at most $D$ signed sums, and replace $D$ by $3QqD$. The new bounds hold on $R\setminus E$ and $`J_0`$. The starting alphabet thus enters the log cost only once. Since at least an eighth of the remaining sites disappear each time, there are $`O(1+\ln(n/m_0))`$ steps. Translate the final symmetric ranges to nonnegative digits and use $b'=2Da$. This proves (4).

## Starting the reduction with a progression

Use the [fitted gcd and rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) at the winning algebraic lift $P$. Denote the full-width gcd there by $G$, its degree by $d$, its log measure by $H$, and its shift excess by $`E_G`$. We have, for some $\rho>0$,

~~~math
  P\mid G,\quad X=S-nH,\quad
  0\lt X\ll n(s-r(2n)),\quad d\ell\ll s^\rho X,\quad E_G(n)\ll X .
~~~

For the excess bound see also [the native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). In the following application take $\beta$ at most a quarter of the exponent $\delta$ in the [supporting line bound (1)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) and at most $\rho/2$. Put $\eta=\beta/2$.

Apply (4) **in the additive group of $\mathbb Z[T]/(G)$** to $`g_j=T^j`$ for $`0\le j<n`$, with

~~~math
           q=\lceil s^{-\eta}\rceil,\qquad m_0=\lceil s^\eta S\rceil .
~~~

Here $`m_0\asymp s^\eta S`$ and $`1+\ln(n/m_0)\ll\ell`$ by the [lower bound for the rates](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). For $a$ with $\ln(2a)\ll s^{-\eta}$, the [recurrence zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives

~~~math
           \ln|A_U(a+q)|\le nH+O(E_G(n)+d\ln(a+q+1))\le nH+O(X).
~~~

Use [the union of progressions (14)](injectivity-at-strides-longer-than-the-inverse-rate.md#a-union-of-progressions-without-a-small-excess-assumption) with $V=s^{-\eta}$. Its starting set satisfies

~~~math
     |J_0|\le (n-1)H/V+d\ll s^\eta S,\qquad
     \ln |A_{J_0}(a)|\ge nH,\qquad a=\lceil2\pi\exp(2V)\rceil .
~~~

Alternatively when $X$ is at most a sufficiently small fraction of $S$, **all multiples of any one prime** between $s^{-1-\eta}$ and $2s^{-1-\eta}$ below $n$ work by [the prime stride bound (11)](injectivity-at-strides-longer-than-the-inverse-rate.md#the-count-on-one-sparse-progression). In either case $C\ll X$. Thus (4) gives

~~~math
          |J|\ll s^\eta S+X/\ell,\qquad
          \ln(Mb')\ll s^{-\eta}\ell^2=o(s^{-\beta}) .
~~~

Reduction modulo $p$ at $x$ is a homomorphism because $P\mid G$. We have $b'\le b$ and $`M<p`$ since $s^{-\beta}=o(n)$, so multiplication by $M$ preserves cardinality at the prime. The inclusion in (4) proves (1).

There is a version using just the irreducible factor. Run (4) at the prime itself with the [progressions at the marked unit (2)](a-sparse-progression-at-an-ordinary-minimum.md#keeping-the-linear-term-on-every-prefix). With $`H_P=\ln M(P)`$ this gives $`|J|\ll s^\eta S+(S-nH_P)/\ell`$ since $`H_P\le H`$ and the full count at alphabet $a+q$ has the preceding upper bound by reduction. Using the fitted gcd in (1) allows the smaller residual $X$ even if it contains other nontorsion factors.

## Preserving all intersection counts

Write $`A_v`$ for the full binary support at length $v$ at the chosen prime. Then $`A_n=A`$. For any $A,B$ as in the theorem put

~~~math
  D=\ln|(2b+2)A|-S\ll s^{\delta-\beta} n(s-r(2n))
~~~

by the supporting line bound at length $n$. In particular $`0\le\ln|B|-S\le D`$. For finite nonempty sets use

~~~math
            |U-W|\,|V|\le |U-V|\,|V-W| .
~~~

Indeed choose one pair for each difference $u-w$ and send it and $v$ to $(u-v,v-w)$. Now $`|A-B|\le e^{S+D}`$ since $-A$ is a translate of $A$, and likewise $`|B+B|,|B-B|\le e^{S+D}`$. Applying the inequality twice with intermediate sets $A,\lambda A$, then in reverse with $B,\lambda B$, gives

~~~math
        \left|\ln|B-\lambda B|-\ln|A-\lambda A|\right|\le 2D .
~~~

The maximum intersection and its pair-weighted mean satisfy

~~~math
    \frac{|B|^2}{|B-\lambda B|}
     \le T_B^{(2)}(\lambda)\le T_B(\lambda)
     \le \frac{|B-B|^2}{|B-\lambda B|}.
~~~

The first inequality is Cauchy–Schwarz. For the last, take $V=B\cap(t+\lambda B)$ of maximum size in the difference inequality with $U=B$ and $W=\lambda B$. Since $-\lambda A$ is a translate of $\lambda A$, we have proved (2), with the stronger error $O(D)$.

## Summation on the left endpoints

Use the concave majorant $G(t)$ of $F(t)$, its ratio $g(t)$ and the numbers $`e(n),P_i,B_i`$ from [estimates (6)–(8)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum). Here $G(t)$ denotes a function of length, unrelated to the polynomial above. Write $`L=L_i`$, $`t_j=N+jh`$ and

~~~math
       z_j=\ln\frac{g(t_{j-1})}{g(t_j)}\quad(1\le j\le L),\qquad
       y_j=\ln\frac{r(t_j)}{r(t_{j+1})}\quad(0\le j\lt L).
~~~

Thus $`z_j\ge0`$, $`\sum_{j=1}^L z_j=B_i`$ and $`|y_j-z_{j+1}|\ll P_i`$. For $`n=t_j`$ we have

~~~math
       A_{n+h}\subseteq A+x^h A\subseteq 2A_{n+h}.
~~~

The binary count at length $n+h$ is at least $F(n+h)$ by the common lift through $2n$. By (2) with the stronger error, $`V_{i,j}`$ differs by $`O(s_i^{-\beta}P_i)`$ from the positive part of

~~~math
          1-\frac{\ln|A+x^h A|}{(1+h/n)S}.
~~~

The last expression is at most $`1-e^{-y_j}\le y_j`$. For $j\ge1$, apply the supporting line at $n+h$ with digits through two and at $n-h$ with binary digits, both at this winner. Adding cancels the slope and gives

~~~math
       \ln|A+x^h A|\le 2S-F(n-h)+O(S P_i).
~~~

Hence the same expression is at least

~~~math
    \frac{n-h}{n+h}\left(\frac{r(n-h)}{r(n)}-1\right)-O(P_i)
                    \ge (1-2/L)z_j-O(P_i).
~~~

For $j=0$ simply use nonnegativity of $`V_{i,0}`$. These inequalities allow all choices independently. In particular the positive part of $`V_{i,j}-z_{j+1}`$ is $`O(s_i^{-\beta}P_i)`$. Using $`|v|=2v_+-v`$ and the lower bounds on $`V_{i,j}`$, the inner sum in (3) is at most

~~~math
          z_L+2B_i/L+O(L s_i^{-\beta}P_i).
~~~

At $t=2N$, concavity gives $G(t)-G(t-h)\ge(h/t)(G(2t)-G(t))$. Rearrangement yields $`z_L\ll B_{i+1}/L`$. Now [the summation in (11)](summing-the-loss-on-shortening-a-minimizing-word.md#one-interval-of-lengths) applies, proving (3).
