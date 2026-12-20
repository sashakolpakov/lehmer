# The second-order cost of disjoint lists at one integer

## A test using integer counts

Let $p$ be an $n$-bit prime, $x$ have order at least $n$ and $m=\lfloor n/2\rfloor$. Use the powers $1,x,\ldots,x^{m-1}$ modulo $p$. Let $A_i$ count pairs of ordered lists of $i$ positions with equal sums of powers. Repetitions are allowed. Let $D_i$ count those pairs with **no position in common**. Take $A_0=D_0=1$ and write $P_i=D_i/A_i$. Compute

~~~math
 \begin{aligned}
     q&=\min\{j\ge1:(2j)^{2j} A_j\ge (2j)!\,m^{2j}\},
     &T&=q^2/m,
     \\ U&=m q^2 A_{q-1}/A_q,
     &h_*&=\lceil U\rceil .
 \end{aligned}
~~~

As in the [first factorial test](an-exponential-bound-for-disjoint-lists-at-every-prime.md#one-shorter-length-is-enough), $q\le m$ for large inputs.

**Theorem.** Uniform exponential growth of ordinary subset sums is equivalent to the following assertion. There is an absolute $\delta>0$ such that whenever $q\le\delta m$ at a sufficiently large eligible input,

~~~math
             \boxed{\displaystyle
                    (m+2h_*)^m D_{h_*}^2\le m^m A_{h_*}^2 .}          \tag{1}
~~~

The comparison asks for $`P_{h_*}\le(1+2h_*/m)^{-m/2}`$. Its negative log threshold is $`h_*-h_*^2/m+O(h_*^3/m^2)`$. In particular an upper bound $`e^{-h_*}`$ suffices. The [previous fixed multiple test](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#a-fixed-multiple-suffices) at $\lceil T\rceil$ used a fixed positive margin above exponent one. Here the length uses one more ratio of unrestricted counts, and the required exponent per entry is **below one**.

Indeed uniform growth already forces $q\gg m$ by the [Fourier tail at the crossing](a-single-endpoint-count-at-the-factorial-crossing.md#why-this-particular-crossing) applied to the first half. The full list is two translates of this half and at most one more position, so its exponential growth implies the same for the half.

For the converse, if uniform growth fails use the [sequence at the shorter crossing](an-exponential-bound-for-disjoint-lists-at-every-prime.md#where-the-exponential-bound-would-break-down). It admits a lifting unit of degree $d\le\sqrt n$ and log measure $H\to0$, with $H\gg1/\ln^3(2n)$. We have $q\sim mH/2$ and $U\sim T$ by the [limit of consecutive walk moments](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length). We will prove

~~~math
          \boxed{\displaystyle
           -\ln P_{h_*}\le h_*-\frac54\frac{h_*^2}{m}
                           +O\left(\frac{h_*^{5/2}}{m^{3/2}}\right).}  \tag{2}
~~~

This contradicts (1), since $`h_*/m\to0`$. The comparison (1) itself remains open.

## A coefficient formula with an error below the correction

On the same sequence put $a_i=A_i/(i!)^2$, $b_i=D_i/(i!)^2$. Include the width as a second argument $a_i(v),b_i(v)$ when working on the first $v$ positions. Define

~~~math
       W_c(z)=\sum_{l\ge0}\frac{c!z^l}{l!(c+l)!},\qquad
       W=W_0,\qquad
       G_h(z)=W(z)^{m-2h}W_1(z)^{2h}.
~~~

Thus $W(z)=I_0(2\sqrt z)$ and $W_1=W'$. For $h/T$ in any fixed compact subinterval of $(0,\infty)$ we have

~~~math
  \boxed{\displaystyle
    -\ln P_h
      =\max_{0\le j\le 2T}
          \ln\left(\frac{a_h}{a_{h+j}}[z^j]G_h(z)\right)
                   +O(mH^5).}                                        \tag{3}
~~~

The maximum is over integers. The lower bound holds with no error at every input with $2h\le m$, interpreting the cost as infinite if $D_h=0$. The upper bound at an exact length is the Tauberian step. A single generating function value can be supported on the wrong lengths. We find two lengths on opposite sides of the required one and concatenate returns on shorter intervals.

To see why this suffices, write $u_i=m a_{i-1}/a_i$. By the [smooth rate estimates (5)](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#smooth-variation-on-both-intervals), $u_i\le U\exp(O(\sqrt{d\ln(4m)/T}))$ uniformly from $h$ through $h+2T$, which are below $q$ eventually. Indeed the leading term for $\ln u_i$ is nondecreasing, so we can compare directly to $u_q=U$. Consequently $a_h/a_{h+j}\le (U/m)^j\exp(o(mH^5))$ in (3). Bounding each term by the entire series at $y=U/m$ gives

~~~math
     -\ln P_h\le\ln G_h(y)+O(mH^5)
          =U-\frac{U^2}{4m}-\frac{hU}{m}+O(mH^5).                    \tag{4}
~~~

Here $\ln W(y)=y-y^2/4+O(y^3)$ and $\ln(W_1(y)/W(y))=-y/2+O(y^2)$. Repeated matches at one site give the first correction. The sites already occupied by a disjoint return give the second. Taking $`h=h_*`$ proves (2).

## The exact reinsertion weights

Record multiplicities $R_s,S_s$ at every site. The weight of a table is $\prod_s 1/(R_s!S_s!)$. The total weight of returning tables at length $i$ is $a_i$, and the disjoint ones have weight $b_i$. Delete $\min(R_s,S_s)$ pairs at each site. For a fixed residual table with unsigned multiplicities $c_s=|R_s-S_s|$, putting back $l$ pairs at site $s$ multiplies the weight by $c_s!/(l!(c_s+l)!)$. Deletion is unique, so the full multiplier at $j$ pairs is $[z^j]\prod_s W_{c_s}(z)$.

Among residual tables at length $h$ with $2h\le m$, this multiplier is bounded below by $[z^j]G_h(z)$. Indeed Vandermonde's identity gives

~~~math
        [z^j] W_c W_e
             =\binom{c+e+2j}{j}\frac{c!e!}{(c+j)!(e+j)!}.
~~~

For $c\ge e+2$, replacing $(c,e)$ by $(c-1,e+1)$ multiplies this by $(c+j)(e+1)/(c(e+1+j))\le1$. Balance the $c_s$ until all are zero or one, using $\sum_s c_s=2h$. Other factors have nonnegative coefficients throughout. Thus $a_{h+j}\ge b_h[z^j]G_h$ for every $j$. This proves the lower bound in (3).

## Estimating one coefficient

Write $g_j=[z^j]G_h(z)$. Uniformly for $1\le j\le2T$, with $z=j/m$,

~~~math
             \ln g_j=\ln G_h(z)-j\ln z+O(\ln m+mH^6).               \tag{5}
~~~

Here is an elementary verification. The sequences of coefficients of $W_0$ and $W_1$ are log concave, so the same holds for their convolution products. Indeed the upper triangular matrices with entries $c_{s-r}$ for $s\ge r$, zero below, have nonnegative minors of order two by decreasing consecutive ratios. Multiplication convolves the coefficients and preserves these minors by Cauchy–Binet, using finite truncations.

Set $z_0=g_{j-1}/g_j$. In the distribution with probabilities $g_i z_0^i/G_h(z_0)$ the index $j$ is a mode. The coefficients satisfy

~~~math
                (m-2h-j+1) g_{j-1}\le jg_j\le m g_{j-1}.
~~~

For the first inequality insert a single pair at one of the unused $W_0$ sites and mark it. For the second, $W_c'\le W_c$ coefficientwise. Thus $z\le z_0\le z(1+O(H^2))$. The mean at $z_0$ is at most $mz_0\le 2j$ by the derivative bound, so at least half the probability lies at indices through $4j$. The probability at the mode is therefore at least $1/(8j+2)$.

Finally the derivative of $\ln G_h(e^s)-js$ at $s=\ln z$ is $O(jH^2)$, and its second derivative up to $\ln z_0$ is $O(j)$ by the two power series at zero. Changing the argument costs $O(jH^4)=O(mH^6)$, proving (5). For $j=0$ use $g_0=1$.

## Two shorter returns whose disjoint lengths bracket the target

Take $v=\lfloor m^{3/4}\rfloor$, $k=\lfloor vh/m\rfloor$ and $J=\lfloor 2vT/m\rfloor$. At width $v$ consider each input length $k\le i\le k+J$. Write $B_i(v)=A_i(v)/A_{i-1}(v)$ and $u_i(v)=vi^2/B_i(v)$. We will use

~~~math
 \begin{aligned}
      \ln a_i(v)&=v f(i/v)+O(d\ln(4m)),
      &u_i(v)&\le (1+o(1))vT/m .
 \end{aligned} \tag{6}
~~~

Here $f(s)=\Phi(s)-2s(\ln s-1)$ in the [smooth walk bound (3)–(4)](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error). All counts lift since any nonzero difference would have log absolute norm at most $d\ln(4m)+mH=o(n)$ and norm divisible by $p$. The first estimate follows by Stirling, also at width $m$. The second follows from
$\ln(u_i(v)/v)=-f'(i/v)+O(\sqrt{d\ln(4m)/i})$ by comparison with $q/m$ as in (4). Indeed $i/v\asymp H^2$, $q/m\sim H/2$, $f'$ is nonincreasing and $d\ln(4m)=o(vH^2)$. We also have $|f'|\ll\ln m$ on these slopes by the derivative bounds there and $\Phi'(H)=o(1)$.

Under the normalized returning law at $i$ let $C=\sum_s\min(R_s,S_s)$. By marking a slot on each side,

~~~math
             \mathbb E C\le\mathbb E\sum_s R_s S_s=u_i(v).
~~~

The expected number of ordered same-side repetitions is $O(vH^3)$. For uniform frequency $\xi$ let $F(\xi)=\sum_{s<v}\exp(2\pi\mathrm i\xi x^s/p)$. Marking two slots on the first side yields

~~~math
  \begin{aligned}
    \mathbb E\sum_s R_s(R_s-1)
       &\le \frac{i(i-1)}{A_i(v)}
                   \mathbb E_\xi |F(2\xi)|\,|F(\xi)|^{2i-2}
       \\ &\le\frac{i(i-1)}{\sqrt{B_i(v)}}\ll i\sqrt{i/v}.
  \end{aligned}                                                       \tag{7}
~~~

For the second line, Cauchy–Schwarz gives the square root of $A_{i-1}(v)$ times the square root of $\mathbb E|F(2\xi)|^2|F(\xi)|^{2i-2}$. The latter expectation is at most $A_i(v)$ by Hölder since doubling preserves the uniform law. Use $B_i(v)\ge A_i(v)^{1/i}\gg vi$ by log convexity and the pairs using identical sets. The same estimate holds on the second side.

Restrict to tables where the combined repetition count in (7) on the two sides is at most $C_0 vH^3$ for a sufficiently large constant. At the last input $i=k+J$ also require $C\le J$. By Markov and (6) these restrictions retain at least a quarter of the weight at every input. Choose one residual length $r_i=i-C$ carrying at least $a_i(v)/(4(i+1))$ of weight before deletion among these tables. Then

~~~math
           r_k\le k,\qquad r_{k+J}\ge k .
~~~

If some $r_i=k$ use this input alone. Otherwise choose adjacent inputs $i,i+1$ with $r_i<k<r_{i+1}$. In the following $i$ denotes the smaller input or the single one. Put

~~~math
           j=\lfloor m(i-k)/v\rfloor,\qquad z=\max(1,j)/m .
~~~

In particular $0\le j\le2T$. At either chosen input $l$, at least $2r_l-O(vH^3)$ positions are occupied after deletion. Indeed deletion cannot increase either repetition count, and $c-1\le c(c-1)$ at each occupied site. Use $W_c(z)\le W_1(z)$ there and $W(z)$ elsewhere. The coefficient of degree $l-r_l$ is at most the value of the product divided by $z^{l-r_l}$. Since $\ln(W/W_1)=O(H^2)$, the weight retained at this input gives

~~~math
 \begin{aligned}
  \ln b_{r_l}(v)\ \ge\ &
       \ln a_l(v)+(l-r_l)\ln z-v\ln W(z)
       \\ &+2r_l\ln(W(z)/W_1(z))-O(vH^5+\ln m).
 \end{aligned} \tag{8}
~~~

The same argument applies if only one input is used. Choosing adjacent inputs avoids needing any regularity of the residual lengths.

## Concatenating at an exact length

Use $N=\lfloor m/v\rfloor-1$ consecutive intervals of width $v$. Take the mixture of the chosen inputs with average residual length $k$. Round the number of copies with the larger residual length down to an integer and use the smaller one on all other intervals. The sum $R$ of residual lengths then satisfies $0\le Nk-R\le k+J$. In particular the missing length $a=h-R$ satisfies

~~~math
           v h/m\le a\le 2v h/m+N+k+J,\qquad a\asymp vH^2 .
~~~

At least $v$ positions remain free. Use just $w=\lceil a/H\rceil\asymp vH$ consecutive free positions. By [norm packing](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) the log number of binary readings there is at most $wH+d\ln(10w)=O(a)$. The [fixed distance bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) supplies two disjoint sets of size $a$ with equal sums. Its subtracted error $(C_1a/w)^a$ is smaller than every fixed exponential in $a$ since $a/w\to0$. This last table has weight one.

Translation preserves the return property. Concatenation multiplies factorial weights, and the intervals determine the decomposition. Thus $\ln b_h$ is bounded below by the sum of (8) over these $N$ intervals. To see the precision of the sum, each chosen $l$ satisfies $|l/v-(h+j)/m|\le 3/v$. Using (6), the derivative bound there and $0\le f(s)\le 2s(1-\ln s)$ for small $s$ gives

~~~math
       \sum_{\rm blocks}\ln a_l(v)
            =\ln a_{h+j}+O((Nd+v)\ln(4m)).
~~~

The bounds on $f$ follow from $`A_i(v)\ge \binom{v}{i}(i!)^2`$ for $i\le v$ by taking the limiting rate, and the trivial upper bound $A_i(v)\le v^{2i}$. Also $R=h+O(v)$ and $\sum_{\rm blocks}(l-r_l)=j+O(v+N)$. The lost width is at most $2v$. Since $|\ln z|\le\ln m$ and $(Nd+v)\ln(4m)=o(mH^5)$, this gives

~~~math
            \ln b_h\ge \ln a_{h+j}+j\ln z-\ln G_h(z)-O(mH^5).
~~~

Use (5) if $j>0$. If $j=0$, then $\ln G_h(1/m)=O(1)$ suffices. Thus for one $j$ in the specified range,

~~~math
             \ln b_h\ge\ln a_{h+j}-\ln g_j-O(mH^5).
~~~

Subtracting from $\ln a_h$ proves the other direction in (3). The argument uses no condition on how the conjugates of the lifting unit are distributed.

## Bounds in the direction of the proposed inequality

There is an unconditional estimate at the proposed length. Along **every** sequence of eligible inputs with $q/m\to0$, take $`h=h_*`$. Then

~~~math
              -\ln P_h\ge (e^2-o(1))\,h^2/m .                         \tag{9}
~~~

For the proof put $M_i=A_i/m^{2i}$, $B_i=A_i/A_{i-1}$. Log convexity and the crossing give $1\ge B_q/m^2\ge M_q^{1/q}\ge e^{-2}$. Hence $T\le U\le e^2 T$. Also $q\gg m/\ln^4 m$. Indeed the log support $S$ on these $m$ sites is $\gg m/\ln^3 m$ by the [dissociation estimate (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). The [tail bound (4)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) uses just translations of a dissociated subset and applies at this width. It gives $e^{-2q}\le M_q\le16^{-q}+\exp(-c S/\ln(em/S))$, proving the claim. In particular $h^2/m\to\infty$.

Take $j=\lfloor e^2h^2/m\rfloor$ and $i=h+j$. We have $i=o(q)$ and $i\ln(em/i)=o(q)$ since $h\asymp q^2/m$. The identical-set terms give $\ln M_i\ge-O(i\ln(em/i))$. By minimality of $q$ and Stirling, $\ln M_{q-1}\le-2(q-1)+O(\ln q)$. Thus

~~~math
             B_i/m^2\le (M_{q-1}/M_i)^{1/(q-1-i)}
                         \le e^{-2+o(1)} .
~~~

Reinsert $j$ pairs on distinct empty sites in a disjoint table at $h$. This gives

~~~math
   P_h^{-1}\ge\binom{m-2h}j\frac{a_h}{a_{h+j}}
       \ge\binom{m-2h}j\left(\frac{h^2}{B_i}\right)^j .
~~~

Taking logarithms gives at least $j(1+\ln(e^2 h^2/(mj))-o(1))$, proving (9).

On the **selected lift sequence** we can go further. For $h\asymp T$ we have the complementary inequality to (4),

~~~math
      -\ln P_h\ge u_h-\frac{u_h^2}{4m}-\frac{h u_h}{m}-O(mH^5),
             \qquad u_h\gg\frac{T}{\ln^{2/3}(m/q)} .                \tag{10}
~~~

For the size estimate take $l=\lfloor c T/\ln^{2/3}(m/q)\rfloor$ with a sufficiently small absolute $c$. The [small length estimate (2) at the lifting unit](an-exponential-bound-for-disjoint-lists-at-every-prime.md#where-the-exponential-bound-would-break-down) at $\epsilon=1/2$ gives $\Pr(L_l\le l/2)\le e^{-l}$, where $L_l$ counts distinct common indices. Thus $u_l\ge \mathbb E L_l\gg l$. By (6) at full width, the leading term of $\ln u_i$ is nondecreasing, and its error is $O(\sqrt{d\ln(4m)/l})$ throughout $l\le i\le q$ by the same smooth rate formula. This gives $u_h\gg l$.

Now take $j=\lfloor u_h\rfloor\le 2T$. Smooth variation gives $\ln(a_h/a_{h+j})\ge j\ln(u_h/m)-o(mH^5)$. Use the lower side of (3) and (5). Replacing $j/m$ by $u_h/m$ in $\ln G_h$ costs $O(1)$, and $j\ln(u_h/j)=O(1)$. Expansion as in (4) gives (10).

In particular the log cost at the tested length is at least a constant times $T/\ln^{2/3}(m/q)$ on that sequence. Under the [subcritical quadratic law](one-overlap-mean-and-the-subcritical-gaussian-law.md#statement-at-a-prime) it is asymptotic to $T$. Even that leading asymptotic allows the correction in (2). The missing inequality (1) asks for a strict separation at the next order.
