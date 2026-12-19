# A fixed Abel value for the first bit at the original multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $`\mathrm{ord}_p(x)\ge n`$. Read the same fair binary word $`F(X)=\sum_{0\le i\lt n}B_iX^i`$ throughout, starting at position zero. Use nats and put

~~~math
 \begin{aligned}
   a&=n^{-1}\ln|\mathrm{supp}\,F(x)|,\qquad T_M=M(M+1)/2,
   \\ V_M&=(F(x),F(x^2),\ldots,F(x^M)),\qquad
   J_M=\mathsf I(B_0;V_M),
   \\ \Phi(z)&=\frac{(1-z)^3}a\sum_{M\ge1} J_M z^{M-1},\qquad
   D=1-\Phi(1/2).
 \end{aligned}
~~~

These are finite counting experiments. For a fiber of size $k$ containing $l$ words starting with one, its contribution to $J_M$ is $2^{-n}k(\ln2-h_2(l/k))$, where $h_2$ is binary entropy in nats. For $M\ge n$ the first $n$ evaluation points are distinct, hence $J_M=\ln2$ by interpolation. In particular $(1-z)^3$ clears the geometric tail. **Every test below uses the original multiplier, with no selection of a new power.**

## The remaining inequality

**Theorem.** Always $0<D\le1$ and $D\ge c\exp(-C/\sqrt a)$ for absolute positive constants. The following statements are equivalent.

**1.** The number of ordinary subset sums is at least $\exp(c_0 n)$ for some $c_0>0$ at every sufficiently large prime and every eligible multiplier.
**2.** For one $0<\gamma<1/3$ and one $K>0$, at infinitely many bit lengths $n$ every eligible pair of that length satisfies

~~~math
                   \boxed{\displaystyle D\ge\exp(-K/a^\gamma).}       \tag{1}
~~~

**3.** For some $L>0$ and $c_1>0$, at infinitely many bit lengths all the pairs satisfy $D\ge c_1a^L$.

More precisely, if 1 fails then **at every sufficiently large bit length** one can choose a pair, with $a\to0$ along the choices, such that for absolute $c_2>0$

~~~math
 \boxed{\displaystyle
      0\le 1-\frac{J_M}{aT_M}\le C e^{-c_2/a^{1/3}}
            \quad(1\le M\le a^{-1/3}),\qquad
      D\le C e^{-c_2/a^{1/3}} .}                                     \tag{2}
~~~

Thus the remaining issue for this test is the power of $1/a$ in the exponent. The unconditional lower estimate uses $1/2$. Any power strictly below $1/3$ in (1) would suffice. In fact $\gamma=1/3$ also suffices with any

~~~math
                   0\lt K\lt K_0,\qquad
                K_0=\tfrac32\big(\pi^2(\ln2)^2/\mathrm e\big)^{1/3}.
~~~

In particular a single equivalent target, with no free exponent, is

~~~math
            \boxed{\displaystyle
                   D\ge c_4\exp\left(-\frac{9}{5a^{1/3}}\right)}       \tag{*}
~~~

for some $c_4>0$ at every eligible pair at infinitely many bit lengths. Indeed $9/5<K_0$ and the prefactor is absorbed by the strict margin at small $a$. The forward implication follows from the unconditional bound once 1 is assumed. We do not prove this target.

## Positivity and the unconditional estimate

For any fixed list of powers and variable word length $j$, let $s_j$ be the joint output entropy. Then $s_j-s_{j-1}$ equals the information in the output about $B_0$, since conditioning on this bit leaves a translate of an invertible rescaling of the previous output. The increments are nonincreasing by data processing, since extending the word adds independent noise. Hence at length $n$

~~~math
     J_M\le s_n/n\le n^{-1}\sum_{q\le M}\ln|\mathrm{supp}\,F(x^q)|
           \le aT_M,\qquad J_M\le\ln2.                              \tag{3}
~~~

The last support inequality uses zero padding to width $qn$ and cutting into $q$ blocks. Since $\sum_{M\ge1}T_M z^{M-1}=(1-z)^{-3}$,

~~~math
            D=\frac18\sum_{M\ge1}2^{1-M}
                         (T_M-J_M/a) .
~~~

All terms are nonnegative. At $M=\lceil2/\sqrt a\rceil$ the parenthesis is at least $T_M/2$. This proves the unconditional bound, and 1 implies both 2 and 3.

### Two restrictions on a small deficit

The same series gives a finite converse to near equality. If $d_M=1-J_M/(aT_M)$, then

~~~math
                   d_M\le 2^{M+2}D/T_M .                             \tag{4}
~~~

We give two other lower bounds, valid at **every** sufficiently small $a$ without a near-minimum condition. Use the [unit on all masks](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) at $x$ of degree $d<n$, denoting it by $\alpha$. Then

~~~math
   D\gg\frac{d\ln(1/a)}{na},\qquad
   [\mathbb Q(\alpha):\mathbb Q(\alpha^q)]>1
                           \quad\Longrightarrow\quad D\gg q\,2^{-q}.  \tag{5}
~~~

For the first assertion let $s_j$ correspond to $M=1$. The first $d$ positions at $\alpha$ are independent over $\mathbb Q$. The mask comparison costs at most $\epsilon(a)=C\exp(-c\ln(1/a)/a)$ nats per bit in passing from the prime word back to the algebraic word. Thus $na\ge s_d\ge d(\ln2-\epsilon(a))$. Put $k=\lfloor 1/(4a)\rfloor$ so $kd\le n$. In the integer power basis each of the $k$ consecutive blocks of $d$ positions at $\alpha$ is a unimodular basis, since $\alpha$ is a unit. The collision estimate for these blocks gives

~~~math
                s_{kd}\ge (d/2)\ln k-O(d)-kd\epsilon(a).
~~~

Indeed the collision probability is the integral on the dual torus of the product of $\cos^2(\pi\langle v,t\rangle)$ over all the columns $v$. Apply Hölder with exponent $k$ to the $k$ blocks. For each block a unimodular substitution separates the integral into $d$ copies of $`\int_0^1\cos^{2k}(\pi t)\,dt=4^{-k}\binom{2k}k\ll 1/\sqrt k`$. Thus the native collision probability is at most $(C/\sqrt k)^d$ and its negative logarithm bounds Shannon entropy from below. The logarithmic loss follows by bounding the number of native values in each modular fiber. Since $s_n\ge s_{kd}+(n-kd)J_1$ and $J_1\le a$, we get $n(a-J_1)\gg d\ln(1/a)$. Use the first term in $D$.

For the second assertion put $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Use the $e_q\le q$ independent directions $1,\ldots,\alpha^{e_q-1}$ over the smaller field to add $e_q$ copies of the support at $\alpha^q$ directly. The positions used are below $qn$, so cutting into blocks gives

~~~math
         n^{-1}\ln|\mathrm{supp}\, F(x^q)|
                     \le q(a+\epsilon(a))/e_q .
~~~

If $e_q\ge2$, the term $M=q$ in (3) saves at least $qa/3$ against $aT_q$, using the original bound for the other coordinates. This proves (5).

## Why failure forces simultaneous near equality

Suppose 1 fails. The [ordinary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) and [removal of torsion quotients](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) give nontorsion units $\beta$ of arbitrarily small positive log measure $H$ with no quotient of distinct conjugates a root of unity. Fix one such $\beta$ of degree $d$ for the moment. Its powers all have degree $d$, and distinct positive powers have distinct minimal polynomials by their absolute heights.

For each fixed $M$ let $h=H T_M$. At the native list $\beta,\ldots,\beta^M$ the first-bit information at **every** positive width is at least

~~~math
                    h(1-Ce^{-c/h})\qquad(h\text{ small}).             \tag{6}
~~~

Indeed the [joint Gaussian argument](how-many-readings-of-one-binary-word-give-exponential-growth.md#the-leading-term-for-a-growing-list) applies with every index retained and $k$ nearest to $1/(2h)$. It uses the same degree at every further power and distinct minimal polynomials. More explicitly, splitting the word into classes modulo $k$ and applying Hölder gives a negative log peak per bit at least

~~~math
     \frac1k\ln\frac{D_\sigma}{D_{\sigma e^{-kh}}},
       \qquad \sigma=\sqrt{k}/2,\quad
       D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)} .
~~~

This is at least the right side of (6) with $c=\pi^2/(4\mathrm e)$. Indeed Poisson summation gives $D_z=\sqrt{2\pi}z(1+O(e^{-2\pi^2 z^2}))$ for large $z$. At the smaller parameter the exponent is $(\pi^2/2)k e^{-2kh}=c/h+O(1)$, and $kh$ stays bounded away from zero. Thus Shannon entropy divided by width has the same lower bound at all widths. The first-bit information is a decreasing sequence of increments, so each increment is at least the limit of the averages. This last passage is made in the algebraic model, where the width can increase indefinitely.

For every sufficiently large bit length take a [prime reduction of this fixed unit](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) of order at least $n$. For all $q\le 2H^{-2/5}$ the reduction preserves the entire partition at $\beta^q$. Indeed the log absolute norm of a nonzero binary difference there is at most

~~~math
                         d\ln n+n qH<\ln p .
~~~

Thus all joint partitions, including the labels of the first bit, agree up to this cutoff. The [embedding bound](when-the-abel-limit-commutes-with-growing-prime-size.md) at $\beta$ gives $a\le H+O_\beta(\ln n/n)$, by packing values in the embedding box of side lengths bounded by a constant times $n\max(1,|\beta_i|^n)$ in each real direction. The bound at $M=1$ gives $a\ge H(1-Ce^{-c/H})$.

Increase the threshold for $n$ depending on the fixed unit so the upper error in $a$ is at most $He^{-1/H}$. Now $a^{-1/3}\le 2H^{-1/3}$ and $h\ll H^{1/3}$ throughout the claimed range. Formula (6) and the upper bound on $a$ give the first assertion in (2). The tail of the series for $D$ from $M>a^{-1/3}$ is $O(\exp(-c'/a^{1/3}))$ by comparison with $\sum 2^{-M}M^2$. This proves the second assertion after reducing $c_2$.

For the constant at the endpoint, retain (6) up to $M\le H^{-2/5}$. Now $h\ll H^{1/5}$ is still small. Write $c=\pi^2/(4\mathrm e)$. The series for $D$ through this range is bounded by the sum of $O(e^{-1/H})$ and a constant times

~~~math
          \sum_{M\le H^{-2/5}} T_M\exp(-M\ln2-c/(HT_M)).
~~~

For every term,

~~~math
      M\ln2+\frac c{HT_M}
          \ge (M+1)\ln2+\frac{2c}{H(M+1)^2}-\ln2
          \ge K_0 H^{-1/3}-\ln2
~~~

by minimizing over positive real $M+1$. The remaining geometric tail is $O(e^{-c_3 H^{-2/5}})$ for some $c_3>0$. Absorbing polynomial factors and using $a/H\to1$ gives $D\le\exp(-(K_0-o(1))/a^{1/3})$.

Finally choose units with $H$ decreasing to zero. Give each a strictly increasing bit-length threshold above which all the estimates just proved hold, and use the latest available unit at each length. This proves (2) with the stated quantifiers and contradicts both 2 and 3.

For a fixed number of coordinates the same construction, with the same threshold on the error in $a$, gives a relative deficit $O(\exp(-c/(aT_M)))$. The issue in (1) is to force a loss from the common input bits that survives this accuracy.
