# Two consecutive powers in a prime cycle

Let $t$ tend to infinity through integers and set $m=t^{12}$, $n=m^5$. Take any $n$-bit prime $p$, any $`x\in\mathbb F_p^\times`$ of order at least $n$, and **any** set $`C\subset\mathbb F_p`$ of size $2^{m-1}\le k\le 2^m$. Write $x^i C$ for a scalar dilate and set

~~~math
   g_i=\ln\frac{|C-x^i C|}{k},\qquad
          G_t=\min_{p,x,C}\max(g_t,g_{t+1}).
~~~

There is no assumption on doubling, symmetry, or the number of orbits in $C$. An individual power can behave like a small integer multiplier. For instance, any odd prime at which $X^t-2$ has a root $x$ satisfies $`\mathop{\mathrm{ord}}_p(x)\ge\mathop{\mathrm{ord}}_p(2)\ge\log_2(p+1)`$, and an interval $C$ has $`|C-2C|<3k`$.

## The finite test and its sharp comparison

For a nontorsion algebraic unit $\alpha$ of degree $d$, with conjugates $`\alpha_\nu`$, define

~~~math
  P_i(\alpha)=\sum_{\nu=1}^d\ln(1+|\alpha_\nu|^i),\qquad
             H(\alpha)=\sum_{\nu=1}^d\ln^+|\alpha_\nu|.
~~~

We prove the following estimate with **absolute additive error tending to zero**,

~~~math
      \boxed{\displaystyle
        G_t=\min_\alpha P_{t+1}(\alpha)+O(1/t).}                       \tag{1}
~~~

The minimum on the right is over all such units. In particular

~~~math
 \boxed{\begin{aligned}
       \lim_{t\to\infty} G_t/t &= \inf_\alpha H(\alpha),
       \\ G_t&\ge(9/4-o(1))t\left(\frac{\ln\ln t}{\ln t}\right)^3 .
 \end{aligned}}                                                       \tag{2}
~~~

Thus ordinary exponential growth of binary subset sums of powers at all sufficiently large primes, for multiplier order at least the bit length, is equivalent to an absolute $c>0$ such that

~~~math
      \boxed{\displaystyle
             \max\{|C-x^t C|,|C-x^{t+1}C|\}\ge e^{ct}|C|}             \tag{3}
~~~

for the finite inputs above at all sufficiently large $t$. The same holds if we restrict the inputs to

~~~math
               2^{-t^2}\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2.
~~~

The uniform constant in (3) remains open. One can also require order strictly above $\sqrt p$ and at most $(p-1)/2$ in (2) and (3). We give the distinction for (1) in the prime construction below.

The main lower bound is pointwise. If $`\max(g_t,g_{t+1})\le 3t/5`$, some monic irreducible integer polynomial $F$ of a nontorsion algebraic unit $\alpha$ vanishes at $x$ modulo $p$. For this **same** $\alpha$ we have

~~~math
         \boxed{\displaystyle
           g_i\ge P_i(\alpha)-O(1/t)
                      \qquad(0\le i\le t^2).}                        \tag{4}
~~~

The same lower bound holds with plus in place of minus on the left, under the original two difference hypotheses. In particular $`d\le(g_0+O(1/t))/\ln2`$. Even when the power $\alpha^i$ lies in a smaller field, the product in (4) counts all $d$ embeddings of $\mathbb Q(\alpha)$.

The shape of the product is familiar from [Conlon and Lim's theorem on algebraic dilates](https://arxiv.org/pdf/2508.18586#page=3). Here the two small finite counts force the field, and the error is uniform as the field and powers vary. The large exponents in the choice of $m,n$ leave room for a local argument in the prime cycle.

## Making a binary block from the two counts

Assume the two difference hypotheses of (4). For nonempty sets the Ruzsa triangle inequality
$`|U-V|\le |U-W|\,|W-V|/|W|`$ follows by fixing one representation of each difference and using all $w\in W$ as intermediate points. Consequently

~~~math
         g_0\le2g_t,\quad g_1\le g_t+g_{t+1},\quad
         |U+x^t C|\le e^{g_t}|U+C|.                                  \tag{5}
~~~

In the second comparison use the two dilates $x^t C,x^{t+1} C$ with intermediate set $C$. Also $`|C+C|/k\le e^{2g_0}`$ by the sumset inequality of Plünnecke, or by taking a subset of $C$ of minimum expansion on adding $-C$ and adding it twice.

Use [Raghavan's Theorem 1.4](https://arxiv.org/pdf/2512.11217v2#page=2) with $r=t\ln t$. We have $C\subset X+B$ where $`|X|\le e^{O(r)}`$, $B=\psi(Q\cap\mathbb Z^a)$ is the additive image of the lattice points of a symmetric convex body, $a=O(r)$ and $`|B|\le k e^{O(r)}`$. The subgroup is trivial by size. As in the [packing bound (3)](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-common-sequence-of-translates), $\psi(hQ\cap\mathbb Z^a)$ has size at most $`(2h+1)^a|B|`$ for real $h\ge1$.

Put $L=t^9$. There are shifts $`a_i`$ with $`a_0=0`$ such that at least $`k e^{-L g_1}`$ starting points $u$ obey

~~~math
                       x^i u+a_i\in C\quad (0\le i\lt L).
~~~

Indeed if the current states form $Y\subseteq C$, the sum over all shifts $b$ of $`|(xY+b)\cap C|`$ is $`k|Y|`$ and at most $`|C-x C|`$ shifts contribute. Keep the best one and update $`a_{i+1}=xa_i+b`$. Distinct starting points give distinct current states.

Record at every time the label of a covering translate from $X+B$ containing the state. The log of the number of label sequences is $O(rL)=o(m)$, whereas the log of the number of starts is $m\ln2-o(m)$. Two starts agree in all labels, giving a nonzero difference $z$ with

~~~math
                         x^i z\in B-B\qquad(0\le i\lt L).               \tag{6}
~~~

For $`A_j(x)=\sum_{i<j}\{0,x^i\}`$, the set $`V=z A_L(x)`$ is in $L(B-B)$, where $L$ denotes repeated addition. Thus $`|C-C+V|\le k\exp(O(r\ln L))`$ by packing. The triangle inequality and (5) give, for every nonempty $U$,

~~~math
 \begin{aligned}
     |U+V+x^L C|
        &\le e^{(L/t)g_t}|U+V+C|
        \\ &\le e^{(L/t)g_t+O(r\ln L)}|U+C| .
 \end{aligned}                                                        \tag{7}
~~~

The first step uses $t\mid L$ and applies (5) successively after rescaling. For the second step compare $U$ and $-V-C$ through $-C$. Iterate (7) after scaling by successive powers of $x^L$, starting with $`U=\{0\}`$. At $N=t^{15}$, a multiple of $L$, this proves

~~~math
       \frac{\ln|A_N(x)|}{N}
          \le \frac{g_t}{t}+O\left(\frac{r\ln L}{L}+\frac mN\right)
          \le 3/5+o(1)<\ln2 .                                       \tag{8}
~~~

In fact the iteration bounds $`|zA_N(x)+x^N C|`$. The digit block in this argument was recovered from two ordinary mixed difference sets.

## Recovering the field and a large box of translations

We give the size details for the [short relation argument](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-polynomial-of-small-degree-and-controlled-measure), since the ranges are different. Take $U=\lfloor e^{m/r}\rfloor$. By (6) and packing, for every $l\le L$,

~~~math
           \left|\sum_{i\lt l}\{0,\ldots,U\}x^i\right|
                \le |LU(B-B)|\le e^{O(m)} .
~~~

For $L/2\le l\le L$ let $`W_l`$ be the rational span of integral relations of length $l$ at $x$ with digits of modulus at most $U$. Take the lattice of all integral modular relations in that span. The indicated argument gives codimension $O(r)$ and log covolume $O(m)$. Indeed independent coordinate positions modulo $`W_l`$ support distinct digit readings. A largest fiber gives at least $(U+1)^l e^{-O(m)}$ lattice points after subtraction. The lattice has covering radius at most $l^{3/2}U$ by the short independent rows, so the Voronoi volume estimate gives the log covolume bound since $L\ln L=O(m)$. Its index in the full integral lattice of the span is one or $p$, hence one since $m=o(n)$.

As $r=o(L)$ two consecutive codimensions agree by the shift inclusion. At such an index the span has a basis of consecutive shifts of one primitive polynomial $G$, and $G(x)=0$ by saturation. Its degree is $O(r)$. Orthogonalizing the shifts and using Jensen and Parseval gives $\ln M(G)=O(m/L)$, as in the cited argument. Choose a primitive irreducible factor $F$ vanishing modulo $p$ at $x$ with positive leading coefficient. Write $d=\deg F=O(r)$ and $H=\ln M(F)=O(t^3)$. It cannot be cyclotomic since the possible index would be at most $`2d^2<n`$, and $x\ne0$.

By (8) there is a nonzero ternary relation $f(x)=0$ of degree below $N$. Its resultant with $F$ is divisible by $p$ and has absolute value at most $`N^d e^{NH}<p`$. Therefore $F\mid f$. After removing initial zeros from $f$, both end coefficients have absolute value one. It follows that $F$ is monic with unit constant term and $H\le \ln M(f)\le\tfrac12\ln N$.

Choose a root $\alpha$ of $F$. Now repeat the label choice for the first $d$ states of the same family of paths. Within each translate, also record a part of a chosen lattice preimage in $Q$. Split $Q$ into at most $(4dM+1)^a$ parts with pair differences in $Q/(dM)$, where $M=e^{t^8}$, by packing translates of $Q/(4dM)$ and covering with translates of $Q/(2dM)$. The refined labels have total log count $O(dr\ln(2dM))=o(m)$. For a nonzero difference $y$ of two starts agreeing in these labels put

~~~math
                 \phi(u)=y\sum_{j=0}^{d-1}u_j x^j .
~~~

Every element of $\phi([-M,M]^d\cap\mathbb Z^d)$ lies in $B$ by convexity. Hence adding this box to $C$ costs a factor $e^{O(r)}\le e^{t^2}$. No nonzero integer vector of sup norm at most $e^{m^4}$ is in the kernel, since a nonzero polynomial of degree below $d$ with those coefficients has nonzero resultant with $F$ of absolute value at most $`(d e^{m^4})^d e^{dH}<p`$.

In the power basis of $\alpha$ let $T$ be multiplication by $\pm\alpha^i$, $0\le i\le t^2$. Its matrix is integral and diagonalizable with the corresponding conjugate eigenvalues. The log of its sup operator norm is $O((i+d)H+d\ln(2i+2d))\le t^3$ eventually by [the power reduction estimate](many-starts-for-one-word-and-a-single-translate-intersection.md#reducing-the-cost-of-all-the-digits-to-a-few-marked-times) through index $i+d$. We have $\phi(Tu)=\pm x^i\phi(u)$. The [local volume inequality (2)](a-local-volume-bound-for-dilates-in-a-prime-cycle.md#a-local-hypothesis) proves (4).

## A prime and a box for the upper bound

For real $s\ge0$ use the same definition of $`P_s`$. The function $`s\mapsto P_s(\alpha)`$ is convex, with derivative zero at zero by the unit norm. Therefore it is nondecreasing, and

~~~math
           \max(d\ln2,sH(\alpha))\le P_s(\alpha)
                            \le d\ln2+sH(\alpha).                    \tag{9}
~~~

The golden ratio gives $`P_{t+1}<t/2`$ for all large $t$. Thus the minimum at $t+1$ exists by finiteness at bounded degree and measure, and any minimizing unit has $d\le t$, $H(\alpha)\le 1/2$. The lower bound in (1) follows from (4) for inputs with $`\max(g_t,g_{t+1})\le3t/5`$, and is immediate otherwise.

Here are uniform details for the reverse inequality, allowing any $d\le t$ and $H(\alpha)\le1/2$. Put $X=2^n$ and $E=\mathbb Q(\sqrt\alpha)$. Its degree $D$ is at most $2t$, and $`\ln|\Delta_E|\le D\ln D+2(D-1)H(\alpha)`$ by the power basis of $\sqrt\alpha$. We use [Thorner and Zaman, Theorem 1.1 and the Stark bound (1.4)](https://arxiv.org/pdf/1803.02823#page=2) for the identity extension of $E$. The same estimates are used in the [degree-one prime argument](controlling-the-abel-derivative-ratios-by-two-nearby-degrees.md#degree-one-prime-ideals-and-orders), but we keep the possible exceptional term.

For $u=X/2,X$ the prime ideal count has main term $`\mathop{\mathrm{Li}}(u)`$ or $`\mathop{\mathrm{Li}}(u)-\mathop{\mathrm{Li}}(u^\beta)`$ for an exceptional real zero $\beta$, with relative error $O(\exp(-t^4))$ by $n=t^{60}$. Indeed the size threshold has logarithm $O(t\ln t)$, and the two decay exponents are bounded below by absolute constants times $n/(t\ln t)$ and $\sqrt{n/t}$. In the exceptional case the derivative of the main term is $(1-u^{\beta-1})/\ln u$, and Stark gives

~~~math
             (1-\beta)^{-1}
               \ll D^D\ln|\Delta_E|+|\Delta_E|^{1/D}
                     \le e^{O(t\ln t)} .
~~~

Consequently the difference of the two counts is at least $X e^{-O(t\ln t)}/\ln X$. The endpoint errors are negligible even at that lower bound, and the number of prime ideals of higher residue degree is at most $D\sqrt X$.

For $R=2^{-t^2}\sqrt X$, the log norm of the product of $\alpha^j-1$ for $1\le j\le R$ is at most

~~~math
          \sum_{1\le j\le R}(D\ln2+2jH(\alpha))
                 \ll t R+ R^2=o(X e^{-A t\ln t})
~~~

for every fixed $A>0$. Each degree-one prime ideal in the interval where the order is at most $R$ divides this product and costs at least $\ln(X/2)$. There remains a degree-one ideal with the desired large order. The reduction $x$ is a nonzero square, so its order is at most $(p-1)/2$.

In the embedded order $\mathbb Z[\alpha]$ take the product of real intervals and complex disks of a common radius $S$ with volume $(3/4)2^m$ times the covolume of the order. The centered power basis cell has radii at most $d e^{dH(\alpha)}$, and the covolume lies between $2^{-d/2}$ and $d^{d/2} e^{dH(\alpha)}$. Hence $S\ge e^{m/(2t)}$ eventually. The lattice count in the product is $(3/4)2^m(1+O(e^{-t^2}))$ by surrounding lattice points with cells. Reduction to the selected prime is injective there since a difference has absolute norm at most $`(2S)^d<p`$. Let $C$ be the image.

The mixed differences at exponent $i$ lie in the image of the lattice points of the product of radii $`S(1+|\alpha_\nu|^i)`$, using just one disk per complex pair. The same cell bound applies to these larger radii. Hence $`g_i\le P_i(\alpha)+O(e^{-t^2})`$. Together with (9) this proves (1).

For the first line of (2), divide (1) by $t$ and use (9), taking a fixed unit before the limit superior. The second line follows by applying the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) to the minimizing degree $d\le t$, using eventual monotonicity of $\ln\ln t/\ln t$ and finiteness at bounded degree. The [equivalence with ordinary binary growth](many-starts-for-one-word-and-a-single-translate-intersection.md#consequence-for-the-uniform-bound) gives (3) as an equivalent test.

For the stricter interval $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$, the same lower bounds hold by restriction. For each **fixed** unit with $`H(\alpha)<1/2`$, the prime ideal asymptotic in this fixed field gives $(1/2+o(1))X/\ln X$ degree-one ideals in the interval. Discarding all orders up to $\sqrt X$ now costs at most $(H(\alpha)+o(1))X/\ln X$ by the same norm sum. The box construction therefore still proves the limit in (2), since the golden ratio already has log measure below $1/2$. This fixed-field argument suffices for (3). It does not give the additive error in (1) on this stricter interval.

The same prime argument verifies the one-power obstruction in the introduction. For either $j=t$ or $j=t+1$ use $\mathbb Q(2^{1/j})$ in place of $E$. Its degree is $j$ by Eisenstein and its log discriminant is $O(t\ln t)$ from the polynomial $X^j-2$. The degree-one ideal count supplies an $n$-bit prime with $x^j=2$ and then the order is at least $n$. For an interval of length $k$ the corresponding $`g_j`$ is at most $\ln 3$. This uses a separate input for each individual power.

## A single dilation tested against all addends

There is a second consequence involving only multiplication by $x$ itself. Keep the bit lengths, the size interval and the original order range. For $2\le D\le\lfloor t/10\rfloor$ impose $`|C-C|\le(2^D+1/2)k`$. Define

~~~math
       \Lambda(C)=\max_{\varnothing\ne W\subseteq\mathbb F_p}
                        \frac{|W+xC|}{|W+C|}.
~~~

With $`H_D`$ the least log measure of a nontorsion algebraic unit of degree at most $D$ we have

~~~math
         \boxed{\displaystyle
          \min_{p,x,C}\ln\Lambda(C)=H_D+O(D/t^2).}                    \tag{10}
~~~

Indeed the inequality defining $\Lambda$ iterates, and taking $W=-C$ gives $`g_i\le g_0+i\ln\Lambda`$. If $\ln\Lambda>1/2$ the lower bound follows from the golden ratio. Otherwise $`g_0\le D\ln2+O(1)`$ and both exponents $t,t+1$ meet the hypotheses of (4). Its case $i=0$ forces $d\le D$ since $(1-O(1/t))2^{D+1}>2^D+1/2$. Using $i=t^2$ and (9) gives $`\ln\Lambda\ge H_D-(g_0+O(1/t))/t^2`$.

For the reverse bound use the box just constructed at the minimizing unit of degree $d\le D$. Taking $i=0$ shows the difference constraint holds. The [union of balls argument](the-cost-of-expansion-against-every-additive-test-set.md#the-lattice-box-against-arbitrary-translates) applies here with each radius $S$ enlarged by the factor $`\max(1,|\alpha_\nu|)`$ and with no added digits. Specifically, for any finite lattice addend the cells of the numerator are enclosed using radii $`S\max(1,|\alpha_\nu|)+d e^{dH_D}`$ and those of the denominator cover the union with radii $`S-d e^{dH_D}`$. In each coordinate nearest-center contraction bounds the union volume ratio by the radius ratio to the real dimension of that coordinate. Multiplying gives at most $`\exp(H_D)(1+O(e^{-t^2}))`$. Taking preimages of an arbitrary residue addend in larger and larger lattice cubes gives the same bound after reduction by the density argument at the link. This proves (10).

In particular **one fixed factor** $1+\epsilon$ of expansion for some $W$ for each input at $D=\lfloor t/10\rfloor$ would prove uniform growth. The same is true with any prescribed integer $D=D(t)$ tending to infinity within this range.

## Restricting the test sets to one orbit

For (10) it is enough to keep just the $t^2$ test sets $W=-x^{-i}C$, $`0\le i<t^2`$. Indeed their log ratios are exactly $`g_{i+1}-g_i`$. If their maximum $J$ is at most $1/2$, then $`g_i\le g_0+iJ`$ through $t^2$ by telescoping. This was the only use of $\Lambda$ in the lower bound. For the upper bound use the same box. Consequently

~~~math
        \boxed{\displaystyle
       \min_{p,x,C}\max_{0\le i\lt t^2}
          \ln\frac{|C-x^{i+1} C|}{|C-x^i C|}
                             =H_D+O(D/t^2),}                          \tag{11}
~~~

with only the same difference constraint at $i=0$. This gives a direct way to approximate a degree minimum by a **single step somewhere along the orbit**. The size of the step required for a uniform gap remains open.

One can instead restrict the size of $C-xC$ and look only at the other end of the orbit. Keep $2\le D\le\lfloor t/10\rfloor$ and replace the difference constraint in (10) by $`|C-xC|\le(5/3)2^D k`$. Then

~~~math
          \boxed{\displaystyle
             \min_{p,x,C} g_{t^2}
               =\min_{\deg\alpha\le D} P_{t^2}(\alpha)+O(1/t).}       \tag{12}
~~~

Indeed if $`g_{t^2}\le 3t^2/5`$ the proof of (4) works with $t^2$ in place of the block length $t$ in (5), (7) and (8). Here $t^2$ divides $L$, and $`g_1=O(t)`$ and $`g_0\le 2g_1`$ supply all the needed short-step bounds. Thus $`g_1\ge d\ln2-O(1/t)`$, forcing $d\le D$. This gives the lower bound by (4), while larger $`g_{t^2}`$ already exceed the golden ratio comparison. Conversely the minimizing unit on the right has $H(\alpha)\le\ln((1+\sqrt5)/2)+O(t^{-2})$ by using the golden ratio again. The box at this unit has $`g_1\le D\ln2+H(\alpha)+o(1)<D\ln2+\ln(5/3)`$ by (9). This proves (12).
