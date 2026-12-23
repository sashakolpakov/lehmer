# Longer trace intervals for Salem numbers

## The bounds after arbitrary cyclotomic corrections

Let $P$ be a Salem polynomial with root $\alpha>1$, so its other roots are $\alpha^{-1}$ and roots on the unit circle. Put $H=\ln M(P)=\ln\alpha$ and $L=\ln(1/H)$. Let $Q$ be any quotient of products of cyclotomic polynomials. There is no degree or multiplicity restriction on $Q$.

On the circle of turns with normalized Lebesgue measure, let $G$ denote either of the following centered functions associated to $P/Q$.

* Count arguments of zeros minus arguments of poles in $[0,x]$, with multiplicity, subtract $x$ times their total signed count and then subtract the mean.
* Take $`\ln|(P/Q)(e^{2\pi\mathrm i x})|-H`$.

Write $`\|G\|_{p,\infty}=\sup_{u>0}u|\{x:|G(x)|>u\}|^{1/p}`$.

**Theorem.** For sufficiently small $H$ the following bounds are uniform in $P$ and $Q$.

~~~math
 \begin{aligned}
           \|G\|_1 &\gg L,
 \\        \|G\|_{p,\infty}
               &\gg_p H^{1/p-1}\max\{ L^{1/p},L^{(3/2)(1-1/p)}\}
                                             &&(1\lt p\lt2),
 \\        \|G\|_2^2 &\gg L^{3/2}/H .
 \end{aligned}                                                     \tag{1}
~~~

At the exponent where the two bounds meet, the strong moment satisfies

~~~math
                    \int |G|^{5/3}\gg H^{-2/3} L\ln L .             \tag{2}
~~~

In particular for every cyclotomic product $C$, the polynomial $PC$ has sum of absolute coefficients at least $H^{-c}$ for some absolute $c>0$. Indeed take $Q=1/C$ in the logarithmic bound, use that the positive part of a mean-zero function has integral half its $L^1$ norm, and bound the maximum of $`|PC|`$ by that coefficient sum.

The proof goes beyond the [first large error in the trace lattice](separating-rational-functions-modulo-cyclotomic-factors.md#why-this-point-of-the-lattice-is-closest). The error can already be exponentially large. We use its fractional part after Möbius inversion and control the exponential sums uniformly under all linear twists. The upper bound needed to force a uniform gap remains open.

## A family of two-norm estimates

The main claim is that there is an absolute $\tau>0$ such that for every real $1\le T\le\tau\sqrt L$, every decomposition $G=B+C$ with $B\in L^1$ and $C\in L^2$ satisfies

~~~math
              \boxed{\displaystyle
              \frac{T^2}L\|B\|_1+\frac H{TL}\|C\|_2^2\gg1.}         \tag{3}
~~~

Take the decomposition by $`H|G|>T^3`$ and its complement. This gives

~~~math
             \int \min\{T^2 H|G|,(H|G|)^2/T\}\gg H L .             \tag{4}
~~~

For $`1<p<2`$ the left side is at most

~~~math
              \left(\frac2{2-p}+\frac1{p-1}\right)
                            (H\|G\|_{p,\infty})^p T^{5-3p}
~~~

by integrating the derivative of the minimum against the distribution function of $`H|G|`$, splitting at $T^3$. The two endpoint choices for $T$ give the weak bounds in (1). Taking $C=0$ at $T=1$, or $B=0$ at $T=\tau\sqrt L$, gives the other two bounds. For (2) integrate (4) against $dT/T$ and use

~~~math
      \int_0^\infty \min\{T^2 u,u^2/T\}\,\frac{dT}{T}
                                  =\tfrac32 u^{5/3}\qquad(u\ge0).
~~~

## Congruences of the trace errors

Set $e(x)=e^{2\pi\mathrm i x}$ and $`\widehat D(n)=\int D(x)e(-nx)\,dx`$. For the count and logarithm respectively use $\gamma=-2\pi\mathrm i$ and $\gamma=-2$, and put $`y_n(D)=\gamma\widehat D(-n)`$. In the same order set

~~~math
 R(x)=\frac{e^{Hx}+e^{-Hx}-2}{x}
       \quad\text{or}\quad
 R(x)=\frac{e^{Hx}-e^{-Hx}}x.
~~~

Here and below $e^t$ with a superscript denotes the real exponential. The [Fourier identities and integer Euler factorization](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences) give for every $n\ge1$

~~~math
             \sum_{a\mid n}\frac{\mu(a)}a
                         (y_{n/a}(G)+R(n/a))\in\mathbb Z .         \tag{5}
~~~

Indeed $`y_n(G)+R(n)`$ is the signed sum of the $`n`$th powers of the roots divided by $n$. The pair $\alpha,\alpha^{-1}$ accounts for the entire error $R(n)$, since all zeros and poles contributed by $Q$ are on the circle. The Euler exponents subtract for a quotient.

Set

~~~math
 N=\lfloor 6TL/H\rfloor,\qquad I=[N,2N)\cap\mathbb Z,\qquad
 A=\lfloor\delta L\rfloor,\qquad M=\mathop{\mathrm{lcm}}(1,\ldots,A).
~~~

Choose an absolute $\delta>0$ small enough that $M\le e^{L/8}$. Indeed the logarithm of the product of primes up to $A$ is $O(A)$, by bounding the product in $(m,2m]$ by $\binom{2m}m$ and taking dyadic intervals. The higher powers in $M$ add at most $\sqrt A\ln A$ to the logarithm.

The errors satisfy $`|R(x)|\le2H e^{Hx}`$ for $x>0$, by their integral representations below. Hence uniformly for $n\in I$ and the stated range of $T$,

~~~math
         \sum_{a\mid n,\ a>A}\frac{|R(n/a)|}{a}
                \le 2H e^{2HN/A}(1+\ln(2N))=o(1).                 \tag{6}
~~~

Here $2HN/A=O(\sqrt L)$, whereas $H=e^{-L}$. On a residue class $r$ modulo $M$ the remaining terms form the smooth phase

~~~math
         S_r(x)=\sum_{1\le a\le A,\ a\mid r}
                                     \frac{\mu(a)}a R(x/a).
~~~

## Uniform cancellation on each residue class

Write $`I_r=\{n\in I:n\equiv r\pmod M\}`$. For an absolute $`c_1>0`$, we claim

~~~math
      \sup_{\xi\in\mathbb R}
       \left|\frac1{|I_r|}\sum_{n\in I_r}e(S_r(n)+\xi n)\right|
                           \le \exp(-c_1 L/T^2).                    \tag{7}
~~~

We use the uniform Vinogradov estimate in [Tao, 254A Notes 5, Theorem 2(ii) and equation (3)](https://terrytao.wordpress.com/2015/02/07/254a-notes-5-bounding-exponential-sums-and-the-zeta-function/). For an interval of length at most $D$, a real smooth phase $g$ with

~~~math
          |g^{(j)}(v)|=e^{O(j^2)} V D^{-j}\quad(j\ge1),
                    \qquad 2\le D\le V\le D^k
~~~

has exponential sum over its integers bounded by $C D^{1-c/k^2}$, with $c,C>0$ independent of the positive integer $k$ for the fixed absolute derivative constants used here. The two-sided derivative control at orders growing with $L$ is important.

Use $n=r+Mv$, take $D=1/(HM)$, and partition the real $v$ interval into pieces of length $D$ and a possible shorter last piece. Up to a constant phase, the twist is $\beta v$ for $`|\beta|\le1/2`$ on integers $v$. On a piece with left endpoint corresponding to $`x_0=r+Mv_0`$ take $`V=e^{Hx_0}/x_0`$.

Here are the derivative bounds. Write $w=Hx$ and

~~~math
            R(x)=H\int_0^1(e^{wu}+\sigma e^{-wu})\,du,
                     \qquad \sigma\in\{-1,1\}.
~~~

For every integer $j\ge1$ and large $w$,

~~~math
          \int_0^1 u^j e^{wu}\,du\asymp\frac{e^w}{w+j}.
~~~

The upper bound follows from $u^j\le e^{-j(1-u)}$ and the lower bound by integrating on the final interval of length $1/(w+j)$. The integral with $e^{-wu}$ in place of $e^{wu}$ is at most $1/(1+j)$, smaller than the main term by a factor $O((1+w)e^{-w})$. It follows that the $`j`$th derivative of the $a=1$ term in $v$ is positive and comparable to $H D^{-j} e^w/(w+j)$. All terms with $a\ge2$ together in absolute value after differentiation are at most

~~~math
          \frac{2H D^{-j} e^{w/2}}{1+j}
                              \sum_{a\ge2} a^{-1-j}.
~~~

The ratio to the first term is $O((1+w)e^{-w/2})$ uniformly in $j$. On the piece $`0\le w-Hx_0\le1`$, so the magnitude of the $`j`$th derivative of $`S_r(r+Mv)`$ lies between absolute multiples of $V D^{-j}/(1+j)$ and $V D^{-j}$. The twist cannot change these bounds beyond absolute constants since $V/D$ tends to infinity uniformly.

Indeed $e^{7L/8}\le D\le e^L$, and $4L\le\ln V\le12TL$ for sufficiently large $L$. We may take $k=\lceil 15 T\rceil$. The quoted theorem therefore bounds the sum on each piece by $C D\exp(-c' L/T^2)$. There are $`O(|I_r|/D)`$ pieces since $N/M\asymp TLD$. By choosing $\tau$ sufficiently small, the absolute prefactor is absorbed into the exponential, giving (7). Endpoints can be treated with half-open intervals by a limiting choice of the right endpoint.

## Exponentiating the low-divisor terms

For a decomposition in (3) define

~~~math
             Z_r(n)=\sum_{1\le a\le A,\ a\mid r}
                                \frac{\mu(a)}a y_{n/a}(B)
                               \qquad (n\in I_r).
~~~

Assume $B,C$ are real, by taking real parts if necessary. We will also use a real-valued version of $`Z_r`$ by taking its real part, since $`y_n(G)`$ is real. From (5) and (6),

~~~math
      \left\|S_r(n)+\Re Z_r(n)\right\|_{\mathbb R/\mathbb Z}
      \le o(1)+
        \sum_{a\mid n,\ a>A}\frac{|y_{n/a}(B)|}a
         +\sum_{a\mid n}\frac{|y_{n/a}(C)|}a.                      \tag{8}
~~~

The mean over $n\in I$ of the first sum is $`O(\|B\|_1/A)`$ by counting at most $2N/a$ multiples for each $a$. The mean of the second is $`O(\|C\|_2/\sqrt N)`$. In fact for every fixed $a$ the sum of $`|y_{n/a}(C)|`$ over eligible $n$ is at most $`|\gamma|\sqrt{2N/a}\|C\|_2`$ by Cauchy–Schwarz and Bessel's inequality, and $`\sum a^{-3/2}<\infty`$.

Suppose the left side of (3) is smaller than a sufficiently small absolute $\eta>0$. The overall mean of the right side of (8) is then $O(\eta+\sqrt\eta)+o(1)$. Also the mean over residues of

~~~math
                       W_r=\sum_{1\le a\le A,\ a\mid r}1/a
~~~

is $`\sum_{a\le A}a^{-2}\le2`$, since every $a\le A$ divides $M$. The sizes $`|I_r|`$ are uniformly $(1+o(1))N/M$. By Markov's inequality we can choose $r$ with $`W_r\le 8`$ and with the mean of the right side of (8) on $`I_r`$ at most $1/(8\pi)$. Consequently

~~~math
          \left|\frac1{|I_r|}\sum_{n\in I_r}
                      e(S_r(n)) e(\Re Z_r(n))\right|\ge 3/4.       \tag{9}
~~~

For this same $r$ the second exponential is a superposition of linear twists with bounded total absolute weight. Indeed $`y_{n/a}(B)=\gamma\int_0^1 B(x)e(nx/a)\,dx`$. Push the measure $`\gamma B(x)\,dx`$ forward under $x\mapsto x/a$ using representatives in $[0,1)$, and sum with the weights of $`Z_r`$. Taking the real part amounts to averaging the resulting measure with its conjugate reflected through zero. Thus $`\Re Z_r(n)=\int e(n\xi)\,d\nu(\xi)`$ on the class, with $`\|\nu\|_{\rm TV}\le8|\gamma|\|B\|_1`$. The convolution series

~~~math
                  \sum_{j\ge0}\frac{(2\pi\mathrm i)^j}{j!}
                                              \nu^{*j}
~~~

starts with the point mass at zero and has total variation at most $`\exp(C\|B\|_1)`$. Its integral against $e(n\xi)$ is exactly $`e(\Re Z_r(n))`$. By (7) the left side of (9) is at most

~~~math
                 \exp(C\|B\|_1-c_1L/T^2)
                   \le \exp(-(c_1-C\eta)L/T^2).
~~~

Choose $\eta$ small and decrease $\tau$ if necessary so this is less than $3/4$ throughout the stated range. This contradiction proves (3) and hence the theorem.

## Comparing two Salem numbers at arbitrary separation

Let $`P_1,P_2`$ be Salem polynomials of distinct numbers $e^H>e^h>1$, and use either centered function for $`P_1/(P_2 Q)`$, subtracting $H-h$ for the logarithm. Then for sufficiently small $H$,

~~~math
                        \boxed{\|G\|_2^2\gg L^{3/2}/H.}             \tag{10}
~~~

There is no dependence on how small $H-h$ is. In fact all the bounds in (1) and (2) for $p>1$ persist without a separation assumption, as shown below. The $L^1$ bound holds as well if $H-h\ge H\exp(-\exp(1/H))$.

To prove this put $\Delta=H-h$, $E=\ln(H/\Delta)$, and $`N_0=\lceil E/H\rceil`$. Replace $I$ by $`[N_0+N,N_0+2N)\cap\mathbb Z`$ with the same $N,A,M$ as above. The error in (5) is now

~~~math
                 R(x)=\int_h^H(e^{xt}+\sigma e^{-xt})\,dt ,
~~~

with the corresponding sign. Thus the left side of (6) is at most

~~~math
         2\Delta\exp((E+1+12TL)/A)(1+\ln(N_0+2N))=o(1)
~~~

uniformly in $E\ge0$, since $\Delta=H e^{-E}$ and $`\ln(N_0+2N)\ll L+\ln(1+E)`$.

For (7) keep the same $D$ and take the new scale

~~~math
                  V=\frac{\Delta e^{Hx_0}}{1+\Delta x_0}.
~~~

Indeed for $w=Hx$ and $j\ge1$ the main integral in the derivative, before multiplication by $M^j$, is

~~~math
       \int_h^H t^j e^{xt}\,dt\asymp
                  H^j e^w\frac{\Delta}{1+(w+j)\Delta/H}.
~~~

The upper bound uses $t^j\le H^j e^{-j(1-t/H)}$, and for the lower bound take a final interval of length $\min(\Delta,H/(w+j))$. For the negative exponential, and also for each $a\ge2$ after rescaling $x$ to $x/a$, the integral without derivative chain factors is at most

~~~math
           e^{w/2}\int_h^H t^j\,dt
                      \ll e^{w/2} H^j\frac{\Delta}{1+j\Delta/H}.
~~~

Summing with the factors $a^{-1-j}$ again gives a relative error $O((1+w)e^{-w/2})$. Thus the derivative bounds between multiples of $V D^{-j}/(1+j)$ and $V D^{-j}$ persist. Also $`Hx_0=E+u`$ with $6TL-H\le u\le12TL+H$, and

~~~math
                V=\frac{H e^u}{1+e^{-E}(E+u)} .
~~~

Thus $4L\le\ln V\le12TL$ for large $L$, so (7) follows unchanged.

If $E\le\exp(1/H)$, the mean of the first sum in (8) is $`O(\|B\|_1/A)`$. Indeed at most $N/a+1$ multiples occur for each $a$ and $`\ln(N_0+2N)/N\ll1/L`$. Taking $B=G$, $C=0$ and $T=1$ in the argument of (8)–(9) proves the stated $L^1$ bound.

For arbitrary $E$ we only need $B=0$ and $T=\tau\sqrt L$. We give a bound for the second average in (8) uniform under translation of $I$. Write $`X=N_0+N`$ and $`b_r=\sum_{a:\,ar\in I}1/a`$ for $r\ge1$. We have $`b_r\le(N+r)/X`$, and

~~~math
    \sum_r b_r\ll N+\ln(2X),\qquad
    \sum_r (r/X)b_r\le 2\sum_{a\le 2X}a^{-2}(N/a+1)\ll N
~~~

by counting multiples. Since $X\ge N$, this gives $`\sum_r b_r^2\ll N`$. The second average is bounded by $`N^{-1}\sum_r b_r |y_r(G)|\ll\|G\|_2/\sqrt N`$. If $`\|G\|_2`$ were less than a sufficiently small absolute multiple of $\sqrt N$, (8) would again imply (9) with $`Z_r=0`$, contradicting (7). This proves (10).

## The other exponents for arbitrarily close pairs

Fix $`1<s<2`$. For any translate just considered, we claim the variant of (3)

~~~math
       \frac{T^2}{L}\|B\|_1+\frac H{TL}\|C\|_2^2+
                 \frac{\|B\|_s^s}{A N^{s-1}}\gg_s1.                \tag{11}
~~~

The only remaining term in (8) to bound is the mean of the first sum. Put $`c_r=\sum_{a>A:\,ar\in I}1/a`$ for $r\ge1$. Then $`\sum_r c_r^s\ll_s N/A`$. Indeed for $r\le N$, we have $`c_r\le2N/X`$ and support only on $r\le 2X/A$, so this range costs $`O_s(N^s X^{1-s}/A)`$. For $r>N$ at most one multiple lies in the interval and the cost is at most

~~~math
             \sum_{a>A} a^{-s}(N/a+1)\ll_s N A^{-s}+A^{1-s}
                                      \ll_s N/A .
~~~

By Hölder and Hausdorff–Young the required mean is at most

~~~math
             N^{-1}\sum_r c_r |y_r(B)|
                      \ll_s \left(\frac{\|B\|_s^s}{A N^{s-1}}\right)^{1/s}.
~~~

Together with the bound for the second mean this gives (11) by the same contradiction using (9).

Split at $`H|G|=T^3`$ as before and multiply (11) by $HL$. Writing $`u=H|G|`$, this yields

~~~math
           HL\ll_s \int\min\{T^2 u,u^2/T\}
                      +\frac1{L^{s-1}T^{s-1}}\int_{u>T^3}u^s .
~~~

For the weak norm at $`1<p<2`$, take $`1<s<p`$. The second term is
$`O_{p,s}((H\|G\|_{p,\infty})^p L^{1-s}T^{1+2s-3p})`$ by layer integration. Its power of $T$ is at most $5-3p$, so the proof of (1) applies. For (2) take $`s<5/3`$ and integrate against $dT/T$ as before. The extra term integrates to at most $`O_s(\int u^{5/3})`$ since $u>T^3\ge1$ there. This completes the stated estimates for the pair.
