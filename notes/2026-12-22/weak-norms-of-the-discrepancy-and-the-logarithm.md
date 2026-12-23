# Weak norms of the discrepancy and the logarithm

## The lower bounds

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit with conjugates $`z_i`$, degree $d$ and arguments $`\theta_i`$ in turns. Write $H=\ln M(P)$, $e(x)=\exp(2\pi\mathrm i x)$ and take normalized Lebesgue measure on the circle. In the theorem $G$ denotes either of the real functions

~~~math
       F-\int_0^1 F,\qquad \ln |P(e(x))|-H,\qquad
            F(x)=\#\{i:\theta_i\le x\}-dx
~~~

with arguments represented in $[0,1)$.

**Theorem.** For sufficiently small $H$, we have

~~~math
   \boxed{\displaystyle
          \|G\|_p\gg_p H^{1/p-1}\qquad(1\le p\le2).}               \tag{1}
~~~

In fact for $`1<p<2`$ the same bound holds for the weak norm

~~~math
            \|G\|_{p,\infty}=\sup_{u>0}
                           u\,|\{x:|G(x)|>u\}|^{1/p}.
~~~

We prove a single estimate with an absolute constant. Put $\Psi(t)=t^2$ for $0\le t\le1$ and $\Psi(t)=t(1+\ln t)$ for $t>1$. Then

~~~math
          \boxed{\displaystyle
            \int_0^1\Psi(H|G|)\,dx\gg H.}                          \tag{2}
~~~

This extends the [mean square theorem](applying-integer-trace-constraints-before-estimating-the-recurrence.md#a-bound-without-logarithms) to lower exponents without any hypothesis on the relative radii. We have no upper bound on either quantity that forces a uniform gap.

We use two facts about the polynomial of the first $N$ normalized traces. Its mean oscillation on every interval is bounded by a constant times its squared $L^2$ norm. Also, in the [recurrence on multiples](applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index) one can substitute the difference of this trace polynomial and the analytic part of $G$. An analytic factorization allows us to treat the latter term in $L^s$.

## The norm of a trace polynomial

Put $`t_n=\sum_i z_i^n`$, $`f_n=t_n/n`$. For each $N$ write

~~~math
         U(x)=\sum_{n=1}^N f_n e(nx),\qquad A=\sum_{n=1}^N|f_n|^2 .
~~~

For every $`2\le q<\infty`$ we claim, with an absolute constant,

~~~math
                      \|U\|_q\ll q A^{1-1/q}.                       \tag{3}
~~~

By [the cyclic group inequality (2)](applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality),

~~~math
                    |f_n|\le\sum_{ad=n}|f_d|^2/a .                 \tag{4}
~~~

In particular $A\ge1$ whenever $A>0$, by using the first nonzero term. Suppose henceforth $A>0$.

For each integer $M\ge1$ we have

~~~math
 \begin{aligned}
     \sum_{n\le\min(M,N)} n|f_n| &\le M A,
 \\  \sum_{j\ge1}\left(\sum_{jM\lt n\le(j+1)M,\ n\le N}
                                |f_n|\right)^2 &\ll A^2 .
 \end{aligned}                                                     \tag{5}
~~~

For the first bound a fixed $d$ in (4) costs at most $`|f_d|^2d\lfloor M/d\rfloor`$. For the second use the triangle inequality in $\ell^2$ of the block index $j$. For a fixed $d>M$ the multiples $ad$ occupy different blocks, giving the bound $`(\sum_{a\ge1}a^{-2})^{1/2}`$ before multiplication by $`|f_d|^2`$. For $d\le M$ each block contains at most $2M/d$ multiples and $1/a\le d/(jM)$, giving the bound $`(\sum_{j\ge1}4/j^2)^{1/2}`$.

Write $`U_I`$ for the average on an interval $I$. Then

~~~math
              \sup_I\frac1{|I|}\int_I |U-U_I|\le C A.              \tag{6}
~~~

Indeed for $`|I|>1/2`$ use Cauchy–Schwarz and $A\ge1$. Otherwise take $`M=\lfloor1/(2|I|)\rfloor`$. By (5) the part of $U$ up to frequency $M$ varies on $I$ by $O(A)$. The higher part $V$ satisfies $`|I|^{-1}\int_I |V|^2\ll A^2`$. To see this, use the Fejér kernel $`M^{-1}|\sum_{k=0}^{M-1}e(kx)|^2`$ centered at the midpoint of $I$. It is at least $`c/|I|`$ on $I$ by the sine formula. Its Fourier coefficients have modulus at most one and vanish at frequencies of absolute value at least $M$. Hence the integral of $`|V|^2`$ against this kernel is bounded by three times the second sum in (5), since only equal and adjacent blocks can pair. This proves (6).

For completeness, choose the maximal dyadic subintervals with average of $`|U|`$ greater than $A$. The whole circle has average at most $\sqrt A\le A$. These intervals have total length at most $1/A$ by Cauchy–Schwarz, and their averages are at most $2A$. Inside each such $I$ take maximal dyadic subintervals with average of $`|U-U_I|`$ greater than $2CA$. They have total length at most $`|I|/2`$ by (6), and each new average of $U$ differs from $`U_I`$ by at most $4CA$. Repeat the procedure. Off the initial intervals $`|U|\le A`$ almost everywhere, and outside the children of a selected interval the deviation from its average is at most $2CA$. Thus the initial intervals contribute at most

~~~math
          \frac1A\sum_{j\ge0}2^{-j}((2+2C+4Cj)A)^q\le(C' q)^q A^{q-1}
~~~

to the $`q`$th moment, using $(1+j)2^{-j/(2q)}\ll q$ and summing $2^{-j/2}$. Their complement contributes at most $`A^{q-2}\|U\|_2^2=A^{q-1}`$. This proves (3).

## Analytic estimates on multiples

For two functions $b,W$ analytic on a neighborhood of the closed disk and $m\ge1$ set

~~~math
     C_m(b,W)=\frac1m[Z^{m-1}]b(Z)W'(Z)
              =\sum_{j+k=m,\ k\ge1}\frac{k}{m} b_j W_k .
~~~

Here $`b_j,W_k`$ denote Taylor coefficients, and $j=0$ is allowed. For every integer $h\ge1$ and prefix length $N$,

~~~math
          \sum_{a\le N/h}\frac{|C_{ah}(b,W)|}{a}
                      \ll \|b\|_2\|W\|_2 .                         \tag{7}
~~~

For analytic functions the norms refer to their boundary values. This is [the Hilbert matrix argument for complementary residues](applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index). The additional term with $j=0$ is bounded by $`|b_0|\|W\|_2(\sum_{a\ge1}a^{-2})^{1/2}`$.

We need the following extension. Use the Fourier convention $`\widehat g(n)=\int g(x)e(-nx)\,dx`$. If $`1<s\le2`$, $q=s/(s-1)$ and $`W_k=\widehat g(k)`$ for $k\ge1$, then

~~~math
           \sum_{a\le N/h}\frac{|C_{ah}(b,W)|}{a}
                         \ll q\|b\|_q\|g\|_s.                      \tag{8}
~~~

Here only $b$ needs to extend past the circle, since the definition of each $`C_m`$ uses finitely many coefficients. To see (8), first take $g$ a trigonometric polynomial and use $W$ with zero constant term. We recall why $`\|W\|_s\ll q\|g\|_s`$. For an analytic polynomial $V$ with zero constant term,

~~~math
                    \|V\|_q\le(q/\sqrt 2)\|\Re V\|_q .
~~~

Indeed $`|w|^{q-2}(\Re w)^2-(2/q^2)|w|^q`$ is subharmonic on the plane, as its Laplacian off zero is $`(q^2-4)|w|^{q-4}(\Re w)^2`$ and it is $C^2$ at zero. Compose with $V$, use the mean value inequality at zero and apply Hölder. Thus projection onto the strictly positive frequencies is bounded on $L^q$ for real trigonometric polynomials, since the real part of the projection is half the original function minus half its mean. Splitting real and imaginary parts and using duality gives the desired bound on $L^s$.

For $W$ nonzero with no zeros on the boundary, factor

~~~math
                        W=I F^{2/s},
~~~

where $I$ is the finite Blaschke product of its zeros inside the disk and $F=(W/I)^{s/2}$ is analytic and zero-free near the closed disk, using a fixed branch of the logarithm of $W/I$. Then $`\|F\|_2=\|W\|_s^{s/2}`$ and

~~~math
        b W'=b F^{2/s-1}(IF)'
                          +(2/s-1)bI F^{2/s-1} F' .
~~~

Apply (7) to both terms. The undifferentiated factors have $L^2$ norm at most $`\|b\|_q\|F\|_2^{2/s-1}`$ by Hölder, and $`\|IF\|_2=\|F\|_2`$. This proves (8). Zeros on the boundary are handled by first replacing $W(Z)$ by $W(rZ)$ as $r$ increases to one avoiding the finitely many zero radii. Finally approximate any $g\in L^s$ by trigonometric polynomials, since the left side uses only finitely many Fourier coefficients.

For the tail we use, for every $B\ge1$,

~~~math
             \sum_{a>B}\frac{|\widehat g(ah)|}a
                             \ll q B^{-1/q}\|g\|_s .                 \tag{9}
~~~

For $`D<a\le2D`$, choose phases so the sum on that interval is an integral of $g$ against a polynomial with coefficients of modulus $1/a$ at frequencies $-ah$. This polynomial has supremum norm $O(1)$ and $L^2$ norm $O(D^{-1/2})$, hence $L^q$ norm $O(D^{-1/q})$. Apply Hölder and sum over dyadic $D$ starting at $B$, using $(1-2^{-1/q})^{-1}\ll q$.

## Stopping on the integer traces

For every finite or countable decomposition $`G=\sum_j G_j`$ convergent in $L^1$, take any $`1<s_j\le2`$ with $`q_j=s_j/(s_j-1)`$. We will show with an absolute constant

~~~math
             \delta=\sum_j q_j H^{1/q_j}\|G_j\|_{s_j}\gg 1 .         \tag{10}
~~~

Write $`y_n=\gamma\widehat{G(-\cdot)}(n)`$ for $n\ge1$, where $\gamma=-2\pi\mathrm i$ for the count discrepancy and $\gamma=-2$ for the centered logarithm. Then $`R_n=f_n-y_n`$ is exactly the corresponding error sequence in [the recurrence (3)](applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index). In particular $R$ is unbounded. The function $b$ there is analytic near the closed disk, $`b_0=0`$, $`\|b\|_2\ll\sqrt H`$ and $`\|b\|_\infty\ll1`$, hence $`\|b\|_q\ll H^{1/q}`$. For $m\le N$, writing $U$ also for its analytic polynomial and $`W(Z)=\sum_{n\ge1}y_n Z^n`$, the recurrence reads

~~~math
            R_m=-b_m-C_m(b,U)+C_m(b,W)+\epsilon_m,
                             \qquad |\epsilon_m|\ll H .              \tag{11}
~~~

Take a small fixed absolute $c>0$ and stop at the first $N$ for which $`A=\sum_{n\le N}|f_n|^2\ge c^2/H`$. This exists by unboundedness of $R$ and boundedness of $y$. As $`b_0=0`$, the last coefficient of $U$ never enters (11) on this prefix. Thus (7) with that coefficient omitted bounds the weighted sum of $`|C_{ah}(b,U)|`$ by $O(c)$ for every $h$. Apply (8) separately to the functions $`\gamma G_j(-\cdot)`$ at their respective exponents and sum. We may assume $`\delta<\infty`$, and convergence in $L^1$ gives convergence of every coefficient involved. Together with the estimate for $b$ this gives

~~~math
    \sup_{h\ge1}\sum_{a\le N/h}\frac{|R_{ah}-\epsilon_{ah}|}{a}
                           \ll c+\sqrt H+\delta.                     \tag{12}
~~~

At $h=N$ this implies $`|R_N|\ll c+\sqrt H+\delta`$. Since $`\sqrt H|y_N|\ll\sqrt H\sum_j\|G_j\|_{s_j}\le\delta`$ for $`H<1`$, we have

~~~math
                \sqrt{HA}\ll c+\sqrt H+\delta .
~~~

For $a\le1/H$ we may add back the errors in (12) at cost $O(H(1+\ln(1/H)))=O(\sqrt H)$. For $a>1/H$ use $R=f-y$ directly. The weighted sum of $`|f_{ah}|`$ up to $N$ on this tail is $O(\sqrt{H A})$ by Cauchy–Schwarz, and the weighted sum of $`|y_{ah}|`$ is $O(\delta)$ by (9). Consequently

~~~math
            \sup_{h\ge1}\sum_{a\le N/h}\frac{|R_{ah}|}{a}
                               \ll c+\sqrt H+\delta.                \tag{13}
~~~

By (4) this bounds $`\sum_{n\le N}|f_nR_n|`$ by $C(c+\sqrt H+\delta)A$. Pair $f=y+R$ with $f$ on that prefix. Using Hölder and (3) for the $y$ term gives

~~~math
      A\le C(c+\sqrt H+\delta) A+
            C\sum_j q_j\|G_j\|_{s_j} A^{1-1/q_j} .
~~~

Divide by $A\ge c^2/H$. The sum after division is $O(\delta/c)$ since $`q_j\ge2`$ and $`c<1`$. Taking $c$ small and then $H$ small proves (10).

## The integral bound and weak norms

Apply (10) on the set $`H|G|\le1`$ with exponent two, and on each set $`2^j<H|G|\le2^{j+1}`$ for $j\ge0$ with $`q_j=j+J`$, where $J\ge2$ is a fixed integer chosen below. Denote the restrictions to these latter sets by $`G_j`$, and put $`a_j=\|G_j\|_1`$. Then

~~~math
    H^{1/q_j}\|G_j\|_{s_j}
       \le 2^{(j+1)/q_j}a_j^{1-1/q_j}
       \le 2\mathrm e(a_j+e^{-q_j}),
~~~

by separating $`a_j\ge e^{-q_j}`$ from smaller values. Put $`B=H^{-1}\int\Psi(H|G|)`$. The term for the first set in (10) is at most $2\sqrt B$, and $`\sum_{j\ge0}(1+j)a_j\ll B`$. If $`c_0`$ is the absolute lower bound in (10), we obtain

~~~math
      c_0\le 2\sqrt B+C J B+2\mathrm e\sum_{j\ge0}(j+J)e^{-(j+J)} .
~~~

Take $J$ a large enough absolute constant to make the last sum with its prefactor at most $`c_0/2`$. This proves (2).

For $`1<p<2`$, layer integration and $`|\{H|G|>t\}|\le(H\|G\|_{p,\infty}/t)^p`$ give

~~~math
      \int\Psi(H|G|)
        \le (H\|G\|_{p,\infty})^p
               \left(\frac2{2-p}+\frac2{p-1}+\frac1{(p-1)^2}\right).
~~~

This proves the weak norm estimate and hence (1) in the open interval. Equation (10) with a single exponent two includes $p=2$.

For $p=1$, take the first $m$ for which $`f_m\ne0`$. By (4), $`|f_m|\ge1`$. In (11) at this index $`C_m(b,U)=0`$. The remaining coefficient has the integral representation

~~~math
         C_m(b,W)=\gamma\int_0^1 G(-x)e(-mx)
                \sum_{j=0}^{m-1}(1-j/m)b_j e(jx)\,dx .
~~~

The inner sum is a Fejér mean of $b$, bounded by $`\|b\|_\infty\ll1`$. Therefore

~~~math
       1\le |f_m|\le |y_m|+|R_m|\ll \|G\|_1+\sqrt H .
~~~

This proves (1) at the endpoint as well.
