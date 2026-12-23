# Shared reductions at an exchange of minimizers

Consider a positive jump $`J_k`$ of the [rounded slopes of the prime cycle minimum](the-integer-jumps-of-one-minimum-in-prime-cycles.md#the-count-and-the-test). Take **any** minimizing prime inputs at $`k-1`$ and $`k+1`$. We bound the total common factors modulo small primes of the later polynomial and many powers of the earlier one. The bound gives a convergent part of the normalized jump series. It also controls how many independent residue prescriptions are possible at the later input with all the selected earlier readings held fixed.

## The estimate

At index $`i`$ write $`n_i=i^4`$, $`b_i=2^{i^3}`$. The minimum $`C_i`$ counts distinct readings of words of length $`n_i`$ on digits $`0,\ldots,b_i`$ at an $`n_i`$-bit prime and a multiplier of order at least $`n_i`$. Recall

~~~math
 \begin{aligned}
    R_i&=\min\{2^{-20},i^{-4}\log_2 C_i\},
    \\ D_i&=\left\lfloor i(i+1)(R_i-R_{i+1})+\tfrac12\right\rfloor,
    \qquad J_k=D_k-D_{k-1},
    \\ s_k&=R_k-D_{k-1}/k+1/(2k),\qquad
    \omega_k=J_k/(ks_k)=J_k/T_k.
 \end{aligned}
~~~

All claims are for sufficiently large indices. At a positive jump let $`Q,P`$ be the earlier and later monic irreducible lifts constructed below, of degrees $`f\lt d`$ respectively. Write $`Q_q`$ for the monic minimal polynomial of the $`q`$th power of a root of $`Q`$. Set

~~~math
 \begin{aligned}
    j&=\ln k,\qquad \ell=\ln j,\qquad Y=j^2/\ell,\qquad L(k)=(\ell/j)^3,
    \\ \mathcal P&=\{p\text{ prime}:Y/3\le p\le Y/2\},\qquad
    M=\prod_{p\in\mathcal P}p,\qquad
    \mathcal Q(U)=\{1\}\cup\{q\text{ prime}:q\le U\}.
 \end{aligned}
~~~

The primes in $`\mathcal P`$ are auxiliary, separate from the two minimizing inputs. Use the quantity

~~~math
 c_k(U)=\frac{\displaystyle\sum_{q\in\mathcal Q(U)}
                          \ln|\mathop{\mathrm{Res}}(P,Q_q)|}{d\ln M}.
~~~

**Theorem.** Uniformly in the choices at each exchange,

~~~math
 \begin{aligned}
    c_k(j)&\ll\sqrt{s_{k-1}+\ell/j},
    \\ \sum_{\substack{k\ge N\\J_k>0}}\omega_k c_k(\ln k)
      &\ll\sqrt{s_{N-1}}+
                       \frac{(\ln\ln N)^{3/2}}{\sqrt{\ln N}} .
 \end{aligned}                                                       \tag{1}
~~~

In particular the series converges unconditionally. In the range $`R_{k-1}\le C L(k)`$ for any fixed $`C`$, one has for every fixed $`\delta>0`$

~~~math
           \sum_{\substack{J_k>0\\R_{k-1}\le C L(k)}}
           \omega_k c_k(Y/\ell^{2+\delta})<\infty .                   \tag{2}
~~~

At the leading coefficient there is a pointwise conclusion for the full prime range

~~~math
        R_{k-1}\le\left(\frac{9}{4\ln 2}+o(1)\right)L(k)
               \quad\Longrightarrow\quad c_k(Y/2)=o(1).             \tag{3}
~~~

Each estimate applies to the **sum** of the common degrees over all selected powers, averaged only over the modulus. Indeed, writing bars for reduction modulo $`p`$,

~~~math
 \frac1{\ln M}\sum_{p\in\mathcal P}\ln p
       \sum_{q\in\mathcal Q(U)}
          \frac{\deg\gcd(\bar P,\bar Q_q)}d
                  \le c_k(U).                                        \tag{4}
~~~

Multiplication by $`Q_q`$ modulo $`P`$ is an integral matrix of determinant $`\mathop{\mathrm{Res}}(P,Q_q)`$. Its nullity modulo $`p`$ is the degree of the gcd, by cancellation in $`\mathbb F_p[X]`$. This many diagonal entries of the Smith form are divisible by $`p`$. Summing proves (4), including repeated factors. The same gcd degrees hold after replacing $`P`$ by $`P_{p^a}`$ and $`Q_q`$ by $`Q_{qp^b}`$ for arbitrary nonnegative integers $`a,b`$, by Frobenius and the degree preservation proved below.

Consequently, for any fixed $`\eta>0`$, jumps at which at least an $`\eta`$ proportion of the auxiliary primes have total common degree at least $`\eta d`$ across $`q\in\mathcal Q(j)`$ carry **finite** total weight $`\sum\omega_k`$. The prime weights are comparable within the interval. Under (3) all but a vanishing proportion of primes have total common degree $`o(d)`$ even across $`\mathcal Q(Y/2)`$.

## The two actual lifts

Use $`r(i)`$ for the minimum of $`\gamma=2^{-20}`$ and the unit lines $`h+a/i`$, where $`h=\log_2 M(\theta)`$ is log Mahler measure in bits and $`a`$ is the degree of the nontorsion unit. Here $`M(\theta)`$ denotes Mahler measure, separate from the integer $`M`$. If no unit has $`h\lt\gamma`$, the [accuracy estimate (5)](the-integer-jumps-of-one-minimum-in-prime-cycles.md#recovering-the-slopes-to-less-than-one-integer) gives $`D_i=0`$ eventually. Otherwise a fixed unit below the cutoff gives $`R_i\lt\gamma`$ eventually.

The reverse proof of that estimate gives, at any actual minimizing input, a monic irreducible unit polynomial vanishing at the multiplier modulo the input prime. For its log measure $`h_i`$ in bits and degree $`a_i`$ it gives

~~~math
       a_i\le(\gamma+o(1))i,\qquad h_i\le R_i,\qquad
       r(i)\le h_i+a_i/i\le R_i+O((\ln i)/i^3)
                              \le r(i)+O((\ln i)/i^3).              \tag{5}
~~~

Thus these actual lifts obey $`a_i\le D_i\le a_{i+1}`$. Test each of the two lines at the neighboring argument. After multiplication by $`i(i+1)`$ the endpoint errors for the unrounded slope are $`O((\ln i)/i)=o(1)`$ by (5) and the accuracy estimate. Rounding between integer endpoints gives the claim. Also no two distinct roots have torsion quotient. Otherwise the [product of a class of conjugates](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) has unchanged measure and smaller degree, saving at least $`1/i`$ in (5).

Take the lifts at $`k-1,k+1`$ as $`Q,P`$. At a positive jump,

~~~math
              f=a_{k-1}\le D_{k-1}\lt D_k\le a_{k+1}=d .
~~~

Put $`H=\ln M(Q)`$ and $`H_P=\ln M(P)`$. Testing the earlier line at $`k+1`$ gives $`(H-H_P)/\ln 2\ge (d-f)/(k+1)-O(j/k^3)>0`$. From $`a_{k-1}\ge D_{k-2}`$ and (5),

~~~math
                  H\le(\ln 2)R_{k-1},\qquad H\ll s_{k-1}.            \tag{6}
~~~

Every power preserves degree by the torsion exclusion. The $`Q_q`$ are pairwise coprime since their log measures are $`qH`$, and coprime to every $`P_m`$ by the degree difference. In particular all resultants in (4) are nonzero integers. The power orders are suborders of full rank, so $`|\mathop{\mathrm{disc}}Q_q|\ge|\mathop{\mathrm{disc}}Q|`$.

## Averaging before pairing

For a monic squarefree polynomial $`A`$ of degree $`a`$, let $`H_A=\ln M(A)`$, $`D(A)=\ln a-a^{-1}\ln|\mathop{\mathrm{disc}}A|`$. Use the folded vector

~~~math
    v_A(m)=\frac{e^{-m/(2a j^2)}}{\sqrt m}
             \sum_{A(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^m,
                                  \qquad m\ge1.
~~~

The [damped logarithmic kernel](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#keeping-the-individual-diagonal-errors) gives, for a second monic squarefree polynomial $`B`$ of degree $`b`$ coprime to $`A`$, with real inner products,

~~~math
 \begin{aligned}
     \|v_A\|^2&\le a\left(D(A)+2\ln j+2H_A+1/(2j^2)\right),
     \\ \langle v_A,v_B\rangle
       &\le bH_A+aH_B+(a+b)/(4j^2)
                                    -\ln|\mathop{\mathrm{Res}}(A,B)|.
 \end{aligned}                                                       \tag{7}
~~~

Indeed a pair of distinct roots $`z,y`$ contributes at most $`-\ln|z-y|+\ln^+|z|+\ln^+|y|+(1/a+1/b)/(4j^2)`$ by the folded kernel. For the diagonal use $`-\ln(1-e^{-1/(a j^2)})\le\ln a+2\ln j+1/(2a j^2)`$, and sum the distinct pairs using the discriminant.

For $`j\le U\le Y`$, let $`r=|\mathcal Q(U)|\asymp U/\ell`$. The prime number theorem gives $`\ln M\asymp Y`$. Average the vectors for the earlier powers **before** pairing against $`P`$. Integrality of their mutual resultants and (7) give

~~~math
     V=\frac1r\sum_{q\in\mathcal Q(U)}v_{Q_q},\qquad
     \|V\|^2\ll f(j/r+UH+j^{-2}),\qquad
     \|v_P\|^2\ll dj.
~~~

Using (7) against $`P`$ and Cauchy–Schwarz now gives

~~~math
 \boxed{\displaystyle
 c_k(U)\ll\frac rY\left[UH+j^{-2}
              +\sqrt{\frac fd\,j(j/r+UH+j^{-2})}\right].}           \tag{8}
~~~

At $`U=j`$ this proves the first part of (1) by (6). When $`R_{k-1}\le C L(k)`$, putting $`U=Y/\ell^{2+\delta}`$ in (8) gives $`c_k(U)\ll_{C,\delta}\ell^{-1-\delta/2}`$. Indeed $`r/Y\asymp\ell^{-3-\delta}`$, $`j^2/r\asymp\ell^{4+\delta}`$ and $`jUH\ll_C\ell^{-\delta}`$.

For summation use the [one-sided rounding error and lower bound](the-integer-jumps-of-one-minimum-in-prime-cycles.md#convergence-at-the-abel-boundary). Eventually $`1\ge s_k\gg L(k)`$ and

~~~math
       0\le\omega_k\le1-s_{k+1}/s_k,\qquad
       \sum_{k_0\le k\le N}\omega_k\ll\ln\ln N
~~~

for a fixed sufficiently large $`k_0`$, by taking logarithms. In particular

~~~math
 \omega_k\sqrt{s_{k-1}}
    \le 2(\sqrt{s_k}-\sqrt{s_{k+1}})
                      +\sqrt{s_{k-1}}-\sqrt{s_k}.
~~~

Summing this telescopes. On $`2^m\ln N\le j\lt2^{m+1}\ln N`$ the weighted sum of $`\sqrt{\ell/j}`$ is $`O((\ln\ln N+m+1)^{3/2}/\sqrt{2^m\ln N})`$. Summation over $`m\ge0`$ proves (1). Grouping instead by $`2^m\le\ell\lt2^{m+1}`$ gives a convergent majorant $`O_{C,\delta}(2^{-m\delta/2})`$ per group in (2).

There is also an estimate when both exponents vary over the whole range. At $`U=Y/2`$, averaging both vectors in (7) gives

~~~math
  \frac{1}{d r^2}
      \sum_{m,q\in\mathcal Q(Y/2)}\ln|\mathop{\mathrm{Res}}(P_m,Q_q)|
         \ll j/r+YH+j^{-2}
         \ll_C \ell^2/j\qquad(R_{k-1}\le C L(k)).                   \tag{9}
~~~

Here the later average has squared norm $`O(d(j/r+YH+j^{-2}))`$ by the same proof. The final bound is summable with weights $`\omega_k`$ by the grouping used in (1).

## At the leading coefficient

Suppose the hypothesis of (3) holds. By the [degree lower bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) for $`Q`$ and (6),

~~~math
       H\sim\tfrac94 L(k),\qquad \ln f\sim \ln d\sim j .
~~~

Indeed $`H\to0`$ forces $`f\to\infty`$ by coefficient bounds, and $`H\ge(9/4-o(1))(\ln\ln f/\ln f)^3`$ with $`f\lt d\le k`$ forces $`\ln f\sim j`$ by monotonicity. Write

~~~math
 \begin{aligned}
     Z&=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad ZL\sim j,\quad Z^2L\sim Y,
     \\ D_0&=Z\left[L+\tfrac12\ln L+\tfrac12\ln(4/3)-25/36\right],
     \qquad \Delta=(D(Q)-D_0)_+/Z .
 \end{aligned}
~~~

We use the [prime weights at the next term](../2026-12-22/the-cost-of-close-pairs-in-the-degree-bound.md#the-cost-at-the-next-term), with $`u_1=1`$ and nonnegative $`u_q`$ on primes. We may take

~~~math
 \begin{aligned}
    W&=\sum u_q\sim Z/2,\quad S=\sum u_q^2\to3/2,\qquad
    U'=\sum q u_q\ll Z^3 L,
    \\ 2\sum u_q\ln q-2HWU'&= S D_0+o(Z),\qquad
    u_q\gg 1/Z\quad(q\in\mathcal Q(Y/2)).
 \end{aligned}                                                      \tag{10}
~~~

For the last assertion, the [weight profile and rounding](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md#from-prime-weights-to-the-implicit-bound) have scale $`X\sim4Z^2L/3`$, support between $`\sqrt X`$ and $`2X`$ on primes, and normalization $`Z'=Z/\sqrt{3/2}`$. On $`[1/\sqrt X,1/2]`$ the profile numerator in (3) there is concave and bounded below by a positive constant at both endpoints, tending to $`1/4`$ and $`3/8`$ respectively. The rounding error $`O(X^{-3})`$ is negligible. Give every smaller prime weight $`1/Z`$. There are $`O(Z/\sqrt L)`$ of these, changing $`W`$ by $`O(1/\sqrt L)`$, $`S`$ by $`O(1/(Z\sqrt L))`$, $`U'`$ by $`O(Z)`$ and the log sum by $`O(\sqrt L)`$. These changes cost $`o(Z)`$ in the identity of (10).

For each prime $`q`$, Frobenius gives $`Q_q\equiv Q\bmod q`$, whence $`q^f`$ divides $`\mathop{\mathrm{Res}}(Q,Q_q)`$. Expand the squared norm for (10), using (7), this divisibility and $`D(Q_q)\le D(Q)`$ to obtain

~~~math
 \begin{aligned}
 \left\|\sum u_q v_{Q_q}\right\|^2
   &\le f\left[S(D(Q)+2\ln j)+W^2/(2j^2)+2HWU'
                                        -2\sum u_q\ln q\right]
   \\ &\le fZ\left[S\Delta+o(1)\right].
 \end{aligned}
~~~

Test the weighted vector against $`v_P`$ using (7). By nonnegativity of the logarithms of absolute resultants and the lower bounds on the weights,

~~~math
 \begin{aligned}
  \ln|\mathop{\mathrm{Res}}(P,Q)|
       +\frac1Z\sum_{q\in\mathcal Q(Y/2)}
                              \ln|\mathop{\mathrm{Res}}(P,Q_q)|
     &\ll d(HU'+H_P W+W/j^2)
          +\sqrt{df jZ(\Delta+o(1))}.
 \end{aligned}
~~~

Since $`HU'\ll L`$ and $`\ln M\asymp Z^2L`$, this proves

~~~math
      c_k(Y/2)+\frac{\ln|\mathop{\mathrm{Res}}(P,Q)|}{d ZL}
          \ll\frac1Z+\sqrt{\frac{\Delta+o(1)}L}.                      \tag{11}
~~~

The errors inside square roots may be taken nonnegative. Now $`D(Q)\le\ln f\sim ZL`$ gives $`\Delta=o(L)`$, proving (3). For the unpowered pair alone this gives weighted mean common degree $`o(d/Z)`$ in (4).

## Holding the earlier readings fixed

Fix $`j\le U\le Y`$ and write $`F=\prod_{q\in\mathcal Q(U)}Q_q`$. Let the actual earlier and later inputs be $`(p_-,x_-)`$ and $`(p_+,x_+)`$. Start with any integer word $`A`$ of length $`n_{k-1}`$ with all digits in the middle third of $`[0,b_{k-1}]`$. Pad by zeros to length $`n_{k+1}`$ at the later input. There is a family of words admissible at both inputs with the following properties.

* The readings at $`x_-^q`$ in $`\mathbb F_{p_-}`$ agree with those of $`A`$ simultaneously for all $`q\in\mathcal Q(U)`$.
* The readings at $`x_+`$ in $`\mathbb F_{p_+}`$ determine the polynomial remainder profiles modulo $`\bar P`$ at every $`p\in\mathcal P`$. The profiles cover an affine translate of a product of subspaces of cardinality

~~~math
               \prod_{p\in\mathcal P}p^{d-\deg\gcd(\bar P,\bar F)}
                         \ \ge\ M^{d(1-c_k(U))}.                    \tag{12}
~~~

Indeed use all words $`A+FW`$ with $`W`$ of degree below $`d`$ and coefficients from zero through $`M-1`$. The added part has degree below $`fr+d=O(kj^2)\lt n_{k-1}`$ and coefficient bound $`M\|F\|_1`$, with

~~~math
           \ln(M\|F\|_1)\le \ln M+fr\ln2+HrU=o(k^3)
~~~

by the root factorization. Thus it fits the available digit margin. Every $`Q_q`$ vanishes at $`x_-^q`$ modulo $`p_-`$ by reduction of the identity at a root of $`Q`$.

For the later input, any difference of two admissible words vanishing at $`x_+`$ modulo $`p_+`$ must be divisible by $`P`$ over the integers. Otherwise its nonzero resultant against $`P`$ is divisible by $`p_+`$, while the log absolute value is at most

~~~math
         n_{k+1}H_P+d\ln(2n_{k+1} b_{k+1})\lt\ln p_+
~~~

by (5), the cutoff and the bit length. Therefore each later reading determines the integral remainder modulo $`P`$. The Chinese remainder theorem makes $`W`$ range independently over the full quotient spaces $`\mathbb F_p[X]/(\bar P)`$ at the auxiliary primes. Multiplication by $`\bar F`$ has image dimension $`d-\deg\gcd(\bar P,\bar F)`$. The gcd degree is at most the sum over its individual factors $`Q_q`$, giving (12) by (4).

In particular the fraction of the full log profile size $`d\ln M`$ lost when fixing these earlier readings is bounded by $`c_k(U)`$. The proof uses ordinary binary sums after the prescribed repeated additions defining $`C_i`$. It gives no corresponding profile assertion for the original binary alphabet alone. The part of the normalized jump series supported on exchanges with very little common reduction still requires a bound.
