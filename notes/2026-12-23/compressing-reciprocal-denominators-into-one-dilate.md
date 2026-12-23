# Compressing reciprocal denominators into one dilate

Take the ordinary binary sums $A$ on the first $n$ powers of $x$ at an $n$-bit prime $p$. A single scalar built from the first $O(\sqrt n)$ powers suffices to generate an optimal cover by

~~~math
                A+yA+y^2 A+\cdots+y^{k-1}A .
~~~

This holds when the rate is small and the doubling is bounded. The same formula works for every such input. In fact all the signs in the defining scalar can be chosen arbitrarily. A nearby cutoff gives injectivity up to the last row count allowed by cardinality. We also give an estimate for the growth of one dilate with growing degree.

## A formula using just the width and multiplier

Assume $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Put

~~~math
       A=\sum_{\ell=0}^{n-1}\{0,x^\ell\},\qquad S=\ln|A|,\qquad
                b=\ln p,\qquad k=\lceil b/S\rceil .
~~~

For $`1\le m<n/2`$ and integers $`a_1,\ldots,a_m`$, set

~~~math
            y_m=\sum_{j=1}^m\frac{a_j}{1+x^j},\qquad
            E_r(y)=\sum_{i=0}^{r-1}y^i A\qquad (r\ge1).
~~~

All denominators are nonzero. Unless specified otherwise one may use $`a_j=1`$. Two useful choices of cutoff are

~~~math
          m_\pm=\left\lfloor\frac\pi2\sqrt n
                       \left(1\pm\frac1{\ln n}\right)\right\rfloor .
~~~

**Theorem.** Fix $K,B>0$. At all sufficiently large widths depending only on these constants, if

~~~math
              S\le n/400,\qquad \ln(|A+A|/|A|)\le K ,
~~~

then

~~~math
    \boxed{\begin{aligned}
         E_k(y_{m_-})&=\mathbb F_p ,
         \\ |E_{k-1}(y_{m_+})|&=|A|^{k-1}.
    \end{aligned}}                                                    \tag{1}
~~~

Both lines hold for every choice of signs $`a_j\in\{-1,1\}`$. They also hold for any positive integers $`a_j\le n^B`$. For $`a_j=j`$ the scalar has the logarithmic derivative form

~~~math
     y_m=\frac{m(m+1)}2-\frac{xD_m'(x)}{D_m(x)},\qquad
                          D_m(X)=\prod_{j=1}^m(1+X^j).
~~~

The count $k$ in the first line is the least possible even with arbitrary dilates. Any $k-1$ rows have at most $`|A|^{k-1}<p`$ sums. The second line says every tuple on those $k-1$ rows gives a distinct sum at the slightly larger cutoff. At the smaller cutoff we will see that already two rows have collisions.

The [earlier optimal cover](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-theorem-in-one-prime-cycle) chooses an interval of denominators depending on two observed support sizes. The [square root threshold](the-square-root-threshold-for-all-short-two-term-denominators.md#the-threshold) uses a separate row for each short denominator. Here the crucial step is to keep their common denominator when adding the scalars first.

## A Bézout identity with a small integer

For $`J\subseteq[m]=\{1,\ldots,m\}`$ write $`u_j(X)=1+X^j`$. Define

~~~math
 \begin{aligned}
   \mathcal D(J)&=\{s\ge1:j/s\text{ is an odd integer for some }j\in J\},
   \\ V(X)&=\prod_{s\in\mathcal D(J)}\Phi_{2s}(X),\qquad
   L(J)=\deg V=\sum_{s\in\mathcal D(J)}\varphi(2s),
   \\ P(X)&=V(X)\sum_{j\in J}\frac{a_j}{u_j(X)} .
 \end{aligned}
~~~

Here $`\Phi_r`$ is the cyclotomic polynomial. The monic least common multiple $V$ is squarefree and $P\in\mathbb Z[X]$. For $s\in\mathcal D(J)$ put

~~~math
          c_s=\sum_{\substack{j\in J\\j/s\ {\rm odd\ integer}}}
                                     \frac{a_j}{j} .
~~~

Assume every $`c_s`$ is nonzero. If $\zeta$ is a primitive $2s$-th root then

~~~math
                     P(\zeta)=-\zeta V'(\zeta)c_s.                    \tag{2}
~~~

Indeed at a zero of $`u_j`$ its derivative is $-j/\zeta$. Other terms vanish in the polynomial sum. Nonvanishing of the $`c_s`$ is automatic for positive coefficients. For $J=[m]$ it also holds for arbitrary signs. In that case $`s c_s`$ is the sum of $\pm1/r$ over odd $r\le m/s$. If $N=\lfloor m/s\rfloor\ge3$, an odd prime in $(N/2,N]$ by Bertrand's postulate divides exactly one denominator, and that term has unique negative valuation. For $N=1,2$ there is just one term.

There are integral polynomials $U,W$ and a positive integer $R$ such that

~~~math
         \boxed{\displaystyle UP+WV=R,\qquad
                  \ln R\ll_B m\ln(2n)}
                         \qquad (|a_j|\le n^B).                     \tag{3}
~~~

In the case $`a_j=j`$ on any $J$, one may take $R=M^3$ with
$`M=\mathop{\mathrm{lcm}}(1,\ldots,2m)`$, so $\ln R=O(m)$.

For the proof, $V$ divides $X^M-1$ and $M/V'(\zeta)$ is an algebraic integer, by differentiating that factorization. Choose a positive integer $D$ with $`D/c_s`$ integral for every $s$. Set $R=M^2 D$. The interpolation formula

~~~math
         U(X)=\sum_{V(\zeta)=0}
             \frac{R}{P(\zeta)V'(\zeta)}\frac{V(X)}{X-\zeta}
~~~

has algebraic integer coefficients by (2). They are rational by Galois invariance, hence integral. Since $UP-R$ vanishes at all roots of $V$, division by the monic polynomial $V$ gives the claim. For $`a_j=j`$, the $`c_s`$ are positive integers at most $m$, so $D=M$ works.

In general take $D$ to be the product of the absolute numerators of $`c_s`$ in lowest terms. A common denominator for $`c_s`$ divides $`s\mathop{\mathrm{lcm}}(1,\ldots,\lfloor m/s\rfloor)`$. The numerator has log absolute value $`O_B(m/s+\ln(2n))`$ by summing the terms. Here we use the elementary estimate $`\ln\mathop{\mathrm{lcm}}(1,\ldots,t)=O(t)`$. Indeed the ratio at $2t$ and $t$ divides $\binom{2t}{t}$ by prime valuations, and one can sum on dyadic intervals. This proves (3) by summing over $s$. For $J=\varnothing$ take $V=1$, $P=0$ and $R=1$.

## Controlling the norm

Work at a nontorsion unit $\theta$ of degree $d$ with $H=\ln M(\theta)\le1/400$ reducing to $x$. Put $O=\mathbb Z[\theta]$ and use $N$ for the field norm. Below we use $`P,V,u_j`$ also for their evaluations at $\theta$ and write

~~~math
                     Y=P/V,\qquad y=Y\bmod p .
~~~

The reduction is well-defined since $V$ divides the product of the denominators. For every embedding $\sigma$,

~~~math
        \ln^+|\sigma Y|\ll_B d+mH+\ln(2n),                            \tag{4}
~~~

with $\ln^+0=0$. Indeed $`|Nu_j|\ge1`$ while the product of the other embedding moduli is at most $2^d e^{mH}$. The bound follows by summing the fractions.

For fixed $\theta$ and $J=[m]$ one has

~~~math
                  \ln|NV|=\frac4{\pi^2}Hm^2+O_\theta(m^{3/2}).         \tag{5}
~~~

In fact the [interval proof of (7)](the-square-root-threshold-for-all-short-two-term-denominators.md#the-norm-uniformly-over-all-subfamilies), using intervals of length $\lceil\sqrt t\rceil$ at width $t$ and fixed degree, gives

~~~math
                     \sum_{j\le t}|\ln|Nu_j|-jH|\ll_\theta t^{3/2}.
~~~

Invert the identity $`\ln|Nu_j|=\sum_{r\mid j,\ r\ {\rm odd}}\ln|N\Phi_{2j/r}(\theta)|`$ by summing over odd divisors with Möbius weights. The same inversion sends $jH$ to $\varphi(2j)H$. The total absolute error through $m$ is $`O_\theta(\sum_{r\le m}(m/r)^{3/2})=O_\theta(m^{3/2})`$. Now use $`\sum_{j\le m}\varphi(2j)=(4/\pi^2)m^2+O(m\ln(2m))`$ as in (8) at the same link.

## Exact row counts at bounded doubling

By the [finite list of lifts](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts), under the hypotheses of (1) we can work at a fixed such $\theta$ and take a maximum of the starting widths over finitely many choices. We have $`S=nH+O_\theta(\ln n)`$. Thus eventually

~~~math
                 k=\left\lceil\frac{\ln2}{H}\right\rceil,\qquad
                   (k-1)H<\ln 2\lt kH.                                 \tag{6}
~~~

Equality at an integer ratio is impossible since $e^H$ is an algebraic unit, being up to sign the product of the outside roots. At the two cutoffs (5) gives

~~~math
              \ln|NV|=nH\pm(2+o(1))nH/\ln n .
~~~

In particular (3) precludes $P=0$ at either cutoff for large $n$. Equations (3) and (4) give $`\ln R=O_B(\sqrt n\ln n)`$ and $`\ln^+|\sigma Y|=O_{\theta,B}(\sqrt n)`$.

### Injectivity with the larger cutoff

Clear $V^{k-2}$ in any collision among the $k-1$ rows. If nonzero, the resulting algebraic integer has log absolute norm at most

~~~math
          nH+(k-2)\ln|NV|
                    +d\ln((k-1)n)+(k-2)\sum_\sigma \ln^+|\sigma Y|
                         =(k-1)nH+o(n)\lt b .
~~~

Indeed the row differences have embedding moduli at most $`n\max(1,|\sigma\theta|)^n`$. Thus the collision lifts to a genuine equality, since otherwise divisibility at the reduction prime is impossible. If the highest nonzero difference in the lift is $a$ at index $i$, clear $V^i$ to obtain $P^i a\in VO$. Equation (3) gives $R^i a\in VO$. This is impossible since

~~~math
                 \ln|N(R^i a)|\le id\ln R+nH+d\ln n<\ln|NV| .
~~~

This proves the second line of (1).

### Coverage with the smaller cutoff

For $r=k-1$ put $`\Lambda=\sum_{i=0}^r Y^i O`$. By expanding the $r$-th power of the Bézout identity after division by $V$,

~~~math
          R^r V^{-r} O\subseteq\Lambda\subseteq V^{-r} O,\qquad
          \ln[\Lambda:O]\ge r\ln|NV|-rd\ln R .                         \tag{7}
~~~

The reduction kernel $\mathfrak p$ on $\Lambda$ has index $p$ since $\Lambda$ contains $1$. In real embedding coordinates, with one plane per complex pair, use the map $`T_n`$ dividing each coordinate by $`1,n,|\sigma\theta|^n`$ respectively at contracting, neutral and expanding places. Use the maximum modulus norm over these coordinates. By (6)–(7),

~~~math
 \begin{aligned}
   \ln\mathop{\mathrm{covol}}(T_n\mathfrak p)
        &\le b-nH-r\ln|NV|+rd\ln R+O_\theta(1)
                    \le -c_\theta n,
   \\ \ln\mathop{\mathrm{covol}}(T_n V O)
        &\le \ln|NV|-nH+O_\theta(1)
                    \le -nH/\ln n
 \end{aligned}                                                       \tag{8}
~~~

for some $`c_\theta>0`$ and large $n$.

Both lattices are stable under multiplication by $\theta$. Each has covering radius at most a fixed multiple of the $d$-th root of its covolume. Indeed by Minkowski take one nonzero vector of norm at most that bound and multiply it by the first $d$ powers of $\theta$ starting at one. These form a real basis since the original vector is the image under $`T_n`$ of a nonzero field element and $`T_n`$ commutes with multiplication by $\theta$. Their norms are bounded by a fixed multiple of that of the vector. Rounding in this basis gives the covering estimate.

Represent any residue by $z\in\Lambda$ with $`\|T_n z\|\ll_\theta e^{-c_\theta n/d}`$ and write $`z=\sum_{i=0}^r Y^i a_i`$ with $`a_i\in O`$. In descending order from $i=r$ down to $1$, replace $`a_i`$ modulo $VO$ by a representative with

~~~math
                        \|T_n a_i\|\ll_\theta e^{-nH/(d\ln n)} .
~~~

Subtracting $Vt$ at index $i$ is compensated by adding $Pt$ at the preceding index. The total of the terms with $i\ge1$ has normalized norm $o(1)$ by (4) and fixed $r$. The remaining $`a_0`$ therefore also has normalized norm $o(1)$. The [fixed-unit central box (4)](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts) puts all these coefficients into the binary support after the same translation for each row, independent of $z$. This takes every output to its translate by a fixed residue. Thus $`E_k(y_{m_-})`$ covers the field.

At this cutoff clearing $V$ on the two rows and applying the [norm packing bound (4)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) gives

~~~math
                 \ln|E_2(y_{m_-})|\le nH+\ln|NV|+O_{\theta,B}(\sqrt n)<2S.
~~~

Thus the distinction between the two cutoffs in (1) matters.

## A uniform estimate with growing degree

Assume a lift $\theta$ as above with $H\le1/400$ and $`d=o(\sqrt n\,H)`$. Take any $J\subseteq[\lfloor 2\sqrt n\rfloor]$ and coefficients $`a_j=j`$ on that set, with $`y=\sum_{j\in J} a_j/(1+x^j)`$. Then uniformly

~~~math
          \boxed{\displaystyle
           \ln\frac{|A+yA|}{|A|}
                   = H\min\{n,L(J)\}+o(nH) .}                        \tag{9}
~~~

If $L(J)\ge (1+\epsilon)n$ for any fixed $\epsilon>0$, the map $(a,b')\mapsto a+yb'$ on $A^2$ is injective for all sufficiently large $n$. Both conclusions also hold with any $`|a_j|\le n^B`$ satisfying the nonvanishing condition from (2) provided $`d\ln n=o(\sqrt n\,H)`$.

Indeed the [norm estimate (6)](the-square-root-threshold-for-all-short-two-term-denominators.md#the-norm-uniformly-over-all-subfamilies) gives

~~~math
                         \ln|NV|=HL(J)+o(nH).
~~~

To see the scaling, its proof bounds the error through any cutoff $m$ by $o(m^2H)$ when $d=o(mH)$, using the interval decomposition and truncated Möbius inversion. Here $m=\lfloor2\sqrt n\rfloor$. We have $d\ln R=o(nH)$ by (3), and $`\sum_\sigma\ln^+|\sigma Y|=o(nH)`$ by (4). The ordinary packing and [volume estimates](the-square-root-threshold-for-all-short-two-term-denominators.md#the-upper-estimate-for-the-sumset-and-the-first-character) give $S=nH+O(d\ln n)\sim nH$. In particular the native binary readings reduce injectively.

After clearing $V$ both readings and their differences have embedding bounds

~~~math
          2n|\sigma V|\max(1,|\sigma\theta|)^n\max(1,|\sigma Y|).
~~~

The log product of the bounds is $`nH+\ln|NV|+o(nH)`$. This is below $b$ since $L(J)\le m(m+1)/2$ and $H\le1/400$. Hence all collisions lift. Norm packing gives the upper bound in (9), together with the trivial $`|A|^2`$ bound.

In one fiber of the lifted map every difference $z$ of second inputs satisfies $Pz\in VO$, so $Rz\in VO$. If $z\ne0$ then $`|Nz|\ge |NV|/R^d`$. Pack the second inputs in their embedding box of radii $`n\max(1,|\sigma\theta|)^n`$. The log count in each fiber is at most

~~~math
                         (nH-\ln|NV|)_++o(nH).
~~~

The first input is determined by the second. This proves (9), and if $L(J)\ge(1+\epsilon)n$ the norm lower bound already rules out each nonzero $z$.

## Iterating the same dilate

Under the hypotheses of (9) with $L(J)=(1+o(1))n$, the same scalar satisfies

~~~math
                \boxed{\displaystyle
                   \ln|E_r(y)|=(1+o(1))\min(rS,b)
                              \quad\text{uniformly over }r\ge1 .}     \tag{10}
~~~

This gives a logarithmic estimate at growing degree. Exact coverage at the counting minimum was proved in (1) for bounded doubling.

To prove (10), first take $r\le\lceil b/S\rceil$. Work with all $r$ rows in the number field before reduction. We use (7) to pay the Bézout loss once per row, in total. Write $`\Lambda_i=O+\cdots+Y^i O`$. Each successive log index $`l_i=\ln[\Lambda_i:\Lambda_{i-1}]`$ is at most $`\ln|NV|`$, since the kernel

~~~math
                  K_i=\{z\in O:Y^i z\in\Lambda_{i-1}\}
~~~

contains $VO$. It has index $`e^{l_i}`$ in $O$. The sum of $`\ln|NV|-l_i`$ from $1$ to $r-1$ is at most $(r-1)d\ln R$ by (7). For every nonzero $`z\in K_i`$ we have $`|Nz|\ge e^{l_i}`$ since $`K_i`$ is an $O$-ideal containing $zO$. After fixing the coefficients above position $i$ in one fiber, the possible coefficients there differ by elements of $`K_i`$. Norm packing bounds their log number by $`(nH-l_i)_++O(d\ln n)`$. The bottom coefficient is determined. Summing gives a log fiber size of at most

~~~math
      (r-1)\big((nH-\ln|NV|)_+ +d\ln R+O(d\ln n)\big)=o(rS).
~~~

Thus the log size of the lifted image is at least $rS-o(rS)$. Now multiply the image by $V^{r-1}$ and reduce. The clearing factor is nonzero modulo the reduction prime. The cleared set lies in a box of radii

~~~math
                rn|\sigma V|^{r-1}\max(1,|\sigma\theta|)^n
                                  \max(1,|\sigma Y|)^{r-1}
~~~

whose log product is $rS+o(rS)$ uniformly, by (4) and $`\ln|NV|\sim S`$. Within a reduction fiber nonzero differences have absolute norm at least $p$. Packing again gives log fiber size at most $`(rS-b)_++o(rS)`$. Since $rS\le b+S$, these bounds prove (10) up to $\lceil b/S\rceil$. Monotonicity gives it at all larger $r$.

## The remaining bound

On the inputs of (1), a single fixed number of rows at $`y_{m_-}`$, even with all $`a_j=1`$, would suffice for uniform exponential growth if it covered the field for every fixed $K$ at every sufficiently large width depending on $K$. Indeed (1) shows that this asks for a common bound on $\lceil b/S\rceil$. The [fixed-source argument](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#the-obstruction-in-purely-finite-terms) realizes any nontorsion unit with log measure below $1/400$ in those inputs for some $K$. Thus a common bound would force a positive gap, equivalently [uniform exponential growth](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). Conversely such growth would bound $\lceil b/S\rceil$. Whether the required number of rows stays bounded remains open.
