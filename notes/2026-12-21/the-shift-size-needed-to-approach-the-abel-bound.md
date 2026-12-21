# The shift size needed to approach the Abel bound

## A threshold for the weight in one cyclic group

Use the [two scalar counts (1)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#two-sets-in-the-same-prime-cycle) with $n=N^3$, $J=150$, and now use the same positive integer $A$ at every order in the weights $(A+i)^{j-1}$. Write

~~~math
              U=\frac{\ln(A+n)}{N^2},\qquad
              F_A(z)=\sum_{j\ge J} R_j z^{j-J},\qquad
              L(z)=\frac{J-(J-1)z}{(1-z)^2}.
~~~

**Theorem.** The following bound holds unconditionally and uniformly over all finite inputs,

~~~math
              \boxed{\displaystyle
                 R_j\ll \left(\frac{(1+U)j}{\ln j}\right)^{3/4}\qquad(j\ge J).}        \tag{1}
~~~

For each fixed $C$ and all $A$ with $U\le C$, the normalized Abel sum tends uniformly to zero. More precisely,

~~~math
       \sup_{N,p,x,A:\ U\le C}\frac{F_A(z)}{L(z)}
            \ll (1-z)^{1/4}\left(\frac{1+C}{\ln(1/(1-z))}\right)^{3/4}\qquad(z\uparrow1).            \tag{2}
~~~

In particular the conclusion holds even for a growing $C=o((1-z)^{-1/3}\ln(1/(1-z)))$. If $`R_j\ge j/2`$ then $1+U\gg j^{1/3}\ln j$.

In the other direction let $`u_N\to\infty`$ be **any** sequence, as slowly as desired, with $`u_N\le N/4`$. Use all the integer shifts in

~~~math
                     \exp(u_N N^2)\le A\le 2^{n/2}.                  \tag{3}
~~~

Under failure of uniform growth, for every fixed $K\ge J$ a positive proportion of the $n$-bit primes for each sufficiently large $N$ have a single eligible $x$ with

~~~math
         0\lt j-R_j\ll_K \frac{\ln(2v_N)}{v_N},\qquad
             v_N=\min(u_N,\sqrt N).                                  \tag{4}
~~~

The estimate holds simultaneously for $J\le j\le K$ and all shifts in (3). The parameters $K$ and $z$ in the following consequence are held fixed as $N$ grows. For every $`0\le z<1`$ the maximum over $p,x$ of the minimum of $`F_A(z)`$ over (3) tends to $L(z)$. The upper bound follows from $`R_j<j`$ at each input. For the lower bound first take any fixed partial sum and then let its length grow. This also holds if a vanishing fraction of the primes at each length is removed first.

For instance, prescribe a sequence $`1\le A_N\le2^{n/2}`$. **Under failure** the supremum over $N,p,x$ of $`F_{A_N}(z)/L(z)`$ tends to zero at one for bounded $`\ln(A_N)/N^2`$, and equals one at every real $`0\le z<1`$ for unbounded $`\ln(A_N)/N^2`$. For the latter take a subsequence along which this quotient tends to infinity, truncating the lower endpoint parameter at $N/4$. The proof of (4) works along this subsequence. **Under growth** the same supremum tends to zero for every choice of shifts, by the absolute bound on $`R_j`$.

## Packing the scalar value before reducing

Write $t=s/N$, $B=j(1+U)$ and $\tau=(\ln B/B)^{3/4}$. The bound $`R_j\le(\ln2)/t`$ suffices when $t\ge\tau$. We can assume $j$ is sufficiently large since $`R_j<j`$ always. In the remaining range $t$ is small and $N\ge(\ln2)/t$. Take the irreducible polynomial $P$, root $\alpha$, degree $d$ and measure logarithm $H$ in the [short lift (6)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input). We have $H\le t$ and $d\ln2\le s$.

Use the [degree-uniform fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) on the length-$`N`$ binary law at $\alpha$. Put $r=N/d\ge(\ln2)/t$. The log support dominates the negative log of the largest atom, so

~~~math
           rt=s/d\gg r^{1/4}(\ln r)^{3/4},
       \qquad r\gg t^{-4/3}\ln r,\qquad
           \frac d s\ll\frac{t^{1/3}}{\ln(1/t)} .
~~~

The bound is uniform in the degree and allows losses of degree on passing to powers.

At each conjugate $\beta$ the long weighted sum has absolute value at most $`n(A+n)^{j-1}\max(1,|\beta|)^n`$. Packing that one algebraic integer gives

~~~math
         W_j\le nH+d\ln(8n)+d(j-1)\ln(A+n).
~~~

Divide by $n t$. Since $N\ln(8n)/n$ is bounded, we obtain

~~~math
         R_j\ll 1+B\,\frac{t^{1/3}}{\ln(1/t)}
             \ll 1+B\,\frac{\tau^{1/3}}{\ln(1/\tau)}
             \ll (B/\ln B)^{3/4}.
~~~

This proves (1). For (2) split the sum at $(1-z)^{-1/2}$. The portion below the split is $O(1-z)$ after normalization by $L$ using $`R_j\le j`$. Above it use (1), $\ln j\ge\tfrac12\ln(1/(1-z))$ and $`\sum_{j\ge J} j^{3/4}z^{j-J}\ll(1-z)^{-7/4}`$ by Hölder.

## Increasing the degree without changing the measure

Fix $K$ and the unit $\alpha$ with polynomial $P$ of degree $d$ and $`0<H<1/(100K)`$ used in the [scalar construction (8)–(9)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#preserving-all-orders-in-one-scalar-sum). For each $N$ take eight distinct primes $b$ between $`N/v_N`$ and $`2N/v_N`$. These exist for all large $N$ by the prime number theorem. We have $b\to\infty$, $b=o(N)$ and $`b u_N/N\ge1`$. Each polynomial

~~~math
                              Q_b(T)=P(T^b)
~~~

is irreducible for all large $N$ by the [norm proof for repetition](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction). Its degree is $bd$ and its log measure is $H$, since each root splits into $b$ roots of the corresponding $b$-th root modulus.

At a positive proportion of $n$-bit primes, $P$ has a root $y$ in the specified order interval. At most $O(2^n/N^4+1)=o(2^n/n)$ integers in this range are one modulo all eight primes, since their product is at least $N^4$. Thus we can select a $b$ coprime to $p-1$ and take $x^b=y$ in the field. This preserves the order and gives $`Q_b(x)=0`$.

Split the ordinary length-$`N`$ word into exponents modulo $b$. Each class is a shifted word evaluated at $y$ of length $\lfloor N/b\rfloor$ or $\lceil N/b\rceil$. Packing at the fixed $\alpha$ and multiplying the support bounds over classes gives

~~~math
             s\le NH+O_P\big(b\ln(2N/b)\big)=NH+o(N).                \tag{5}
~~~

For the long word use any root of $`Q_b`$ in place of $\alpha$. In the scalar encoding the coefficient norm comparison now reads

~~~math
           nH+bdK\ln(2n)\lt bd\ln A ,
~~~

since the right side divided by $n$ is at least $`dbu_N/N\ge d`$, whereas the left side divided by $n$ tends to $`H<1/100`$. The same successive divisions by $A$ prove that a weighted integer equality is exactly divisibility of the difference by $`Q_b^j`$.

The number of vectors of Euler coordinates on ternary differences is at most $\exp(jnH+jbd\ln(8n^j))=\exp(jnH+o(n))$. Each nonzero weighted value has log absolute norm $`O_{P,K}(bn)`$ and excludes $`O_{P,K}(b)`$ primes in the dyad. Taking the union over all eight choices, all orders through $K$ and every shift in (3) excludes at most

~~~math
                     \exp\big(n(KH+(\ln2)/2)+o(n)\big)=o(2^n/n)
~~~

primes. At the remaining primes the integer support modulo $`Q_b^j`$ is preserved exactly. Its log is at least $njH$ by the [volume bound (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), applicable since $`jH<1/100`$. Combining with (5) and the finite strict upper bound gives $`0<j-R_j\ll_{P,K}(b/N)\ln(2N/b)`$, which proves (4) since $P$ was fixed in terms of $K$.

A sufficient estimate for uniform growth would be to fix any $j\ge150$, choose just one sequence $`1\ll u_N\le\sqrt N`$ tending to infinity and one shift in (3) at each $N$, and prove

~~~math
            \frac{u_N}{\ln(2u_N)}\,(j-R_j)\longrightarrow+\infty
~~~

uniformly over eligible $x$ at a relative density one of the primes at those lengths. An unbounded subsequence of lengths would suffice. Conversely uniform growth supplies this for all sufficiently large fixed $j$ because the ratios are absolutely bounded. The bound (2) controls growing orders for a fixed shift budget. It leaves this fixed-order estimate open.
