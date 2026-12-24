# Summability of degrees at binary coset extremizers

## One binary experiment at each bit length

Use the [binary coset experiment](the-delay-from-restricting-a-coset-collision-to-binary-words.md#a-series-of-finite-comparisons) with $`n=n_j=2^j`$ and any prime $`r_j`$ in $[\sqrt n/(2\ln n),\sqrt n/\ln n]$. At $n$-bit primes $p$ use cosets $`x^{r_j}=b`$ of size $`r_j`$ consisting of squares, with $`\mathrm{ord}_p b>p^{1/2-(\ln n)^2/\sqrt n}`$. One may discard up to $2^n\exp(-\sqrt n(\ln n)^2)$ primes in advance at each length.

Read a binary word as a polynomial in increasing powers from zero, with width equal to its number of positions. For each coset take the first width at which two words agree at one member and disagree at another. Let $`W_j`$ be the maximum of these widths. Put

~~~math
       D_j=n_j/r_j,\qquad U_j=\max(150,W_j/n_j),\qquad
       f_j=U_j^{1/3}\ln U_j.
~~~

If $`W_j\le151n_j`$, put $`d_j=0`$. Otherwise call $j$ active. Choose **any** maximizing coset. At its common power $b$, take any difference of distinct binary words of width $`\lfloor D_j\rfloor+1`$ vanishing modulo $p$. Factor this polynomial over the integers and let $`d_j`$ be the degree of the irreducible factor vanishing at $b$ modulo $p$. Existence and uniqueness of this factor are proved below for all large $j$. Finite initial segments may be omitted throughout.

**Theorem.** For every $\eta>0$,

~~~math
 \boxed{\displaystyle
   \sum_j \frac{d_j}{D_j}
      \frac{U_j^{1/3}}{(\ln\ln U_j)^{1+\eta}\ln(2+j/f_j)}
                         <\infty .}                                  \tag{1}
~~~

In particular $`\sum_{j\le J}d_j/D_j=o(\ln J)`$. On any subsequence with successive gaps at least $c\ln(2j)$ for some fixed $c>0$, one can omit $`\ln(2+j/f_j)`$ in (1).

For uniform exponential growth of ordinary binary subset sums, a sufficient estimate is

~~~math
                      \sum_j d_j/\sqrt{n_j}<\infty .                  \tag{2}
~~~

The end of the note gives an equivalent test using only the same binary experiments. Uniform growth means a lower bound $e^{c n}$ for the number of binary subset sums of the first $n$ powers at every sufficiently large $n$-bit prime and every multiplier of order at least $n$, with an absolute $c>0$.

## The degree cost of the full binary cube

Use the nondecreasing envelope

~~~math
   P(y)=\max\left(150,\sup_\alpha
                    \frac{\ln 2-(\deg\alpha)/y}{\ln M(\alpha)}\right)
                          \qquad(y>0)
~~~

over nontorsion algebraic units, with $M$ denoting Mahler measure. By the [uniform comparison (2)](the-delay-from-restricting-a-coset-collision-to-binary-words.md#an-envelope-for-every-alphabet),

~~~math
           P(D_j/(C\ln n_j))\le U_j\ll j^3                           \tag{3}
~~~

for an absolute $C$. The envelope is bounded exactly under uniform growth. The upper side of the same comparison gives bounded $`U_j`$ under growth. Under failure (3) gives $`U_j\to\infty`$.

At an active index suppress subscripts, put $m=\lfloor(W-1)/r\rfloor$ and write

~~~math
        S=\ln\left|\sum_{i=0}^{m-1}\{0,b^i\}\right|,
        \qquad s=S/m .
~~~

Here $m/D\le U\le m/D+1/D$, so $`150D<m\ll D j^3`$. The $r$ residue classes of positions in width $mr$ independently realize the whole Cartesian power of this binary sumset. Its evaluation at each coset member is injective. Indeed two different coefficient vectors cannot agree on all $r$ members by the polynomial degree bound, and if they agreed at one member this would give the required collision before width $W$. Thus $`S\le(\ln p)/r<D\ln 2`$. Pigeonholing gives the indicated short collision. Its irreducible factors after removing the variable have unit endpoints and log measure at most $\ln(1+D)$.

Fix one monic irreducible factor $Q$ vanishing at $b$. The [short relation argument and overlap inequality (4)](the-delay-from-restricting-a-coset-collision-to-binary-words.md#upper-bound-by-splitting-the-overlap) show that $Q$ divides **every** binary difference vanishing there through width $m$. It defines a nontorsion unit of log measure $`H\le S/m<(\ln 2)/150`$ and

~~~math
                   S\ge mH+0.4d .
~~~

For uniqueness, suppose $Q'$ is a distinct monic irreducible factor vanishing at $b$ from any such short collision. The log modulus of their resultant is at most $O(D\ln D)$ by Hadamard on the Vandermonde of the roots of $QQ'$ and integrality of the two nonzero discriminants. Indeed the degree is $O(D)$ and log measure $O(\ln D)$, and the joint discriminant contains the square of the resultant. This contradicts divisibility by $p$.

For sufficiently small $s$, apply the [two-stride degree bound (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at width $m$ and multiplier $b$. Its hypotheses hold since $m=o(n)$ and the order exceeds $m$. Its marked factor is $Q$ by the same joint discriminant argument, now with degree $O(m)$, log measure $O(\ln D)$ and $m\ln m=o(n)$. The log measure of its full polynomial is at least $H$. Therefore

~~~math
          S-mH\gg d s^{-1/3}\ln(1/s)\gg d U^{1/3}\ln U.
~~~

The last inequality uses $s\ll1/U$. When $s$ is bounded below, $U$ is bounded, so the overlap inequality gives the same conclusion. Average this bound with $S-mH\ge0.4d$ to absorb the rounding cost $H$ in replacing $m$ by $DU$. For an absolute $a>0$ this proves

~~~math
        U_j H_j+a z_j\le\ln 2,\qquad z_j=f_j d_j/D_j .                \tag{4}
~~~

Here $`H_j`$ is $H$ at the selected index. In particular $`z_j`$ is bounded.

## Integrating over the actual range of the degree cost

Put $`v_j=\ln U_j`$. By (3), (4) and the trial unit at the active index,

~~~math
   \ln P\left(\frac{D_j}{C\ln n_j}\right)
      \le v_j < v_j+c_0 z_j
      \le \ln P\left(\frac{2D_j}{a f_j}\right)                       \tag{5}
~~~

for an absolute $`c_0>0`$. Indeed the last trial numerator is $`\ln 2-a z_j/2`$, compared to at most $`\ln 2-a z_j`$ in (4). Take $`c_0`$ small enough that $`c_0 z_j\le1`$.

For a real level $t$ in an interval $`I_j=(v_j,v_j+c_0 z_j]`$ let $Y(t)$ be the infimum of the $y>0$ with $\ln P(y)\ge t$. Write $F(t)=t e^{t/3}$. Since $`f_j\asymp F(t)`$ on $`I_j`$, (5) implies

~~~math
              2^{j/2}\ll Y(t)\ll 2^{j/2}j/F(t).                      \tag{6}
~~~

Thus $j\asymp\ln Y(t)$. More precisely the possible indices lie between

~~~math
    2\log_2 Y(t)-2\log_2(2+\ln Y(t)/F(t))-O(1)
         \quad\text{and}\quad 2\log_2 Y(t)+O(1).
~~~

Each such $j$ has $`\ln(2+j/f_j)\asymp\ln(2+\ln Y(t)/F(t))`$. Hence $`\sum_{j:t\in I_j}1/\ln(2+j/f_j)\ll1`$. On the stated separated subsequences even the number of intervals containing $t$ is bounded.

Integrate this overlap bound against $dt/(t(\ln t)^{1+\eta})$ above $\ln151$. On $`I_j`$ the density is comparable to its value at $`v_j`$. The resulting sum is (1). Since $U^{1/3}/(\ln\ln U)^{1+\eta}$ is bounded away from zero for $U\ge150$, we have $`\sum_j d_j/(D_j\ln(2j))<\infty`$. Splitting at any fixed index and then sending it to infinity gives the stated little-oh estimate.

## The outstanding loss and a finite test

Suppose growth fails. Eventually all indices are active and $`U_j\to\infty`$. Testing the unit at $j$ on the lower side of (3) at $j-1$ gives

~~~math
       U_{j-1}H_j\ge\ln 2-O(d_j/\sqrt{n_j}).
~~~

If (2) holds, the error is eventually small. Comparison with (4) yields $`(\ln U_j-\ln U_{j-1})_+\ll d_j/\sqrt{n_j}`$, contradicting divergence after summation. This proves sufficiency. Relative to (1), the missing factor in (2) is, up to constants,

~~~math
       \frac{j\ln(2+j/f_j)(\ln\ln U_j)^{1+\eta}}{U_j^{1/3}} .
~~~

For example when $`U_j\asymp(j/\ln j)^3`$, the factor is of order $(\ln j)(\ln\ln j)^{1+\eta}$. Slower growth can leave a larger loss.

Here is an exact version using no additional cosets. At each cutoff $K$ and every $1\le i\le K$ maximize

~~~math
                U_j(1-d_j/2^{i/2})
~~~

over active $j\le K$, including a constant candidate 150 of degree zero. Denote the maximum by $`V_{i,K}`$ and a selected degree by $`e_{i,K}`$, taking the least degree at ties. Then

~~~math
 \boxed{\displaystyle
    \text{Uniform growth}\quad\Longleftrightarrow\quad
        \sup_K\sum_{i=1}^K e_{i,K}/2^{i/2}<\infty .}                  \tag{7}
~~~

Indeed put $`q=e_{i,K}/2^{i/2}<1`$. Testing the same candidate at $i+1$ gives $`\ln V_{i+1,K}-\ln V_{i,K}\ge(1-2^{-1/2})q`$, also defining $`V_{K+1,K}`$ by the same rule. Summing proves the forward implication.

Under failure $`H_j\to0`$ by (4), so $`d_j\to\infty`$ by finiteness of bounded-degree units of bounded measure. At each fixed $i$ the maximum and degree stabilize as $K\to\infty$ since all sufficiently late candidates have negative scores there. Write $`V_i,e_i`$ for the limits. Then $`V_i\to\infty`$ by testing each fixed active index as $i$ increases. If the right side of (7) holds, every finite partial sum of $`q_i=e_i/2^{i/2}`$ is bounded by that supremum. Eventually $`q_i<1/4`$. Testing the winner at $i$ also at $i-1$ gives $`V_i/V_{i-1}\le(1-q_i)/(1-\sqrt2 q_i)`$, so $`\ln V_i-\ln V_{i-1}\ll q_i`$. Summation gives a contradiction. The uniform bound in (7) remains open.
