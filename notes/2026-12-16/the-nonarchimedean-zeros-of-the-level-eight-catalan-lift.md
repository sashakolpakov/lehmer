# The nonarchimedean zeros of the level-eight Catalan lift

A finite first drop gives exactly one $`\mathbb Q_2`$-rational zero in the shell $`|W|_2=2`$, irrespective of how long the degree-ten benchmark persists. Every nonzero zero of a finite candidate has a nonintegral elliptic $`j`$-invariant at some odd place. In particular none of these zeros is a CM point.

Use the established characteristic-zero lift on $`X_1(8)`$, with the involution $`V\mapsto1-V`$ and $`W=V(1-V)`$. Let $`J`$ be the first dyadic index at which the unrestricted Graeffe score falls strictly below the degree-ten benchmark. Persistence gives $`\mathcal B=V`$. For finite $`J`$, the known prefix gives $`J\ge3`$. Put $`N=2^J-2`$ and $`C_j=\binom{2j}{j}/(j+1)`$. Then the continued series is $`\mathcal B=WQ_N(W)`$, where

~~~math
                  Q_N(W)=\sum_{j=0}^N C_j W^j .
~~~

Thus the norm of $`\mathcal B`$ from $`X_1(8)`$ to $`X_0(8)`$ is $`W`$ under persistence and $`W^2Q_N(W)^2`$ after a finite drop. Statements about individual zero coordinates below count distinct $`W`$-values before doubling their multiplicities in this norm. [Level-eight lift and the involution](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)

## All the factors over the dyadic field

Normalize $`v_2(2)=1`$. In the Newton polygon of $`Q_N`$, the ordinate of the coefficient at $`j`$ is $`s_2(j+1)-1`$, where $`s_2`$ counts binary ones. This follows from the factorial valuation formula. The horizontal side runs from $`j=0`$ to $`j=2^{J-1}-1`$. Its right endpoint is the first of the successive points with

~~~math
                     j+1=2^J-2^a,\qquad a=J-1,J-2,\ldots,0 .
~~~

Their ordinates are $`J-a-1`$. Between consecutive displayed points write $`j+1=2^J-2^a+b`$ with $`0<b<2^{a-1}`$. Its digit sum is $`J-a+s_2(b)\ge J-a+1`$, so it lies above the segment joining the endpoints. These segments have strictly increasing slopes, with successive horizontal lengths $`2^{J-2},2^{J-3},\ldots,1`$ and vertical rise one. Consequently, for each $`0\le h\le J-2`$ there are exactly $`2^h`$ roots with

~~~math
                              v_2(W)=-1/2^h .
~~~

They form a single irreducible factor of degree $`2^h`$ over $`\mathbb Q_2`$. Indeed a root of this valuation has local ramification index divisible by $`2^h`$, while the entire side has length $`2^h`$. Its root field is totally ramified. In particular the last side contributes the unique root in the shell $`|W|_2=2`$, and its coordinate belongs to $`\mathbb Q_2`$.

The remaining $`2^{J-1}-1`$ roots have valuation zero. Over $`\mathbb F_2`$, $`WQ_N(W)`$ reduces to $`\sum_{h=0}^{J-1}W^{2^h}`$. This polynomial has derivative one. Adding its square to itself gives $`W^{2^J}+W`$, so its roots are precisely the trace-zero elements of $`\mathbb F_{2^J}`$. Each nonzero one lifts uniquely by Hensel's lemma in the unramified extension with that residue field. Frobenius orbits of the nonzero trace-zero elements therefore give all unit factors of $`Q_N`$ over $`\mathbb Q_2`$. There is one rational unit root when $`J`$ is even and none when $`J`$ is odd. The persistent lift can vanish only above $`W=0`$.

## Complex zeros and complex multiplication

Every complex root of $`Q_N`$ satisfies $`1/4<|W|<1/2`$. For the inner bound, the positive coefficients of $`Q_N(z/4)`$ decrease strictly starting at the constant term. Multiplication by $`1-z`$ leaves constant one and negative coefficients whose absolute values sum to one. This excludes zeros for $`|z|<1`$. On $`|z|=1`$ equality in the triangle inequality would require $`z=1`$ because the linear coefficient is nonzero, and $`Q_N(1/4)>0`$.

For the outer bound take $`A_j=C_j/2^j`$. On $`|W|=1/2`$ the leading term of $`(1-3W)Q_N`$ has modulus $`3A_N/2`$. The sum of the bounds on the remaining terms is $`1+\sum_{j=1}^N|A_j-3A_{j-1}/2|`$. At $`N=6`$ the leading term strictly dominates, as seen from

~~~math
       (1-3W)Q_6(W)=1-2W-W^2-W^3-W^4+6W^6-396W^7 .
~~~

The margin increases by $`A_{N+1}/2`$ at each subsequent step since $`C_{N+1}/C_N=(4N+2)/(N+2)\ge3`$ for $`N\ge4`$. Rouché's theorem gives the outer bound for all $`N\ge6`$. Moreover every zero is nonreal. Positive real inputs have positive value, and at $`W=-s<0`$ use the Catalan moment formula

~~~math
 C_j=(2\pi)^{-1}\int_0^4 t^j\sqrt{(4-t)/t}\,dt .
~~~

It follows by the beta integral. Since $`N`$ is even the geometric sum inside the resulting integral is $`(1+(st)^{N+1})/(1+st)>0`$.

All roots are simple, also by an elementary characteristic-zero calculation. The Catalan recurrence gives

~~~math
 W(1-4W)Q_N'(W)+(1-2W)Q_N(W)=1-KW^{N+1},\qquad
            K=(4N+2)C_N=\frac{2(2N+1)!}{N!(N+1)!}.
~~~

A prime $`\ell`$ with $`N+1<\ell<2N+2`$ exists by Bertrand's postulate. It divides $`K`$ exactly once. Thus $`Y^{N+1}-K`$ is Eisenstein at $`\ell`$. The reciprocal of a multiple root would be a root of this irreducible polynomial of degree $`N+1`$, although it already satisfies the reversal of $`Q_N`$, a polynomial of degree $`N`$.

For the attached elliptic curve use the Legendre coordinate $`L=\lambda(2z)=16W(1-4W)`$ and $`j(2z)=256(1-L+L^2)^3/(L^2(1-L)^2)`$. Our roots avoid the cusp values $`L=0,1,\infty`$. At any odd place with $`v(W)<0`$ one has $`v(L)=2v(W)`$, so $`v(j(2z))=2v(L)=4v(W)<0`$. If instead $`W`$ were integral at all odd places, then $`2W`$ would be an algebraic integer. Indeed every conjugate at two satisfies $`v_2(W)\ge-1`$ by the Newton polygon. But all complex conjugates satisfy $`|2W|<1`$, making the absolute value of its nonzero integral norm strictly less than one. Hence every root has a bad odd place, as asserted. A CM elliptic curve has algebraically integral $`j`$, and isogeny preserves CM. [Legendre parameter at level eight](the-first-drop-along-a-chain-of-two-isogenous-elliptic-curves.md#the-scores-and-the-argument) · [The Legendre formula](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40) · [Integrality of CM invariants](https://math.mit.edu/classes/18.783/2023/LectureNotes20.pdf)

The nonintegral dyadic roots nevertheless have positive valuation of the same $`j`$-invariant at two. On the side $`v_2(W)=-2^{-h}`$, $`1-4W`$ is a unit, $`v_2(L)=4-2^{-h}>0`$ and $`v_2(j(2z))=2^{1-h}`$. In particular the isolated rational zero has $`v_2(j(2z))=2`$. Excluding that zero for the unrestricted minimizing scores would prove persistence. The modular lift and these zero calculations allow both outcomes.

## A single center for all the zeros in the outer dyadic shell

Write $`W_J`$ for the unique zero of $`Q_N`$ with $`v_2(W_J)=-1`$, and put $`v_J=1/(2W_J)`$. There is a fixed $`v_*\in\mathbb Z_2^\times`$ such that, for $`W_*=1/(2v_*)`$ and every $`J\ge3`$,

~~~math
 v_2(v_J-v_*)=J,\qquad v_2(W_J-W_*)=J-1,\qquad
 v_2\big(W_*Q_{2^J-2}(W_*)\big)=2J-2^J .                             \tag{1}
~~~

For $`K>J`$ one also has $`v_2(W_K-W_J)=J-1`$. In the persistent case the continued lift is $`V`$, and $`V(1-V)=W_*`$ forces $`v_2(V)=-1/2`$ for either root of its quadratic equation at this coordinate. Thus these valuations distinguish the two possible continuations at one fixed coordinate.

Reverse $`Q_N`$ by writing $`Q_N(W)=C_N W^N R_J(v)`$ with $`v=1/(2W)`$. Its coefficient of $`v^k`$ for $`0\le k\le N`$ is $`2^k C_{N-k}/C_N=b_k(N)`$, where

~~~math
 b_k(z)=\prod_{i=0}^{k-1}\frac{z+1-i}{2z-2i-1},\qquad
 R_\infty(v)=\sum_{k\ge0}b_k(-2)v^k,\qquad
 b_k(-2)=\frac{k!}{5\cdot7\cdots(2k+3)}.
~~~

Both empty products are one. The formula follows from the consecutive Catalan ratio. Since $`v_2(b_k(-2))=v_2(k!)\to\infty`$, the series converges on $`\mathbb Z_2`$. It reduces to $`1+v`$ modulo two. Its linear coefficient is a unit and all its coefficients of degrees at least two are even. In particular its difference quotient on two distinct integral arguments is a unit. The unique lift of its simple residue zero, by Hensel's lemma, defines $`v_*`$.

The congruence which locates each finite zero is coefficientwise:

~~~math
       R_J(v)-R_\infty(v)\equiv 2^J(v+v^2+v^3)\pmod{2^{J+1}}.           \tag{2}
~~~

Indeed every denominator in $`b_k`$ is odd on $`\mathbb Z_2`$. Expanding the factors at $`z=-2`$ to first order gives $`b_k(N)-b_k(-2)\equiv 2^J b_k'(-2)\pmod{2^{J+1}}`$. Modulo two the denominator is the constant one. The numerator has $`\lfloor k/2\rfloor`$ factors vanishing at $`z=-2\bmod2`$. For $`k=0`$ its derivative is zero, for $`k=1,2,3`$ its derivative there is one, and from $`k=4`$ onward there are at least two vanishing factors. This accounts for every coefficient through $`N`$. In the remaining tail $`v_2(k!)\ge v_2((2^J-1)!)=2^J-1-J\ge J+1`$, including the smallest case $`J=3`$. This proves (2).

The finite series has the same simple residue zero and unit difference quotients. At the odd argument $`v_*`$, the three monomials on the right of (2) sum to a unit. Hence $`v_2(R_J(v_*))=J=v_2(v_J-v_*)`$. Taking reciprocals yields the two distance formulas for the $`W`$-coordinates. Finally $`v_2(C_N)=s_2(N+1)-1=J-1`$, so $`WQ_N(W)=C_N W^{N+1}R_J(v)`$ gives the last assertion in (1).

## Transcendence of the center

Both $`v_*`$ and $`W_*`$ are transcendental over $`\mathbb Q`$, although they belong to $`\mathbb Q_2`$. To see this, the recurrence $`(2k+3)b_k(-2)=k b_{k-1}(-2)`$ for $`k\ge1`$ yields

~~~math
      (2v-v^2)R_\infty'(v)+(3-v)R_\infty(v)=3,\qquad R_\infty(0)=1.
~~~

Set $`v=-s^2/(2(1+s))`$. As a formal series at $`s=0`$ one obtains

~~~math
 R_\infty\left(\frac{-s^2}{2(1+s)}\right)
       =\frac{6(1+s)}{s^3}\big((2+s)\log(1+s)-2s\big).               \tag{3}
~~~

Indeed the equation for the composite $`H`$ is $`s(s+2)H'+(6+s^2/(1+s))H=6`$. The right side of (3) has removable value one and satisfies this equation by differentiation. The multiplier on each new coefficient of degree $`k`$ in the differential equation is $`2k+6`$, so the regular formal solution is unique over $`\mathbb Q`$.

Now choose a root $`s\in\mathbb C_2`$ of $`s^2+2v_*s+2v_*=0`$. This equation is Eisenstein at two, so $`v_2(s)=1/2`$. The identity (3) remains valid there. The logarithm converges because $`v_2(s)>0`$. On the left, expanding $`(1+s)^{-k}`$ introduces only integral coefficients. At $`v_2(s)=1/2`$, every term in the $`k`$th summand of the resulting double series has valuation at least $`v_2(k!)`$, with the valuation tending to infinity along the expansion at each fixed $`k`$. This justifies evaluation of the formal composition and rearrangement at that radius.

At the zero $`v_*`$, equation (3) gives $`\log(1+s)=2s/(2+s)`$, a nonzero value of valuation one. Put $`r=1+s`$. Then $`v_2(r^2-1)=1`$ and $`v_2(r^2+1)\ge1`$, so $`v_2(r^4-1)\ge2`$. Consequently $`r^4=\exp_2(4\log r)`$ by the logarithm product law and inversion on the exponential disk. If $`v_*`$ were algebraic over $`\mathbb Q`$, then $`s,r`$ and $`4\log r=8s/(2+s)`$ would be algebraic. The exponent has valuation three. Mahler's $`2`$-adic Hermite–Lindemann theorem makes its exponential transcendental, contradicting algebraicity of $`r^4`$. The conclusion for $`W_*`$ follows by inversion. [Nesterenko, *Mahler and Transcendence*, §2.4, Theorem 4](https://ems.press/content/book-chapter-files/27396#page=8)

This also describes every fixed algebraic odd input $`v\in\mathbb Z_2^\times`$. Let $`h=v_2(v-v_*)`$, finite by transcendence. For $`J\ne h`$ the distance formula in (1) gives $`v_2(v-v_J)=\min(h,J)`$. The unit difference quotient gives the same valuation for $`R_J(v)`$. In particular at $`W=1/(2v)`$ and all $`J>h`$ with $`J\ge3`$,

~~~math
                        v_2(WQ_{2^J-2}(W))=J-2^J+h.
~~~

Only $`v_*`$ gives the valuation $`2J-2^J`$ for every sufficiently large $`J`$. Whether the unrestricted score series realizes a finite candidate remains open.

## Two coordinates on the elliptic fiber with lambda equal to minus eight

There is also an exact reading at the rational coordinate $`W=1/2`$. Here $`v=1`$. In $`R_\infty(1)`$ the terms of degrees zero through three are $`1,1,2,2`$ modulo four, and all later terms vanish modulo four. By (2), $`v_2(R_J(1))=1`$ for every $`J\ge3`$. It follows that

~~~math
 v_2\big(\mathcal B(1/2)\big)=
 \begin{cases}
 -1/2,&J=\infty,\\[2pt]
 J+1-2^J,&3\le J<\infty .
 \end{cases}
~~~

Indeed the persistent values are $`(1\pm i)/2`$, and the finite value is $`C_N 2^{-(N+1)}R_J(1)`$. Both $`W=1/2`$ and $`W=-1/4`$ have $`\lambda(2z)=-8`$, hence $`j(2z)=4\cdot73^3/81`$. At the second coordinate the negative real nome determines the limiting complex Fourier growth rate for a late drop. Thus the dyadic valuation and the complex radius calculation concern the same elliptic fiber. Evaluating the actual lift there from the minimizing polynomials, independently of the choice of branch, remains open. [Fourier growth and the limiting nome](the-fourier-growth-of-the-logarithmic-derivative-at-a-first-drop.md#the-limiting-exponential-rate-of-late-drops)

## The total odd denominator of the elliptic invariants

For each odd prime $`\ell`$, count the $`N`$ roots $`W`$ of $`Q_N`$ in $`\overline{\mathbb Q}_\ell`$ with multiplicity. Write $`j_W=256(1-L+L^2)^3/(L^2(1-L)^2)`$ for $`L=16W(1-4W)`$, and normalize $`|\ell|_\ell=1/\ell`$. Let $`\mathop{\mathrm{odd}}(b)`$ denote the odd part of a positive integer and $`\mathop{\mathrm{num}}(u)`$ the numerator of a positive rational in lowest terms. The combined denominator contribution at the odd primes is

~~~math
\begin{aligned}
 H_{\rm odd}(N)
   &=\sum_{\ell\ {\rm odd\ prime}}\ \sum_{Q_N(W)=0}\max(0,\ln|j_W|_\ell) \\[2pt]
   &=4\ln\mathop{\mathrm{odd}}(C_N)
     +2\ln\mathop{\mathrm{num}}(Q_N(1/4))
     +4\ln\mathop{\mathrm{num}}(Q_N(1/8)).
\end{aligned}
~~~

Indeed $`Q_N(0)=1`$ forces every root to have $`|W|_\ell\ge1`$. At $`|W|_\ell>1`$ the invariant has $`|j_W|_\ell=|W|_\ell^4`$. The root product gives $`\sum_{|W|_\ell>1}\ln|W|_\ell=v_\ell(C_N)\ln\ell`$. At a unit root the only positive contributions come from $`|W-1/4|_\ell<1`$ or $`|W-1/8|_\ell<1`$. The disks are disjoint, and the pole orders there are two and four, since $`1-L=(1-8W)^2`$. For either center $`a`$, factor $`Q_N(a)=C_N\prod_W(a-W)`$. The roots of absolute value greater than one cancel the leading coefficient in its valuation. The roots inside the disk therefore contribute $`v_\ell(Q_N(a))\ln\ell`$ before multiplication by the pole order. Summing over the odd primes gives the formula, since the reduced numerators at both centers are odd, as verified below.

For $`b=2,3`$ the summand with $`j=N-k`$ in $`2^{bN}Q_N(2^{-b})`$ has valuation $`J-1+bk-s_2(k)`$. Here $`N+1-k=2^J-1-k`$ has digit sum $`J-s_2(k)`$. The unique minimum occurs at $`k=0`$, giving valuation $`J-1`$ and reduced denominator $`2^{bN-J+1}`$. Since $`1\le Q_N(2^{-b})\le\sum_{j\ge0}C_j/4^j=2`$, its log numerator is $`(bN-J+1)\ln2+O(1)`$. Finally $`v_2(C_N)=J-1`$ and the Catalan asymptotic gives $`\ln C_N=N\ln4+O(\ln N)`$. Hence

~~~math
                    H_{\rm odd}(N)=24N\ln2+O(\ln N).
~~~

A Borcherds product description of a positive power of the actual norm with interior divisor supported on Heegner points would exclude these non-CM zeros and prove persistence. [Divisor criterion for the norm](the-fourier-growth-of-the-logarithmic-derivative-at-a-first-drop.md)
