# How closely the score partition counts can follow the modular coefficients

Let $S$ be a finite set of positive odd sizes containing one, or the set $S_0$ of all odd sizes. Write $P_S(x)=\prod_{m\in S}(1+x^m)^{24}$, $Z_n(S)=[x^n]P_S(x)^n$ and $F_S(z)=\sum_{n\ge0}Z_n(S)z^n$. Let $E_{S,p}(X)$ count $0\le n\le X$ for which $Z_n(S)$ differs from $Z_n(S_0)$ modulo $p$.

Let $S_s$ retain the positive odd $m$ for which $`\min_Q 2^{\deg Q}\|Q^{[m]}\|_1\ge e^{sm}`$. Here $Q$ runs over minimal polynomials of nontorsion algebraic units and $Q^{[m]}$ raises their roots to power $m$, preserving multiplicity. Write $h=\inf_Q\ln M(Q)$ and let $\tau$ be the degree-ten Lehmer number. For every fixed $0<s\le\ln\tau$,
~~~math
 \lim_{X\to\infty}\frac{\#\{0\le n\le X:13\nmid Z_n(S_s)\}}{X}
   =
   \begin{cases}
      169/183 & h\ge s,
      \\ 0 & h\lt s.
   \end{cases}                                                       \tag{A}
~~~
On the second branch the numerator is $O_s(X^{1-\delta_s})$ for some $\delta_s>0$. Thus even $X^{1-o(1)}$ nonzero coefficients along one unbounded sequence at one fixed positive threshold would prove the gap. This lower estimate for the actual counts remains open.

## Why one zero coefficient matters

For a finite $S$ put $D=\deg P_S=24\sum_{m\in S}m$. Modulo $13$, each coefficient section has the form $F_S(z)H(x(z))$ for a polynomial $H$ of degree less than $D$, with $z=x/P_S(x)$. Reading a digit $e$ from the least significant end sends $H$ to $\Lambda_e(HP_S^e)$, as proved below. The coefficient indexed by a digit string is the constant term of the final state starting with $H=1$.

Choose $a=\lceil\log_{13}D\rceil$. Reading $a$ zeros sends every $H$ to the constant $H(0)$. Suppose $Z_b(S)=0\bmod13$ at even one index $b$. Read $a$ zeros, then the digits of $b$ least significant first, then another $a$ zeros. The first group leaves a scalar multiple of the initial state. The middle digits give a polynomial with zero constant coefficient. The last group sends it to the zero state, which every subsequent digit preserves.

Write $L$ for the length of this word. Among the integers below $13^k$, the fraction avoiding it in $\lfloor k/L\rfloor$ disjoint blocks is $(1-13^{-L})^{\lfloor k/L\rfloor}$. Padding with leading zeros preserves the output. Thus there are $O_S(X^{1-\delta})$ nonzero coefficients through $X$, with $\delta=-\ln(1-13^{-L})/(L\ln13)>0$ for this witness. For any finite $S$, either all its coefficients are nonzero modulo $13$ or their nonzero count has this power saving.

For $S_0$ the modular equation and its three-dimensional matrices give the exact nonzero density $169/183$. They also give $Z_{30}(S_0)=0\bmod13$. The digits of $30$ in reading order are $4,2$. After $4$ the vector is $(4,7,7)$, and the first row at $2$ is $(12,7,1)$, with dot product $104=0\bmod13$. [Full coefficient distribution and matrices](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

Every $S_s$ with $0<s\le\ln12/29$ retains all odd sizes through $29$ since every candidate has degree at least two and powered coefficient norm at least three. A monic unit polynomial of norm two has only torsion roots. Consequently its count at $30$ agrees with the full count. The same prefix survives throughout $0<s\le\ln\tau$. A polynomial witnessing an omission there would have $M(Q)<\tau$, by $`\|Q^{[m]}\|_1\ge M(Q)^m`$. The known low-degree minima and Smyth's nonreciprocal bound then give $\deg Q>54$, while $2^{54}>\tau^{29}$ excludes such a witness at $m\le29$. Only the extension of the elementary threshold range uses these degree results. All odd sizes survive when $h\ge s$. When $h<s$, one polynomial with log measure below $s$ excludes every sufficiently large size. These alternatives and the common zero prove (A). [Minimal Mahler measures, Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For any finite odd selector, even without this prefix, the raw discrepancy $E_{S,13}(X)$ has lower density at least $14/183$. If all finite-selector coefficients are nonzero, each full-selector zero is a discrepancy. Otherwise the finite-selector coefficients vanish with density one and the discrepancy density equals $169/183$.

There is also a test using Abel means. Set $\zeta=\exp(2\pi i/13)$. For $1\le b\le12$ the radial limit of $(1-r)\sum_{n\ge0}r^n\zeta^{bZ_n(S_s)}$ as $r\uparrow1$ is $-1/2196$ if $h\ge s$ and $1$ otherwise. On the full branch each nonzero residue has density $169/2196$, and the residue zero has density $168/2196$. On the finite branch the zero residue has density one. The Cesàro limits follow by summing the character on these residues. Abel summation gives the same radial limits for this bounded sequence.

## Four residues for the original Euler product at powers of thirteen

Set $q=e^{2\pi i\tau}$ and $V_S(q)=q^{-1}\prod_{m\in S}(1-q^m)^{24}=q^{-1}P_S(-q)$. For the full selector this is the level-two modular function $\Delta(\tau)/\Delta(2\tau)$ by the product for the discriminant. Its ordinary Fourier coefficients satisfy
~~~math
                [q^{13^k}]V_{S_0}(q)\equiv 6\cdot8^{k-1}-3
                              \pmod{13}\qquad(k\ge1).                   \tag{B}
~~~
In order these residues repeat $3,6,4,1$. On the finite branch the corresponding coefficients of $V_S$ are all zero once $13^k+1>D$. Thus proving nonvanishing modulo $13$ at infinitely many of just these prime powers, at one fixed positive threshold, would exclude a first omission. This criterion for the original product does not require a low-degree census. [Level-two modular unit](../2026-12-17/the-first-missing-odd-score-from-the-value-at-one-cm-point.md#the-full-modular-product-has-value-eight)

To prove (B) put $N=13^k$. Frobenius gives $P_S(x)^{N+1}=P_S(x^N)P_S(x)$ in characteristic thirteen. Since $[x]P_S=24$ for every selector and $N+1$ is even,
~~~math
              Z_{N+1}(S)\equiv [q^N]V_S+24^2\pmod{13}.
~~~
For $S_0$, the digits of $N+1$ in reading order are $1$, followed by $k-1$ zeros and then $1$. The first digit gives the vector $(11,8,5)$. During each zero digit the first coordinate stays $11$ and the second changes by $v\mapsto7\cdot11+8v$. Hence after $k-1$ zeros the second coordinate is $6\cdot8^{k-1}-11$ in the field. The last digit has first row $(7,1,0)$, giving output $1+6\cdot8^{k-1}$. Subtracting $24^2\equiv4$ proves (B). These computations use only the fixed three-dimensional modular representation. [Coefficient matrices](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

There is also a sparse test solely in the positive counts. The digits $4,2$ of $30$ give $(0,8,6)$. On vectors with first coordinate zero, the zero-digit matrix acts as multiplication by $8$. Appending $a$ zeros and one final digit $1$ yields
~~~math
                Z_{13^{a+2}+30}(S_0)\equiv 8^{a+1}\pmod{13}
                           \qquad(a\ge0).
~~~
For finite $S$ with $Z_{30}(S)\equiv0$, the corresponding polynomial state after the first two digits has zero constant term. Once $13^a\ge D$, the following zeros kill that state. The same sparse count therefore vanishes modulo $13$ for every such $a$.

## A bound with a varying prime

Put $Y=\ln X/\ln\ln X$ and let $p_X$ be the least prime congruent to one modulo four with $p_X\ge Y$. There is an absolute $c>0$ such that for every finite $S$, with $D=24\sum_{m\in S}m$, at all sufficiently large $X$,
~~~math
                 E_{S,p_X}(X)\ \ge\ \frac{cX}{D}
                           \left(\frac{\ln\ln X}{\ln X}\right)^3 .       \tag{1}
~~~
The modulus depends only on $X$. For $S=S_0$ the count is zero.

## How far one must go in each residue class

Fix a prime $p=4t+1\ge13$. Put $A(z)=\sum_{i=0}^t\binom ti^2(64z)^i$, $F_0=F_{S_0}\bmod p$ and $G=F_0/A$. Then $(1-64z)^t F_0^{2t}=A$, and the field of $F_0$ over $\overline{\mathbb F}_p(z)$ has genus $(t-1)^2$. For $0\le e<p$ write $\Lambda_e(\sum_n u_n z^n)=\sum_n u_{pn+e}z^n$. Every iterated section of $F_0$ has the form $JG$ with $J$ a polynomial of degree at most $t$. Each nonzero such state has at least $p-2$ nonzero immediate sections. [Genus formula and section bounds](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#many-disagreements-at-each-large-scale)

For finite $S$ put $P=P_S\bmod p$, $z=x/P(x)$ and let $x=x(z)$ be the inverse at zero. Every iterated section of $F_S\bmod p$ has the form $U=F_S(z)H(x(z))$ modulo $p$ for a polynomial $H$ of degree less than $D$. Indeed $F_S=P/(P-xP')$ gives $`F_S\,dz/z=dx/x`$. Substitution in the coefficient residue gives
~~~math
                  [z^n]\,F_S(z)H(x(z))=[x^n]\,H(x)P(x)^n .
~~~
Starting with $H=1$, the next state at digit $e$ uses $H_e=\Lambda_e(HP^e)$ in the variable $x$, by factoring out $P^{pn}=P(x^p)^n$ in this coefficient formula. Its degree stays below $D$ since $\deg(HP^e)<(e+1)D\le pD$. Thus $U$ is rational in $x$, regular at zero, and of degree less than $2D$ as a rational map.

Every nonzero full state $JG$ satisfies the equation
~~~math
             (1-64z)^t A(z)^{2t-1} U^{2t}-J(z)^{2t}=0 .                \tag{2}
~~~
No finite-selector state satisfies it. Each root differs from $JG$ by a constant $`2t`$th root of unity over the algebraic closure. Its field therefore has positive genus. Every intermediate field in the rational field $\overline{\mathbb F}_p(x)$ has genus zero by Lüroth's theorem.

Substitute a finite-selector state and $z=x/P(x)$ into the left side of (2). The resulting rational function is nonzero. Equation (2) has degrees at most $2t^2$ in $z$ and $2t$ in $U$. Clearing denominators gives a numerator of degree at most $(2t^2+4t)D$ and a denominator nonzero at zero. A disagreement between the two states must occur at an index below
~~~math
                            B=1+(2t^2+4t)D .
~~~
Agreement modulo $z^B$ would imply divisibility of the numerator by $x^B$ since $z=x+O(x^2)$. The same $B$ works after arbitrarily many sections.

After $r$ sections at least $(p-2)^r$ residue classes modulo $p^r$ have nonzero full state. In each such class some coefficient differs at an index below $Bp^r$. Taking the largest $r\ge0$ for which $Bp^r\le X$ gives, for every $X\ge B$,
~~~math
                  E_{S,p}(X)\ \ge
                     \ \left(\frac{X}{pB}\right)^{\ln(p-2)/\ln p}.        \tag{3}
~~~
Even the coefficients at indices $1\bmod p^r$ distinguish the two cases for each fixed $r\ge1$. Their full section has nonzero constant coefficient $Z_1=24\bmod p$ and generates the positive-genus field. Agreement apart from finitely many indices in this progression would make the full section the sum of a polynomial and a function rational in $x$. Hence there are infinitely many disagreements in that progression.

## Choosing the modulus and applying the bound to the first drop

The prime number theorem for the fixed progression $1\bmod4$ gives $Y\le p_X\le2Y$ for all sufficiently large $X$. Hence $p_X\ln p_X\gg\ln X$, $1-\ln(p_X-2)/\ln p_X\ll1/\ln X$ and $p_XB\ll D Y^3$. For each finite $S$ we eventually have $X\ge p_XB$. Raising $X/(p_XB)$ to the exponent in (3) then loses at most an absolute constant factor. This proves (1). [Prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html)

For the score selector at a fixed $s>0$, let $M$ be the first omitted odd size, if it exists. A polynomial of degree $d$ and log Mahler measure $h_0$ witnessing that omission satisfies $d\ln2+Mh_0<sM$. At width $m\ge2M$ the log score of that same polynomial is at most $2d\ln2+mh_0<sm$. Thus $D\le24M^2$ since all retained odd sizes are below $2M$. One may replace $D$ by $24M^2$ in (1). At any one fixed positive threshold, it would therefore suffice to show, along one unbounded sequence,
~~~math
                    E_{S,p_X}(X)
                       =o\!\left(X\left(\frac{\ln\ln X}{\ln X}\right)^3\right).
~~~
This coefficient upper bound for the actual minimizing polynomials remains open. With the fixed modulus $13$, (3) instead requires $o(X^{\ln(11)/\ln(13)})$ discrepancies along such a sequence. [Definition of the arithmetic selector](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md)
