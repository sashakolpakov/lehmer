# One Abel sum for two binary counts and two determinant tests

## A finite signed product at each scale

For $i\ge1$ put $N=2^i$. Take the least number $`C_i`$ of distinct subset sums of $1,x,\ldots,x^{N-1}$ among the $N$-bit primes $p$ and the multipliers $x$ of order at least $N$ modulo $p$. Set

~~~math
       R_i=\frac{N}{\min(N,68\lceil\log_2 C_i\rceil)} .
~~~

For $j\ge2$ put $J=2^j$, $K=j^2 J^2$, and

~~~math
      z_j=\frac{J}{J-\mathrm i},\qquad
      D_j=(J^2+1)^{K+1},\qquad
      a_{ji}=D_j\,\Re((1-z_j)z_j^i).
~~~

Here $\mathrm i^2=-1$. The weights $`a_{ji}`$ are integers of both signs. Consider the single inequality

~~~math
          \boxed{\displaystyle
               \prod_{i=1}^{K} R_i^{a_{ji}}\le B^{D_j}.}              \tag{1}
~~~

**Theorem.** An absolute lower bound $C\ge e^{\epsilon n}$, for some fixed $\epsilon>0$, on the number $C$ of binary sums of the first $n$ powers at **every** sufficiently large $n$-bit prime and **every** multiplier of order at least $n$ is equivalent to (1) holding at every sufficiently large $j$ for one integer $B\ge1$. One can clear all denominators. The multiplier, prime and count used for each $`R_i`$ have no dependence on the other indices.

More precisely let $`U_j`$ be the log of the product divided by $`D_j`$ and $`b_j=\lfloor 2^j/j\rfloor`$. Under failure of uniform growth we have

~~~math
        R_i\to\infty,\qquad
        \boxed{\displaystyle
        \limsup_{j\to\infty}\frac{U_j}{\ln R_{b_j}}\ge\frac12.}         \tag{2}
~~~

Thus for any fixed $`\eta<1/2`$ even a bound $`U_j\le O(1)+\eta\ln R_{b_j}`$ would suffice. Proving such a bound remains open. In the other direction, under growth $`U_j`$ tends to the same finite limit as $`\ln R_i`$.

The points $`z_j`$ lie on the circle of diameter $[0,1]$. The scale of a phase turn is proportional to $J$, whereas the decay length is proportional to $J^2$. A pointwise bound on the absolute weights in (1) loses a factor of order $J$. The proof uses the double-angle identity at **successive sampled points** to limit cancellation. Compare the earlier [odd-frequency test](../2026-12-21/a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#one-integer-per-length), which has a sharp terminal cutoff.

## Four interchangeable inputs

The theorem holds for any of the following rational choices of $`R_i`$, even if one switches at each $i$.

**1.** Use the $N$-bit test above.

**2.** Keep the same count length $N$, taking $N^3$-bit primes and requiring order at least $N^3$.

**3.** At $N$-bit primes take the largest integer $m\ge51N$ for which some $x$ of order at least $2N^2$, some $\xi\ne0$ and some integral matrix of side $m$ satisfy

~~~math
          A_{ab}\equiv\xi x^{a+b}\pmod p,\quad 0\le a,b\lt m,
          \qquad \det(p^2I_m+256AA^{\mathsf T})\lt p^{2m+1}.
~~~

Put $`R_i=m/(51N)`$, using $`R_i=1`$ if there is no such $m$.

**4.** In the third test require $A$ to be Hankel.

In the last two tests one can stop at the first width with no violation. Deleting the last row and column only decreases the normalized determinant by the sum of squared minors. Finiteness of the stopping width follows from the bound below and each width requires only finitely many entries.

Write $\tau=(\ln 2)/68$, and let $`h_D`$ be the least log Mahler measure among nontorsion units of degree at most $D$. Put

~~~math
        V_0=0,\qquad V_i=\ln\frac{\tau}{\min(\tau,h_{2^i})},
                  \qquad L_i=\ln R_i .
~~~

We will prove the **unconditional** comparison

~~~math
 \begin{gathered}
       V_{i-l(i)}-O(i^{-4})\le L_i\le V_i,\qquad
              l(i)=\lceil 8\log_2 i\rceil,\qquad i\text{ large},
       \\ \sum_{i\le y}|V_i-L_i|\ll 1+\ln^2(2y) \qquad(y\ge1).           \tag{3}
 \end{gathered}
~~~

The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`h_{2^i}\gg(\ln i/i)^3`$, so $`V_i\le3\ln i-3\ln\ln i+O(1)`$ for $i\ge3$. The second line follows from the first by monotonicity and telescoping with the maximum lag up to $y$. The [unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives $`V_i\to\infty`$ exactly when uniform growth fails.

### Upper bounds on the four ratios

If the first or second ratio exceeds one, $`\ln C_i\le N\tau`$. The [one-in-sixty-eight theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) applies in both prime ranges and gives $`\ln C_i\ge N h_N`$. Rounding preserves the desired inequality $`L_i\le V_i`$.

For the determinant tests the [integer matrix bound (6)](an-integer-matrix-test-for-growth-on-prime-cycles.md#a-bound-at-a-variable-price) gives $`m h_N<3(\ln p)/4`$. Since $51\tau=3(\ln2)/4$, this again yields $`L_i\le V_i`$. The coefficient 256 in the test permits the same upper bound with no additive term.

### Lower bounds on all four ratios

If $`V_{i-l(i)}=0`$ there is nothing to prove. Otherwise take a unit with log measure $`H=h_{2^{i-l(i)}}<\tau`$ and degree $d\le N/i^8$. At both bit lengths there are reducing primes with order at least the square of the bit length times two. Indeed use the [large order reduction argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with bit length $n=N$ or $N^3$. The log discriminant cost is $O(d\ln(2d))=o(n)$, so the degree-one prime count there gives at least $2^{n-o(n)}$ primes. The product of the norms of the first $2n^2$ powers minus one has log magnitude $O(d n^2+Hn^4)$ and excludes only polynomially many primes.

By [norm packing](one-prescribed-width-for-the-tauberian-rank-test.md#the-costs-at-one-width) the log count before reduction is at most $NH+O(d\ln N)$. Reduction can only decrease it. After rounding the first two ratios are at least $\tau/(H+O(i^{-7}))$ with a nonnegative error in the denominator. Since $H\gg i^{-3}$ this gives (3).

At a reducing $N$-bit prime put $P=\ln p$ and take

~~~math
                 m=\left\lfloor\frac{3P/4-N/i^5}{H}\right\rfloor .
~~~

Then $m\ll Ni^3$. The [trace construction (4)](a-sharp-determinant-threshold-for-products-of-two-power-lists.md#constructing-a-lift-of-small-rank) gives an integer Hankel lift with

~~~math
  \tfrac12\ln\det(I_m+256 AA^{\mathsf T}/p^2)
        \le (2mH-P)_++O(d\ln(2md))\lt P/2 .
~~~

Indeed the error is $O(N/i^7)$. Thus $`R_i\ge m/(51N)`$ even when $`m<51N`$, by the default value. Since $P=N\ln2+O(1)$, this proves $`R_i\ge(\tau/H)(1-O(i^{-5}))`$ in the last two tests. This completes (3).

## Abelian comparison and a Tauberian converse

For $`|z|<1`$ set

~~~math
       A_L(z)=(1-z)\sum_{i\ge1}L_i z^i,\qquad
       A_V(z)=\sum_{i\ge1}(V_i-V_{i-1})z^i .
~~~

By (3) and summation by parts,

~~~math
   |A_L(z)-A_V(z)|\ll
          |1-z|\left(1+\ln^2\frac{2}{1-|z|}\right).                  \tag{4}
~~~

Indeed $`(1-z)\sum V_i z^i=A_V(z)`$ and averaging the partial sums in (3) with geometric weights gives the bound. This error tends to zero both radially and at $`z_j`$. At $`z_j`$ we can also truncate at $K$ with error $o(1)$ since $`|z_j|\le\exp(-1/(4J^2))`$ and $`L_i=O(\ln(2i))`$. Consequently

~~~math
                     U_j=\Re A_V(z_j)+o(1).                           \tag{5}
~~~

If $`V_i`$ is bounded then its nonnegative increments sum to the limit. Dominated convergence proves the asserted Abelian direction, with the common limit given by (3).

For the **radial converse**, write $`D(x)=A_L(e^{-1/x})`$. For $\alpha\ge0$ the following are equivalent.

* $D(2x)+D(3x)-2D(x)\to\alpha\ln6$.
* For every $t>0$, $`L_{\lfloor tx\rfloor}-L_{\lfloor x\rfloor}\to\alpha\ln t`$.
* For every $t>0$, $`V_{\lfloor tx\rfloor}-V_{\lfloor x\rfloor}\to\alpha\ln t`$.

In these cases $`D(x)=L_{\lfloor x\rfloor}-\alpha\gamma+o(1)`$, with Euler's constant $\gamma$. Indeed (4) and the [positive Abel sum theorem](the-constant-term-in-the-abel-sum-of-ordinary-losses.md#one-window-and-the-individual-rates) applied to the increments of $V$ prove equivalence of the first and third conditions and the constant term for $V$. Under the third, (3) squeezes $`V_i-L_i`$ to zero by comparing $i-l(i)$ first with $\lfloor (1-\epsilon)i\rfloor$ and then sending $\epsilon$ to zero. Under the second, use $`L_i\le V_i\le L_{\lfloor(1+\epsilon)i\rfloor}+o(1)`$ instead. No monotonicity of $L$ is required.

There is also a complex analytic consequence. With $`L_0=0`$ the difference

~~~math
     \sum_{i\ge1}\frac{(L_i-L_{i-1})-(V_i-V_{i-1})}{i^s}
~~~

originally absolutely convergent for $\Re s>0$, extends holomorphically to $\Re s>-1$ and vanishes at zero. Indeed rewrite it as $`\sum_{i\ge1}(L_i-V_i)(i^{-s}-(i+1)^{-s})`$. The bound (3) gives locally uniform absolute convergence there by grouping in dyadic intervals. This transfers singular behavior at zero without assuming that either individual series continues.

## Cancellation at successive points on the circle

Assume $`V_i\to\infty`$. Write $`\delta_i=V_i-V_{i-1}\ge0`$. Uniformly for each $j$ one can replace $`\Re z_j^i`$ in (5) by

~~~math
           e^{-i/(2J^2)}\cos(i/J).                                   \tag{6}
~~~

Here $i$ in (6) is the integer index. Indeed $`\arg z_j=1/J+O(J^{-3})`$ and $`\ln|z_j|=-1/(2J^2)+O(J^{-4})`$. Up through $K$, the error per term is $O(j^2/J)$, against total mass $O(j)$. Both tails beyond $K$ are $o(1)$ by the exponential factors and $`\delta_i\ll\ln(2i)`$.

Fix a positive integer $k$. Compare $j,j+1,\ldots,j+k-1$ and use the common cutoffs

~~~math
                 a=b_{j+k},\qquad c=(j+k)^2 4^{j+k}.
~~~

All indices $i\le a$ contribute $`(1-o(1))V_a`$ at each sample, since $a/J\to0$. Indices above $c$ contribute $o(1)$. At any intermediate $i$, write $`u_h=\cos(i/(2^hJ))`$ and $`w_h=\exp(-i/(2\cdot4^hJ^2))`$ for $`0\le h<k`$. For $h\ge1$,

~~~math
             2u_h+u_{h-1}+3/2=2(u_h+1/2)^2\ge0.
~~~

Summing on any terminal interval shows $`\sum_{h=l}^{k-1}u_h\ge-(k-l)/2-2`$ by bounding the endpoints. As $`0\le w_0\le\cdots\le w_{k-1}\le1`$, the weighted sum is a nonnegative combination of these terminal sums with total weight at most one. Thus

~~~math
   \frac1k\sum_{h=0}^{k-1} U_{j+h}
        \ge (1-o(1))V_a-(1/2+2/k)(V_c-V_a)-o(1).                    \tag{7}
~~~

For every fixed $\epsilon>0$ there are arbitrarily large $j$ with $`V_c\le(2+\epsilon)V_a`$. Otherwise iterate $`j'=2j+2k+\lceil 5\log_2(j+k)\rceil`$, for which $`b_{j'+k}\ge c`$ eventually. The ratio $`V_a/j`$ would grow geometrically from any large start, contradicting $`V_a=O(j)`$. At these $j$ one sample is at least the right side of (7) and $`L_{b_{j+h}}\le V_a`$ for all samples. First take the upper limit, then let $\epsilon$ decrease to zero and $k$ increase. This proves (2).

## How often must the bound fail

There is a density version of (2). Still assuming failure, fix $B\ge1$ and $`0\le\eta<1/2`$. Call $j$ good if $`U_j\le\ln B+\eta L_{b_j}`$. Then

~~~math
     \boxed{\displaystyle
       \limsup_{Y\to\infty}\frac1{\ln Y}
          \sum_{\substack{2\le j\le Y\\j\ {\rm good}}}\frac1j
             \le \frac{\ln2}{\ln(3-2\eta)}.}                         \tag{8}
~~~

Thus even **upper logarithmic density** strictly above $\ln2/\ln3$ for (1) at any fixed $B$ would prove uniform growth. No boundedness is required at the remaining samples.

Keep the cutoffs $a,c$ in (7) and let $`g_j`$ count the good samples in that block of $k$ consecutive indices. A run of $r$ consecutive cosines has sum at least $-(r+1)/2$. For $r\ge2$ sum the double-angle identity over adjacent pairs. The two endpoint terms have coefficients two and one after completing to three times the sum, so the total lower bound is $(-3(r-1)/2-3)/3$. For $r=1$ the bound is immediate. On any terminal interval in the block, the good samples split into at most $`k-g_j+1`$ runs of total length at most $`g_j`$. The sum over those good samples is therefore at least $-(k+1)/2$. The same holds with the increasing weights of (6).

Summing only at good samples and using $`L_{b_{j+h}}\le V_a`$ gives

~~~math
        g_j(\ln B+\eta V_a)
          \ge g_j(1-o(1))V_a-\tfrac{k+1}2(V_c-V_a)-o(1).
~~~

For any fixed $\epsilon>0$ set $`f(t)=\ln(1+V_{b_{\lfloor t\rfloor}})`$ for $t\ge 4$. At large $t$ with $j=\lfloor t\rfloor$, we have $`b_{\lfloor(2+\epsilon)t\rfloor}\ge c`$. Since $`V_a\to\infty`$, taking logs and applying concavity between $`g_j=0`$ and $`g_j=k`$ gives

~~~math
      f((2+\epsilon)t)-f(t)\ge
           \frac{g_j}{k}\ln\left(1+\frac{2k(1-\eta)}{k+1}\right)-o(1).
~~~

Integrate against $dt/t$ from $4$ to $Y$. The left side telescopes to at most $`\ln(2+\epsilon)\ln Y+O_\epsilon(1)`$ since $0\le f(t)\le\ln t+O(1)$. The integral of $`g_{\lfloor t\rfloor}/k`$ differs from the harmonic sum in (8) by $`O_k(1)`$, by summing over the $k$ shifts and using $\ln(1+1/j)=1/j+O(j^{-2})$. Divide by $\ln Y$, take the upper limit and let $k\to\infty$ and $\epsilon\downarrow0$. This proves (8).

## One choice in a growing interval is enough

One can weaken (1) further. Put $`g(j)=\lfloor\log_4(\ln j\ln\ln j)\rfloor`$ for large $j$. It suffices that for every sufficiently large $j$, **one** index in $[j,j+g(j)]$ satisfies (1) with the same fixed $B$. The index can depend arbitrarily on $j$.

Suppose instead that growth fails. Take such an index $t$, then use the hypothesis again starting at $t+1$ to get $`t<s\le t+1+g(t+1)`$. Put $d=s-t$, $`a=b_j`$, $c=(j+3g(j))^2 4^{j+3g(j)}$. We have $4^d\le 8\ln j\ln\ln j$ for large $j$. Below $a$ inclusive each sample contributes $`V_a-O(1)`$ by (6), since $`V_a=O(j)`$ and the phase is at most $1/j$. Above $c$ both tails are $o(1)$. At an intermediate index the two unweighted cosines have the form $\cos v,\cos(2^d v)$. If $v$ is farther than $\pi/2^{d+1}$ from every odd multiple of $\pi$, then $1+\cos v\ge 1/(2\cdot4^d)$ by the chord bound for sine. Otherwise $\cos(2^d v)\ge0$. Multiplying each cosine by any weight in $[0,1]$ therefore gives a sum at least $-2+1/(2\cdot4^d)$. With $`u_j=1/(16\ln j\ln\ln j)`$ it follows that

~~~math
      2\ln B\ge U_t+U_s
          \ge 2V_a-(2-u_j)(V_c-V_a)-O(1).
~~~

Thus $`V_c\ge(2+u_j/2)V_a-O_B(1)`$. Subtracting a large fixed constant $`C_B`$ from both $V$ values absorbs the additive error,

~~~math
        V_c-C_B\ge (2+u_j/2)(V_a-C_B).
~~~

Iterate $`j'=2j+6g(j)+\lceil 5\log_2 j\rceil`$, so that $`b_{j'}\ge c`$ eventually. Starting sufficiently late with $`V_{b_j}>C_B`$, the quantity $`(V_{b_j}-C_B)/j`$ increases at each step by a factor at least $`1+u_j/8`$. The product diverges because $\ln j$ grows at most linearly in the step number and the series of $1/(n\ln n)$ diverges. This contradicts $`V_{b_j}=O(j)`$.

In particular under failure, for each fixed $B$ there are arbitrarily late intervals of this growing length on which **every** signed product exceeds $`B^{D_t}`$ at its respective index $t$. The outstanding positive bound concerns the actual arithmetic inputs. The comparison with a monotone sequence alone permits unbounded growth of $`V_i`$.
