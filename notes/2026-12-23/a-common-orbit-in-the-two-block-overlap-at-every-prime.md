# A common orbit in the two-block overlap at every prime

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $x$ have order at least $n$ modulo $p$. Use the ordinary subset sums and their two-block overlap

~~~math
  A_t=\sum_{i=0}^{t-1}\{0,x^i\},\qquad S_t=\ln|A_t|,\qquad s=S_n/n,
  \qquad D=(A_n-A_n)\cap x^{-n}(A_n-A_n),\qquad b=\ln|D|.
~~~

Define the set of starts whose **entire orbit segment** stays in the overlap, and the union of shifted copies, by

~~~math
          I_l=\bigcap_{i=0}^l x^{-i}D,\qquad
          U_l=\bigcup_{i=0}^l x^i D .
~~~

## No assumed speed of decay

**Theorem.** Uniformly as $s\to0$ we have $b\to\infty$ and $`b\sim 2S_n-S_{2n}`$. For every integer $0\le l\le n/2$ with $ls=O(b)$,

~~~math
 \boxed{\begin{aligned}
        \ln|I_l| &\ge (b-2ls)_+-o(b),
        \\ \ln|rU_l+A_l| &\le b+2ls+o(b).
 \end{aligned}}                                                       \tag{1}
~~~

Here $r$ is any positive integer with $\ln(2r)=o(\ln(1/s))$, including every fixed $r$. The notation $`rU_l`$ denotes the sum of $r$ copies. Both conclusions concern the original multiplier at the original prime.

In particular if $l=\lfloor b/\sqrt s\rfloor$, then $l/b\to\infty$ and

~~~math
             \ln|I_l|\sim \ln|rU_l|\sim b .
~~~

Thus a sufficient bound for uniform exponential growth is to rule out these long segments with nearly full log count and such small sumsets. For instance it would suffice to bound $l$ by $`C\ln|D|`$ whenever $b\ge1$, $l\le n/2$, $`|I_l|\ge|D|^{0.99}`$ and $`|U_l+U_l|\le|D|^{1.01}`$. That bound remains open.

**A sharper conclusion.** If in addition

~~~math
               b=o(S_n),\qquad 4S_n-S_{4n}=O(b),                      \tag{2}
~~~

the coefficient two in **both** lines of (1) can be replaced by one. In particular for each fixed $`0<\epsilon<1`$ a single nonzero $y$ and all its shifts through $\lfloor(1-\epsilon)b/s\rfloor$ lie in $D$. For each such shift $i$ the two pairs $(x^i y,0)$ and $(0,y)$ collide in the map $(a,c)\mapsto a+x^ic$ on $D^2$.

At the [leading constant for the ordinary count](the-first-injective-shift-of-ordinary-subset-sum-differences.md#a-threshold-in-one-prime-cycle), (2) holds. Indeed the same lower and upper counts used there in (5) hold at $4n$ as well, since $d\ln(4n)+4nH=o(n)$. The upper bound for a single intersection there now gives

~~~math
        \ln|I_l|=(b-ls)_++o(b),\qquad
        \max\{l:I_l\ne\{0\}\}\sim b/s.                                \tag{3}
~~~

Here the log count holds at all $l\ge0$ by nesting. The maximum assertion uses actual injectivity just beyond $b/s$.

## A volume estimate in the original prime cycle

We give the details of passage to a modular kernel since extra modular collisions at the later widths are allowed. For $n/2\le t\le 4n$ let $`\Lambda_t`$ be the integer kernel of evaluation at $x$ in $`\mathbb F_p`$. Use the largest-rank minimizer $`M_t(u)`$ for

~~~math
       B_u(t)=\min_{M\subseteq\Lambda_t}
                       ((t-\mathop{\mathrm{rank}}M)u+\ln\det M),
                \qquad u=\ln\sqrt 2 .
~~~

Take $`F_t`$ to be the primitive positive-leading gcd of its rows, $`f_t=\deg F_t`$, $`H_t=\ln M(F_t)`$ the log Mahler measure and $`X_t=S_t-tH_t`$. Since $`S_n/2\le S_t\le4S_n`$, the log rates $`\ln(t/S_t)`$ and $\ln(1/s)$ differ by $O(1)$ uniformly. We need the following estimates.

~~~math
 \begin{aligned}
       &0\lt H_t\le S_t/t,\qquad 1\le f_t\ll X_t/\ln(1/s),
       \\ &\ln|a A_v|\le S_t+(v-t)H_t+o(X_t)+f_t\ln(a+1)
          \qquad(t\le v\le 8n,\ a\ge1).
 \end{aligned}                                                        \tag{4}
~~~

The errors here are uniform for integer widths and all positive integers $a$. Also $`H_t`$ is nonincreasing by padding minimizers and divisibility of the gcds.

We use [the two-block volume argument, equations (3)–(5) and (22)–(25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Its stated version uses a nontorsion unit. Here are the changes to its proof.

* The [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`B_u(j)\le48S_j=o(n)`$ for $j\le4n$ by subadditivity. Every minimizer through these widths at threshold at most $u$ is saturated in the integer lattice. It is primitive in the modular kernel, so the index in its saturation divides $p$ and is at most its determinant, which is less than $p$. The same determinant bound after [adjoining shifts to reach the full gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) is $`\exp(B_u(t)+u k)`$, with $`k=t-\mathop{\mathrm{rank}} M_t(u)=o(n)`$. The saturation still consists of relations since its index is prime to $p$. Thus $`F_t(x)=0`$. Its log measure is $o(1)$ by orthogonalizing in order of increasing leading position and using Jensen, since the rank is $t-o(t)$. Both endpoints are used by padding a relation from the half width. Hence $`F_t`$ is monic with unit constant coefficient.
* To exclude a cyclotomic factor vanishing at $x$, its index would have to be at least $n$, since $x$ raised to that index is one. The rows of $`M_{\lfloor n/2\rfloor}(u)`$ would vanish at the corresponding complex root by nesting. This contradicts the [cycle determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) since their rank is $\lfloor n/2\rfloor-o(n)$ and their log determinant is $o(n)$. Thus $`H_t>0`$. The same argument at threshold $`\sigma=10^6 S_t/t`$ uses a shorter width $\lfloor n/4\rfloor$ with nonzero minimizer. Its rank is at least $`\lfloor n/4\rfloor-48S_t/\sigma`$, still of order $n$. The shifted determinant test there uses $2t\sigma=o(n)$. These checks justify using [the earlier entropy estimate (1)](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md) at the new width. Its length-zero case gives the codimension estimate and the first line of (4) by nesting. The comparisons with the determinant excess follow from the full gcd argument just cited. The initial nonzero width at any fixed small threshold is $o(n)$ by the binary comparison.
* In the short suffix argument, equation (6) of the volume proof, average over the $p$ characters, with multiplication by $x^m$ permuting them. Fourier inversion of the discrete Gaussian gives exactly the mass of $`\Lambda_m`$. All shorter minimizers are saturated as above. The polynomial $Q$ obtained at the repeated codimension vanishes at $x$ and is divisible by $`F_t`$. In the rounding argument the signs and bits give affinely equivalent readings since $p$ is odd.
* For either polynomial $`R=Q,F_t`$, let $`P_j`$ be orthogonal projection off the span of its fitting coefficient shifts, using orthonormal coordinates. The kernel on integer vectors consists exactly of the fitting multiples by monic division. They belong to $`\Lambda_j`$. Consequently $`P_j\mathbb Z^j/P_j\Lambda_j`$ is the original group, so the projected class used in (11) of the volume proof is determined by the reading. The kernel on projecting $`P_t^Q\Lambda_t`$ onto $`P_t^{F_t}\Lambda_t`$ consists of the projections by $`P_t^Q`$ of the fitting multiples of $`F_t`$. This proves the same fiber identity as in (15). The quotient volumes now use full-rank lattices.

With $`F_t`$ fixed, write $`D_j^F`$ for the log covolume of its lattice of fitting multiples at width $j$ and $`V_j^F`$ for the volume of the projected unit cube modulo the projected kernel. The preceding steps give $`S_t=D_t^F+\ln V_t^F+o(X_t)`$. For $v\ge t$, the map from the first $t$ columns at width $v$ carries the projected kernel at $t$ into that at $v$ by padding. Thus the covering in (22) of the volume proof works on these tori. The ordinary volume and determinant comparisons in (23)–(24) only involve $`F_t`$. They give

~~~math
              D_v^F+\ln V_v^F
                       \le D_t^F+\ln V_t^F+(v-t)H_t+o(X_t)
                           \qquad(t\le v\le 8n).
~~~

Counting distinct readings with coordinates from zero to $a$ by the same disjoint projected cells as in (5) of that proof costs at most $`f_t\ln(a+1)`$ more. This proves (4). No preservation of the binary partition by an algebraic lift has been assumed at any width.

## Two overlapping representations

Put $`L=2S_n-S_{2n}`$. By (4) at $t=n$,

~~~math
                        L\ge X_n-o(X_n).
~~~

In particular $L\to\infty$ by the first line of (4). Also $L\le b$, by taking a largest fiber of the map $(c,d)\mapsto c+x^nd$ on $`A_n^2`$ and subtracting one pair from it. The differences of second entries are distinct and belong to $D$.

Let $`Z=rU_l+A_l`$. Each $z\in Z$ has a representation on $[-n,l)$ and a representation on $[0,n+l)$, with integer coefficients of absolute value at most $r+1$. In fact a summand $x^i y$ with $y\in D$ can be written both on $[i-n,i)$ and on $[i,i+n)$. After multiplication by $x^n$ choose for each $z$ a pair $`c_z,d_z`$ with

~~~math
              c_z=x^n z=x^n d_z,\qquad
              c_z,d_z\in(r+1)(A_{n+l}-A_{n+l}).
~~~

For each $`w\in A_{2n+l}`$ choose once a decomposition $`w=a_w+x^n b_w`$ with $`a_w,b_w\in A_{n+l}`$, possible by covering the positions with these two intervals. The map

~~~math
                 (z,w)\longmapsto (c_z+a_w,\ b_w-d_z)
~~~

is injective. Taking the same shifted total recovers $w$, then its chosen pair and $z$. Since $`-A_{n+l}`$ is a translate of $`A_{n+l}`$, (4) gives

~~~math
 \begin{aligned}
    \ln|Z|
       &\le 2\ln|(2r+3)A_{n+l}|-S_{2n+l}
       \\ &\le L+2lH_n-(S_{2n+l}-S_{2n})+o(X_n).
 \end{aligned} \tag{5}
~~~

The term $`f_n\ln(2r+4)`$ is $`o(X_n)`$ by the stated condition on $r$. Taking $l=0$ and $r=1$ gives $`b\le L+o(X_n)`$ and hence $b\sim L$. Use $`H_n\le s`$ and monotonicity to get the second line of (1).

## A gap that works for every shift at once

Take $t=n-l$. Use two length-$`t`$ blocks with a gap of length $l$ and count $a+x^n c$ for $`a,c\in A_t`$. The number of possible values is at most $`|A_{2n-l}|`$. Subtract one pair from a largest fiber. Each distinct second-coordinate difference $y$ is representable both on $[0,n-l)$ and on $[-n,-l)$, with coefficients of absolute value at most one. After **any** shift from zero through $l$, the first representation stays inside $[0,n)$ and the second stays inside $[-n,0)$. Thus

~~~math
       \ln|I_l|\ge 2S_{n-l}-S_{2n-l}
              =L-2(S_n-S_{n-l})+(S_{2n}-S_{2n-l}).                    \tag{6}
~~~

By nesting, $`X_t\le S_n-tH_n\le X_n+ls=O(b)`$. Now (4) yields

~~~math
           S_n\le S_t+lH_t+o(b)\le(n/t)S_t+o(b).
~~~

Consequently $`S_n-S_t\le ls+o(b)`$. This proves the first line of (1), using $`0\in I_l`$. For the stated choice $l=\lfloor b/\sqrt s\rfloor$, the condition $l\le n/2$ holds eventually since $`b\sim L\le S_n`$. Also $`D\subseteq rU_l`$.

## Recovering one copy of the increment

Assume (2), so that $l=o(n)$. At every integer $2n\le t\le3n$ we have $`X_t=O(b)`$. Indeed (4) first at $n$ and then at $t$ yields

~~~math
 \begin{aligned}
     S_t&\le ts+o(b),
     \\ 4S_n-O(b)\le S_{4n}
           &\le (4n/t)S_t-(4n/t-1)X_t+o(X_t).
 \end{aligned}
~~~

Since $4n/t-1\ge1/3$, the assertion follows. In particular $`\ln|2A_t|-S_t=o(b)`$ uniformly on this interval.

For $k\le t$ there is an elementary comparison

~~~math
                 S_{t+l}-S_t
                     \le S_{k+l}-S_k+\ln|2A_t|-S_t .                 \tag{7}
~~~

Indeed choose one representation of each element of $`A_t+x^tA_l`$, add a freely chosen element of $`x^{t-k}A_k`$ to the first coordinate and subtract it from the second. The sum recovers the chosen pair. The new first entries are in $`2A_t`$ and the new second entries in a translate of $`x^{t-k}A_{k+l}`$.

Average (7) over $2n\le t\le 3n$. The sum of the left sides is at least $`l(S_{3n}-S_{2n+l})`$ by cancellation. Here $`S_{3n}\ge S_{4n}-S_n\ge3S_n-O(b)`$ and $`S_{2n+l}\le (2n+l)s+o(b)`$. The average is therefore at least $ls-o(b)$ because $ls=O(b)$ and $l=o(n)$. Taking $k=2n-l$ and $k=2n$ proves

~~~math
              S_{2n}-S_{2n-l}\ge ls-o(b),\qquad
              S_{2n+l}-S_{2n}\ge ls-o(b).
~~~

Substitution into (5) and (6) proves the sharper conclusion.
