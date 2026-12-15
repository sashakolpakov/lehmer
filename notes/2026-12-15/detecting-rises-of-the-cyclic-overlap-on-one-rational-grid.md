# Detecting rises of the cyclic overlap on one rational grid

There is a prescribed grid of rational radices on which a vanishing gap forces many detectable changes of slope. The test at a grid point uses the degree of one algebraic number. A finer grid detects every strict decrease between successive dyadic endpoints and gives an exact cutoff under a uniform bound for the sampled counts.

At an odd prime $p$ take $n=\lceil\log_2p\rceil$, and let $A$ be the subset sums of $1,x,\ldots,x^{n-1}$ with $x$ of order at least $n$. At radix exponent $t$ use $J=2^{\lceil tn\rceil}$, $S=(J-1)A$ and $D=S-S$. Let $F(t)$ be the lower limit over primes of the minimum over these $x$ of $\log_2|D\cap JD|/n$. Write $`h_*`$ for the infimum of $\log_2 M$ over nontorsion algebraic units, and $v=\log_2(1.176280818\ldots)$ for the height of the degree-ten Lehmer number. Define

~~~math
 t_j=2^{-j}/102,\qquad D_j=1/t_{j+1}=204\cdot2^j,\qquad y_j=F(t_j).
~~~

Then $y_0=v$ and $`y_j\downarrow h_*`$. At rational $t>0$, $b(t)=2^{F(t)}$ is a positive real algebraic number computable by a finite search. The finite formula uses sources of degree $d<1/t$ and height $h=\log_2 M\in(0,1)$. Each contributes $\min(1,\max(h,2h+2dt-1))$ and $F$ is the minimum, with the constant one also admitted. [Finite formula, feasibility and degree floor](the-exact-overlap-of-two-digit-blocks-at-fixed-prime-field-radices.md)

## A degree test at a single point

For a rational $t\le t_0$, let $K=\mathbb Q(b(t))$ and set

~~~math
 \kappa(t)=\frac{v_2(|N_{K/\mathbb Q}(b(t))|)}{[K:\mathbb Q]} .
~~~

The normalization lets one evaluate in any larger number field by the norm tower formula. On a flat part $b(t)=M$, a unit, and $\kappa(t)=0$. An affine part gives $b(t)=M^2 2^{2dt-1}$ and $\kappa(t)=2dt-1$, by taking an integer power to clear the denominator. Thus if $1/(2t)$ is not an integer, a flat part and an affine part cannot tie at $t$. Two affine parts tying must have the same $d$, by the valuation, and then also the same height. In this situation the ordinary derivative exists and equals zero on a flat part and $(1+\kappa(t))/t$ on an affine part.

In the shell $(t_{j+1},t_j)$ choose a prime $\ell>D_j$, and sample $t=k/\ell$ strictly inside. As $0<k<\ell$ and $1\le d<D_j$, a nonzero $\kappa(t)=2dk/\ell-1$ has reduced denominator $\ell$. Hence $\ell\mid[K:\mathbb Q]$. On a flat part $M$ lies in the splitting field of its degree-$`d`$ source, whose Galois group is a subgroup of $S_d$. Every prime divisor of $[\mathbb Q(M):\mathbb Q]$ is at most $d$. Consequently

~~~math
        F'(k/\ell)>0
        \quad\Longleftrightarrow\quad
        \ell\mid[\mathbb Q(b(k/\ell)):\mathbb Q].
~~~

## A grid with polynomial denominators

For each $j\ge0$ take $\ell_j$ to be the smallest prime at least $D_j^2(j+2)^4$. Let $N_j$ count the samples $k/\ell_j$ in the shell passing the divisibility test. Then

~~~math
 0\le y_j-y_{j+1}
       \le \frac{(1+y_j)D_j}{\ell_j}\bigl(N_j+D_j/2\bigr).              \tag{1}
~~~

To prove this, retain only the lowest height at each degree. Discard every source dominated in both degree and height by another one. Two remaining sources of degrees $d>d'$ have heights $h<h'$. Once the first source strictly exceeds the second below one, it exceeds $h'$ and is already on its affine part. From then until saturation its slope $2d$ exceeds either slope of the second. Hence the larger degree cannot win again further to the right. While $F\le v$, a winning source therefore contributes at most one rising interval in the shell. All winning sources have $h\le v$ and even degree by Smyth's nonreciprocal bound. There are at most $D_j/2$ such intervals. On them $tF'=1+F-2h\le1+y_j$ and $t\ge1/D_j$. An interval containing $m$ interior points of the grid has length at most $(m+1)/\ell_j$. Integrating the slopes gives (1). [Nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Write $C=9/(4(\ln2)^4)$. If $`h_*=0`$, the grid necessarily satisfies

~~~math
        \limsup_{j\to\infty}\frac{N_j}{D_j\ln^3(j+2)}\ge3C.             \tag{2}
~~~

Indeed the degree floor gives $y_j\ge(C-o(1))(\ln j/j)^3$. If $N_j\le B D_j\ln^3(j+2)$ eventually, sum (1) from $j=J$ to infinity to obtain

~~~math
 h_*\ge y_J-(1+y_J)\sum_{j\ge J}
             \frac{B\ln^3(j+2)+1/2}{(j+2)^4}.                          \tag{3}
~~~

The sum is $(B/3+o(1))(\ln J/J)^3$ for $B>0$, by integral comparison. Taking $`h_*=0`$ and hence $y_J\to0$ proves (2). An effective upper bound with $B<3C$ and a specified onset makes (3) a finite stopping procedure. Evaluate the finite $y_J$ and enclose the elementary sum until the right side is positive. Termination follows from (2) and then $`y_J\to h_*>0`$. In particular, if $N_j=0$ from $j=0$ onward, (1) gives $`h_*\ge v-(1+v)(\zeta(4)-1)/2>\log_2(9/8)`$. The count bound in (2) remains open. [Degree floor and its constant](the-exact-overlap-of-two-digit-blocks-at-fixed-prime-field-radices.md#a-generating-function-with-finite-coefficients-to-compute)

## A finer grid detecting every nonconstant shell

The following mesh is much larger, but its detection is exact for each individual shell. Put $D=D_j$, $L_D=100(D+1)2^{4D}$, and take the smallest prime $\ell$ greater than $2^{2L_D}$. A shell with $y_j>y_{j+1}$ has **more than $\sqrt\ell-1$** positive tests on this grid. A shell with equal endpoints has zero. Consequently an upper bound of $\sqrt\ell-1$ at every shell $j\ge J$ for an explicit $J$ gives $`h_*=y_J`$, realized at degree at most $\lfloor(1-y_J)/(2t_J)\rfloor$.

Here is a separation bound proving the assertion. Include the two rational shell endpoints and all intersections of nonparallel candidate lines in the shell. There are finitely many. Every such number can be written $\log_2 U/a$ with $1\le a\le2D$. For a shell endpoint use $U=2$. For an intersection $U$ is a ratio of two members of the list $2,M,M^2/2$, where the two measures may differ. At every embedding, $1/2<|\sigma M|<2$: the product giving a conjugate of $M$ ranges over a subset of the source roots, and all interior moduli together have product $1/M$ for a unit source. Thus $2^{-6}\le|\sigma U|\le2^6$, and $U$ is a power of two of integer exponent of magnitude at most two times an algebraic unit.

For two distinct endpoints of this list, $s=\log_2 U/a$ and $t=\log_2 V/b$, put $X=U^bV^{-a}=2^{ab(s-t)}$. It belongs to a compositum of at most four measure fields of degrees at most $2^D$: conjugates of a measure are signed products over subsets of the at most $D$ roots. The compositum degree is therefore at most $R=2^{4D}$. The nonzero element $2^{8D}(X-1)$ is an algebraic integer. All its conjugates have modulus at most $2^{32D+1}$. Taking its norm gives

~~~math
      |X-1|\ge 2^{-8D-(32D+1)(R-1)}.
~~~

Also $|X-1|\le ab\ln2\max(1,X)|s-t|$ and $X\le2^{24D}$. These inequalities give $|s-t|\ge2^{-L_D}$. If a shell is nonconstant there is an open affine piece of positive slope between consecutive points of the list. The mesh places at least $\ell 2^{-L_D}-1>\sqrt\ell-1$ samples in that piece. Finally, if all shells from $J$ onward are constant, the finite minimum at $t_J$ attains $`h_*`$, and its affine expression cannot exceed $`h_*`$ there. Rearranging it gives the stated degree bound. The unrestricted upper estimate on the positive tests on this finer grid has yet to be proved.

## Why one point per geometric step can miss the rises

Fix $b>1$, let $\lambda=\ln b$, and take $t=t_0e^{-s}b^{-j}$ with $0\le s<\lambda$. In the coordinate $\ln(t_0/t)$ the total length of the rising intervals is $W\le-\ln(1-v)<0.267$ by integrating $tF'\ge1-F$. Integrating over the phase $s$ the number of samples on rising intervals gives exactly $W$, by partition into consecutive intervals of length $\lambda$. Thus almost every phase has only finitely many rising samples. If $\lambda>W$, a set of phases of length at least $\lambda-W$ has none at any index. For instance $b=4/3$ meets this bound. Breakpoints have measure zero. This conclusion about geometric grids leaves open what happens for a specified rational phase. The polynomial-denominator grid above accommodates increasingly many samples per geometric shell.
