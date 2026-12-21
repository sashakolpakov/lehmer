# An upper bound for the Abel average in terms of the first degree

## An estimate at finite periods

Write $d_L$ for the least degree of a nontorsion algebraic unit of log measure below $u=(\ln 2)/L$, or infinity if there is none. For integers $L\ge68$ take the [finite coefficients and generating series](one-abel-average-of-finite-deletion-counts.md#finite-coefficients) $a_L(t)$ and $B_L(x)$, using any

~~~math
                                 R_t\ge2^{t^3}.
~~~

The larger periods let us obtain the following uniform bound. The dichotomy for the Abel average itself also holds with $R_t=t^3$.

**Theorem.** There are absolute constants $c,C>0$ such that

~~~math
   \boxed{\displaystyle
         a_L(t)\le C\left(e^{-ct/L}+e^{-c d_L}\right).}               \tag{1}
~~~

Use $e^{-\infty}=0$. In particular for $0<x<1$,

~~~math
      (1-x)B_L(x)\le C'\left(L(1-x)+e^{-c d_L}\right).               \tag{2}
~~~

If a single summand in the maximum defining $a_L(t)$ is at least $\epsilon>0$ with $t\ge C_1 L\ln(2/\epsilon)$ for a sufficiently large absolute $C_1$, there is a unit below the cutoff of degree at most $C_2\ln(2/\epsilon)$.

The second term of (2) is very small as $L$ increases. By the [Dobrowolski bound](https://arxiv.org/pdf/1211.3110#page=2), for some absolute $c_0>0$ and sufficiently large $L$,

~~~math
 \limsup_{x\uparrow1}(1-x)B_L(x)
       \le\exp\big(-\exp(c_0 L^{1/3}\ln L)\big).                     \tag{3}
~~~

Indeed finite $d_L$ must grow unboundedly with $L$ by finiteness at bounded degree and measure. For large such $d_L$ the lower bound for the log measure gives $\ln d_L\gg L^{1/3}\ln\ln d_L$. First this implies $\ln d_L\gg L^{1/3}$ and then $\ln d_L\gg L^{1/3}\ln L$.

## From the determinant to the average

It suffices to work at $t\ge L$ with $t$ larger than an absolute constant. The remaining cases follow by increasing $C$ since $a_L(t)\le1$. Put $m=r-t$, $b=\ln|G|$, $\Delta=\ln(|G|/|Y|)$ and $A=tb/r-\Delta$. The size window is

~~~math
       ru/2\le b\le (r-\lceil r^{2/3}\rceil)u .
~~~

We will justify below that at these periods, in any failure of coverage, the [estimate with two zero margins](removing-the-logarithmic-loss-at-fixed-frequencies.md#the-estimate) holds uniformly over $k\le t^{1/4}$. More precisely it gives a monic integer polynomial $F$ of degree at most $d<t/4$ with unit constant term, a nontorsion factor, $0<h=\ln M(F)<u$, and

~~~math
      \Delta\le th-d/4+C_3 k^2,\qquad
                 b\ge rh-O(t\ln r).                                  \tag{4}
~~~

Then $d\ge d_L$ and $t(b/r-h)\ge-1$ for large $t$, so $A\ge d/4-C_4 k^2$. It follows that

~~~math
   -\ln\left(\frac{2^{-k^3}}{1+e^A}\right)
        \ge k^3\ln2+\max(0,A)\ge c d.                               \tag{5}
~~~

For coverage the same left side is at least $tb/r\ge tu/2$. Taking maxima and averaging proves (1), and applying (5) to a single input gives the degree assertion. Summing the geometric series proves (2).

## Making the period bound uniform

We detail the estimates involving passage to large $r$ in the proof with two zero margins. The constants in what follows are absolute. Each bound is used only with $r\ge2^{t^3}$, $68\le L\le t$ and $2\le k\le t^{1/4}$.

### The size window

The [comparison (6) in the cyclic norm](removing-the-logarithmic-loss-at-fixed-frequencies.md#comparing-the-same-span-in-the-cyclic-norm) gives codimensions less than $t/4$ throughout the required widths. Indeed $k^2\ln(2t)=o(t)$ and $(b+2k)/(r-1)\le(\ln2)/68+o(1)$. The last equal pair gives the same shifts of $F$ at width $j\ge m-d$. The cyclic filter $B=D(S)$ has all singular values at least $c'/r$ by the [grid estimate in (11)](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#why-a-fixed-gap-forces-coverage). Thus in the comparison giving (7) of the proof with two margins the complementary $\ell=r-j+d\le 2t$ singular values cost $O(t\ln r)$ in the logarithm. We get

~~~math
        b\ge\ln|G/F(T)G|\ge(j-d)h-O(t\ln r).
~~~

The size window implies $h<u$ since $r^{2/3}u\gg r^{2/3}/t$ dominates $t\ln r$. This proves the second inequality in (4). The same monicity, constant term and nontorsion arguments apply.

### A short inverse for the complementary matrix

In the [localization proof (5)](the-actual-deletion-loss-at-fixed-frequencies.md#localization-by-the-complementary-determinant) use $F_\eta=F+\eta$, with $|\eta|\le1$ and $F_\eta(S)$ invertible. For a unit vector $y$ of length $\ell$, write $Q_y$ for its coefficient polynomial. Let $Z_\eta$ be the matrix there with $F_\eta$ in place of $F$. We have

~~~math
     \|Z_\eta y\|_2
        \ge\frac{\|D Q_y\|_2}{\|F_\eta\|_1}
        \ge\frac{(1+\ell)^{-k}}{2^{d+1}+1}
        \ge \exp(-O(t)).                                              \tag{6}
~~~

On polynomials the norms are coefficient norms. The first inequality follows by discrete Parseval since $\deg(D Q_y)<r$. For the second, recover $Q_y$ by multiplying $D Q_y$ by the Taylor series of $1/D$ truncated at degree $\ell-1$ and discarding higher terms. The sum of absolute coefficients in that truncation is at most $(1+\ell)^k$ by expansion of the geometric series. Also $`\|F\|_1\le 2^d M(F)`$ by factoring $F$.

As $V_{r-j}\le4^{r-j}$ and $\ell\le2t$, using (6) for all but the largest singular value costs at most $\exp(O(t^2))$ in the complementary determinant. The [constant mode argument](the-actual-deletion-loss-at-fixed-frequencies.md#the-constant-mode) would bound the cyclic projected determinant by $\exp(O(t^2))r^{-1/2}$ if $F(1)=0$. This contradicts its lower bound $32^d$. Thus we may take $\eta=0$. With $\kappa$ the log kernel order in that proof, (4) there now gives

~~~math
          \kappa\le O(t^2),\qquad
          |D(z)|\le \exp(O(t^2))\sqrt r\,|F(z)|
                                     \qquad (z^r=1).                 \tag{7}
~~~

In particular $e^\kappa<r$, so the full quotient is recovered as before. At the grid point nearest a neutral root of multiplicity $e$, $|F(z)|\le 3^t(\pi/r)^e$. Since $|D(z)|\ge c'/r$, (7) excludes $e\ge2$. For $e=1$ the distance from this root to some frequency is at most $\exp(O(t^2))/\sqrt r$. Indeed every factor except the nearest slot in $D$ has size at least $c''/k$ by grid separation, which costs only $\exp(O(k\ln k))$ when dividing.

### Separating the roots

The squarefree part of the product of $F$ with its reciprocal is monic up to sign with integer coefficients, degree at most $2t$, and all roots of modulus at most $e^u<2$. Its nonzero integer discriminant has modulus at least one. Bounding all but one distance in its Vandermonde product by four shows that distinct roots are separated by at least $\exp(-O(t^2))$. It follows that the neutral roots found in (7) use different slots and are separated by at least an absolute constant times $1/k$. Also each root $\gamma$ off the circle satisfies

~~~math
                      |\ln|\gamma||\ge \exp(-O(t^2)) ,
~~~

by comparing it with $1/\overline\gamma$. This makes the error in the [resultant bound (8)](removing-the-logarithmic-loss-at-fixed-frequencies.md#the-polynomial-and-the-neutral-roots) at most $O(t\exp(-r\exp(-O(t^2))))$.

### The minor with two margins

In the [proof of (10)](removing-the-logarithmic-loss-at-fixed-frequencies.md#the-finite-convolution-determinant) divide each unstable row by $y^{p-q}$ as there. The leading term of the selected minor after scaling has absolute value at least $\exp(-O(t^4))$. Indeed the two confluent Vandermonde determinants are products of at most $O(t^2)$ differences of distinct roots, and $|D_k|\ge1/3$ for large $t$.

Each other term in the determinant expansion assigns an unstable row to the left, where only exponents $O(t)$ occur. The scaling on that entry gains a factor at most $\exp(-c_5 r\exp(-C_5 t^2))$ by the radial bound and $p-q\ge r/2$. Apart from that gain, all scaled entries have size at most $\exp(O(t\ln r))$, using derivative orders at most $t$, exponents at most $p-1$ and $`\|D\|_1\le4`$. Thus the total error from the other terms is at most

~~~math
                \exp\big(O(t^2\ln r)-c_5 r\exp(-C_5 t^2)\big).
~~~

This is negligible relative to the leading term uniformly for $r\ge2^{t^3}$. The product estimate across the circle and the margin volumes use only the established separation by a constant times $1/k$ and absolute constants. This verifies (4) and completes the proof of (1).

The [Abel criterion](one-abel-average-of-finite-deletion-counts.md#what-the-abel-average-detects) requires a zero lower limit for a **fixed** $L$. Equation (3) controls the different limit as $L$ increases. It still permits a positive lower limit at every fixed $L$.
