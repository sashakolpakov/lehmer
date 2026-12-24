# The first collision and the last missing residue in one prime cycle

## One alphabet and two lengths

For each integer $k\ge2$ take

~~~math
                n=k^8,\qquad B=2^{k^7}.
~~~

Use $n$-bit primes $p$ and elements $x$ of order at least $n$ in $`\mathbb F_p^\times`$. Count

~~~math
    N_m(p,x)=\left|\sum_{i=0}^{m-1}\sum_{j=0}^{k^7-1}\{0,2^jx^i\}\right|
        =\left|\sum_{i=0}^{m-1}\{0,x^i,2x^i,\ldots,(B-1)x^i\}\right|.
~~~

These are ordinary subset sums of the labeled cells of a rectangle in the prime cycle. Reading each column in binary gives digits from zero through $B-1$. Start at $`N_0=1`$. At each input record the **last incomplete length** $m\le n^2$ with $`N_m<p`$. Choose an input maximizing that length, write $`m_k`$ for its length and set

~~~math
   U_k=\frac{m_k}{n\ln2}.
~~~

The cutoff $n^2$ is inactive for all sufficiently large $k$. At the chosen input record also the **last injective length**

~~~math
        r_k=\max\{m:N_m=B^m\}.
~~~

We have $`0\le r_k<k`$ since $B^k=2^n>p$. Define the nonnegative rational number

~~~math
          c_k=\frac{r_k}{k-r_k}.
~~~

Any ties may be settled separately at each $k$.

**Theorem.** Uniformly for $D\ge A$ as $A$ tends to infinity,

~~~math
 \boxed{\displaystyle
    \sum_{k=A}^D\frac{c_k}{k}
          =\ln\frac{U_{D+1}}{U_A}
                    + O\left(\frac{(\ln A)^6}{A}\right).}            \tag{1}
~~~

Thus the following are equivalent.

1. There is an absolute $c>0$ such that ordinary binary subset sums have size at least $e^{cN}$ at every sufficiently large $N$-bit prime and every multiplier of order at least $N$.
2. The series $`\sum_{k\ge2}c_k/k`$ converges.
3. The Abel sums $`\sum_{k\ge2}c_k z^k/k`$ stay bounded as $z\uparrow1$.
4. At the **dyadic indices alone** the series $`\sum_{t\ge1} c_{2^t}/(1+c_{2^t})`$ converges. Its terms are just $`r_{2^t}/2^t`$.

In particular for the last test it suffices that at the selected inputs one has $`r_{2^t}\ll 2^t/(t(\ln t)^{1+\epsilon})`$ for some fixed $\epsilon>0$ at all large $t$. We cannot yet prove convergence. Unconditionally,

~~~math
  \sum_{k=2}^D\frac{c_k}{k}\le3\ln\ln D+O(1),\qquad
  \sum_{k\ge2}\frac{c_k}{k}z^k
       \le3\ln\ln\frac1{1-z}+O(1)\qquad(z\uparrow1).                 \tag{2}
~~~

The full theorem still holds if selection is restricted to

~~~math
             2^{\lfloor n/2\rfloor-k^2}<\mathrm{ord}_p(x)\le(p-1)/2
~~~

at all sufficiently large $k$. The unrestricted test needs no prime or multiplier selection beyond maximizing the last incomplete length.

**A smaller rectangle for the first collision.** Once the input is selected, for all sufficiently large $k$ one can compute $`r_k`$ using just the $k$ by $k$ square $2^jx^i$ with $`0\le i,j<k`$. Take the number of whole columns before two different subsets first agree. Thus the last test asks for summability of the fraction of columns reached before a collision in these squares.

## A long incomplete word gives a short recurrence

Write $L=n\ln2$. Fix an input with $`3L<m\le n^2`$ and $`N_m<p`$. First there is a nonzero $\xi\bmod p$ such that the centered integral representatives $`y_i`$ of $\xi x^i$ satisfy

~~~math
                      |y_i|\le 4np/B\qquad(0\le i\lt m).               \tag{3}
~~~

Indeed take the sum of $n$ independent words with independent uniform digits from $0$ through $b=\lfloor(B-1)/n\rfloor$. Its support still misses a residue. By Fourier inversion at that residue some nonzero character has single-word Fourier modulus at least $(p-1)^{-1/n}>1/2$. Every digit factor has modulus at least this, while the geometric progression bound at a centered nonzero residue $y$ is $`p/(2(b+1)|y|)`$. This proves (3).

Let $`H_v`$ be the $v$ by $m-v+1$ integer matrix with entries $`y_{i+j}`$, starting at zero. Write $r(v)$ for its rational rank. Each minor of size $h$ is divisible by $p^{h-1}$ by the rank-one reduction modulo $p$ and column subtraction. Thus for a nonzero minor Hadamard gives

~~~math
             1\le p(4n\sqrt h/B)^h.
~~~

It follows that $`r(v)\le(1+O(\ln n/k^7))k<3k/2`$ for all $v$ at large $k$.

Identify the rational left kernel $`D_v`$ with polynomials on $v$ sites. Since $`D_v+TD_v\subseteq D_{v+1}`$, the ranks are nonincreasing once $v\ge2k$ (the kernel is nonzero and a shift gains at least one dimension). Transposition gives $r(v)=r(m-v+1)$. Thus the ranks are constant on $[2k,m-2k+1]$, say equal to $r$. Take $v=m-2k$. Then $`\dim(D_v+TD_v)=\dim D_v+1`$. Hence $`D_v`$ is spanned by

~~~math
                         R,TR,\ldots,T^{v-r-1}R
~~~

for a primitive integral polynomial $R$ of degree at most $r$. For the dimension assertion, if $V$ has growth by one and dimension greater than one, $V\cap T^{-1}V$ has dimension one less and together with its shift spans $V$. Induct on dimension. We allow inactive ends here.

The shift basis is a lattice basis of $`D_v\cap\mathbb Z^v`$ by Gauss's lemma. The orthogonal primitive lattice has equal covolume by complementary minors. The lattice spanned by any $r$ independent columns of $`H_v`$ has index at least $p^{r-1}$ in that perpendicular lattice, by the same minor divisibility (the gcd of maximal minors equals this index). On the other hand each Gram–Schmidt length of the shift basis is at least $M(R)$, the Mahler measure. Subtracting a real combination of the earlier shifts leaves $R$ times a monic polynomial, whose coefficient two-norm is at least $M(R)$ by Parseval and Jensen. Therefore

~~~math
    (v-r)\ln M(R)
          \le \ln p-r\ln B+r\ln(4n\sqrt v).                          \tag{4}
~~~

This uses the size of the centered representatives and the index simultaneously.

The first column shows $R(x)=0\bmod p$. The right side of (4) is at most $L+O(k\ln n)$, so $`\ln M(R)\le 0.34<\ln2`$ for large $k$. Removing any initial power of $T$, both end coefficients have modulus one. A monic irreducible factor $P$ vanishing at $x$ exists, and is a unit polynomial of degree $d\le r$. It cannot be cyclotomic. A root of unity of order $u$ reducing to $x$ would have $u\ge n$ but $u\le 2\varphi(u)^2\le 2r^2$. Write $H=\ln M(P)>0$. Since $\ln B=L/k$, (4) implies

~~~math
           \frac{m}{L} H\le 1-\frac rk+O\left(\frac{\ln k}{k^7}\right).
                                                                         \tag{5}
~~~

## The function measured by the last missing residue

For real $y\ge4$ define

~~~math
 W(y)=\sup_{\deg P\lt y}\frac{1-\deg P/y}{\ln M(P)},
~~~

where $P$ ranges over monic irreducible polynomials of nontorsion algebraic units. The supremum is attained since only bounded degrees and bounded measure matter once a positive trial is given. In fact $W(k)>3.1$ for all sufficiently large $k$. The irreducible cubic $T^3-T-1$ has one real root in $(1,4/3)$ and a conjugate pair of modulus below one by the product of the roots, so its log measure is less than $\ln(4/3)$. This function is nondecreasing. By the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), the positive log measures through degree $2k$ are $\gg(\ln\ln k/\ln k)^3$, including the bounded degrees by finiteness. In particular $W(k)\ll(\ln k)^3$. The right side of (5) forces $`r<k`$, and division by $H$ gives

~~~math
             \frac{m}{L}\le \frac{1-r/k}{H}+O(k^{-6})
                        \le W(k)+O(k^{-6}).                          \tag{6}
~~~

In particular the cutoff $n^2$ cannot be reached for large $k$.

Conversely take a winner in $W(k)$, of degree $`d<k`$ and log measure $`H<1/3`$. It has a root $x$ at an $n$-bit prime satisfying even the restricted order condition above. To check uniformity, use the [prime realization argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with $n=k^8$. For a root $\alpha$ of $P$ the field $\mathbb Q(\sqrt\alpha)$ has degree $D\le 2k$ and $`\ln(|\Delta|D^D)=O(k\ln k)`$. The [prime ideal estimate of Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=2) applied as there gives at least $2^n\exp(-O(k\ln k))$ primes with a degree-one reduction, even with an exceptional zero. The image of $\alpha$ is a square. Those of order at most $`R_0=2^{\lfloor n/2\rfloor-k^2}`$ require a prime divisor of the product of norms of $\alpha^j-1$ for $`1\le j\le R_0`$, of log absolute value at most $`d R_0\ln 2+H R_0(R_0+1)/2`$. This removes a negligible number.

At such a root, for $m\le n^2$,

~~~math
                \ln N_m(p,x)\le mH+d\ln B+O(d\ln n).                 \tag{7}
~~~

Indeed in the embeddings of $\alpha$, all the integral readings have absolute values at most $`mB\max(1,|\sigma\alpha|)^m`$. Partition each real interval or complex disk into pieces of diameter less than one. Two different readings cannot occupy the same product cell by the nonzero integral norm of their difference. The number of cells has the indicated log bound, and reduction only decreases the count. Choosing $m=\lfloor(L-d\ln B-Cd\ln n)/H\rfloor$ with $C$ sufficiently large gives $`N_m<p`$. The degree bound and $W(k)>3.1$ show that this $m$ lies strictly between $3L$ and $n^2$ at large $k$, since $m/L=W(k)+O(k^{-6})$. We can thus use (6) at the maximizing input. Hence

~~~math
                        U_k=W(k)+O(k^{-6}).                          \tag{8}
~~~

## Why the first collision recovers the rank exactly

At a maximizing input for large $k$, (6) and (8) show that $d=r$. Otherwise using $d$ in place of $r$ would improve the quotient in (6) by at least $1/(kH)$, larger than the entire error. This also shows that $R=\pm P$, since $\deg R\le r$. No extra factor, multiplicity or trimmed zero coefficient survives. Moreover $P$ is a strict degree record, since a lower degree with at most the same log measure gives the same contradiction.

Its coefficients have magnitude at most $`2^d e^H<B`$ by elementary symmetric functions, so its positive and negative parts collide at length $d+1$. For any nonzero difference $f$ of words of length $d$, $f(\alpha)\ne0$ and

~~~math
           \ln|\mathrm{Norm}(f(\alpha))|
                   \le d\ln(dB)+dH
                   \le L-L/k+O(k\ln k)<\ln p .
~~~

It cannot vanish at $x$. Therefore $`r_k=d=r`$ exactly. In particular the frequency chosen in (3) is immaterial to the observed integer. The same argument applies to every choice of maximizing input. Since $`d<k`$ and $`H\le0.34<\ln 2`$, the coefficients have magnitude below $2^k$. Both colliding words already fit in the square. Injectivity through $d$ full columns implies injectivity after shortening each of those columns to $k$ bits.

For the **dyadic convergence criterion** one can reduce the number of rows further to $`\lceil\log_2 k\rceil`$. At the very same selected input, write $`s_k`$ for the last injective length among the first $k$ columns with this smaller number of rows, allowing $`s_k=k`$. Then for all sufficiently large $k$,

~~~math
                     r_k\le s_k\le 3r_k .
~~~

The lower bound is by restriction. For the upper bound let $`b=2^{\lceil\log_2 k\rceil}`$. If $3d\le k$, the packing proof of (7) with $b$ digit choices gives at most

~~~math
                    \exp(3dH+d\ln b+d\ln(3d)+O(d))
~~~

distinct readings on the first $3d$ columns. This is less than $b^{3d}$ since $H\le0.34$, $3d\le k$ and $b\ge k$. Hence two subsets agree. If $3d>k$ the bound follows from the cutoff. In particular at $k=2^t$ the remaining summability question can use only $t$ rows once the prime and multiplier have been chosen.

## Comparing neighboring indices

At every sufficiently large index the line belonging to the chosen $P$ satisfies

~~~math
        f_k(y)=\frac{1-r_k/y}{H},\qquad
        W(k)-O(k^{-6})\le f_k(k)\le W(k).
~~~

For all $y\ge4$ we have $`f_k(y)\le W(y)`$, including when the numerator becomes nonpositive. The exact adjacent ratios are

~~~math
    \frac{f_k(k+1)}{f_k(k)}=1+\frac{c_k}{k+1},\qquad
    \frac{f_k(k-1)}{f_k(k)}=1-\frac{c_k}{k-1}.                        \tag{9}
~~~

Also $`1+c_k\ll(\ln k)^3/W(k)`$ by the degree bound. Write $`\Delta_j=\ln(W(j+1)/W(j))`$. Testing in both directions in (9) and expanding the logarithms gives

~~~math
       \Delta_{k-1}-O(E_k)\le c_k/k\le\Delta_k+O(E_k),
             \qquad E_k=k^{-6}+(c_k+c_k^2)/k^2 .                     \tag{10}
~~~

Summing gives (1) by (8), since $`\Delta_k\ll(\ln k)^3/k`$ and $`\sum_{k\ge A}E_k\ll(\ln A)^6/A`$.

In fact one may replace the error in (1) by

~~~math
                     O\left(\frac{(\ln A)^3}{A U_A}\right).
~~~

Indeed $`c_k/k\ll\Delta_k+k^{-6}`$ directly by the forward ratio. Thus the sum of errors in (10) is

~~~math
     \ll A^{-5}+\frac{(\ln A)^3}{A}
               \sum_{k\ge A}\frac{\Delta_k+k^{-6}}{W(k)}
     \ll \frac{(\ln A)^3}{A W(A)} .
~~~

Here $`\Delta_k/W(k)\ll1/W(k)-1/W(k+1)`$ by the small increments. The two endpoints satisfy the same bound by the backward ratio.

For the dyadic assertion put $`a_k=c_k/(1+c_k)`$. At every sufficiently large index, testing the selected trial at twice and half the index gives

~~~math
   \frac{W(2k)}{W(k)}\ge(1-O(k^{-6}))(1+c_k/2),\qquad
   \frac{W(k/2)}{W(k)}\ge(1-O(k^{-6}))(1-c_k)
                         \quad\text{if } c_k\le1/2.
~~~

Hence $`a_k\ll\ln(W(2k)/W(k))+k^{-6}`$. Conversely if the dyadic $`a_k`$ sum is finite, eventually $`c_k\le1/2`$ on those indices and $`\ln(W(k)/W(k/2))\ll a_k+k^{-6}`$. Summing and using monotonicity proves the dyadic criterion.

## Abel averaging and the unresolved estimate

For $`0<z<1`$ average (1) over $D\ge A$ with weights $(1-z)z^{D-A}$. This gives

~~~math
  \boxed{\displaystyle
   \sum_{k\ge A}\frac{c_k}{k}z^{k-A}
       =(1-z)\sum_{D\ge A}z^{D-A}\ln\frac{U_{D+1}}{U_A}
                       +O\left(\frac{(\ln A)^3}{A U_A}\right).}       \tag{11}
~~~

The error is uniform right up to the boundary. The partial sum bound in (2) follows from (1) and $W(k)\ll(\ln k)^3$. The Abel bound follows by Jensen for the concave function $\ln\ln x$ at $x>1$ under the same geometric weights with fixed large $A$.

The limit of $W(k)$ is $`1/H_*`$, with $`H_*`$ the infimum of positive log measures of algebraic units, using infinity when $`H_*=0`$. This follows by testing each fixed polynomial. By the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit), its finiteness is equivalent to uniform exponential binary growth. Formula (1) converts this to convergence of the series. Since its coefficients are nonnegative, monotone convergence identifies that with boundedness of the Abel sums. The additional content of (9)–(10) is the control in the reverse direction from just the discrete first collisions. Neither positivity nor the estimate (2) supplies the missing bound independent of the cutoff.
