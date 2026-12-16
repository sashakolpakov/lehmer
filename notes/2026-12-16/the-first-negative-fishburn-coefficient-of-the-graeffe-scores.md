# The first negative Fishburn coefficient of the Graeffe scores

Let $P$ range over minimal polynomials of nontorsion algebraic units. Let $P^{[m]}$ raise its roots to the $m$th power with multiplicity. Write $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, using the sum of absolute coefficients, and $h=\inf_P\ln M(P)$. At a positive threshold $\lambda$, retain $m$ if $\ln G_m\ge m\lambda$. Denote the retained widths by $S$ and include $0$ by convention in the sum below. Set

~~~math
 E_m(q)=\prod_{r=1}^m(1-q^r),\qquad
 Z_S(q)=1+\sum_{m\in S}E_m(q),\qquad
 c_S(k)=[t^k]Z_S(1-t).
~~~

This transform uses the same decisions as the threshold Euler product. Each coefficient uses only $m\le k$, and evaluation at a root of unity of order $N$ uses only $m<N$. These are formal expansion at $q=1$ and direct evaluation at roots of unity, respectively. No analytic convergence of the infinite sum in a disk is required.

With all widths present, $Z_S$ is the Kontsevich–Zagier strange function. At rational $x$, its normalization $e^{\pi i x/12}Z_S(e^{2\pi i x})$ has a weight-$3/2$ quantum modular transformation law related to Dedekind's eta function. Its coefficients $f_k=[t^k]Z_S(1-t)$ are the Fishburn numbers, counting ascent sequences and a class of pattern-avoiding permutations. In particular $f_k>0$ and $f_k/k!\sim C\sqrt{k}(6/\pi^2)^k$ for a positive constant $C$. [Zagier, strange identity and asymptotic](https://doi.org/10.1016/S0040-9383%2800%2900005-7) · [Zagier, quantum modular transformation, Example 3](https://people.mpim-bonn.mpg.de/zagier/files/qmf/fulltext.pdf#page=10) · [Bousquet-Mélou, Claesson, Dukes and Kitaev, Theorem 13](https://arxiv.org/abs/0806.0666)

**If $M\ge3$ is the first omitted width, then $M$ is the first negative coefficient index of $Z_S(1-t)$.** Its value is exactly $f_M-M!$. More strongly, for every $M\ge1200$,

~~~math
                 (-1)^{j+1} c_S(M+j)>0
                 \qquad (0\le j\le\lfloor M/11\rfloor).               \tag{1}
~~~

This holds for every choice of all the later widths. In particular, for $M\ge1200$ more than $N/24$ coefficients are negative among indices $1$ through $N=\lfloor12M/11\rfloor$. Indeed the even offsets in (1) give $1+\lfloor M/22\rfloor>M/22$ negative coefficients.

Indeed $E_m(1-t)=m!t^m+O(t^{m+1})$. All coefficients before $M$ agree with the full series, and the missing term changes the next coefficient by exactly $M!$. For strict negativity, the ascent sequences of length $M$ lie inside the $M!$ inversion sequences $0\le a_i<i$. An ascent sequence starts at zero and its next entry is at most one plus the number of earlier ascents. The inversion sequence starting $0,0,2$ and continuing with zeros is excluded whenever $M\ge3$. This also proves $f_M<M!$ without an asymptotic.

## Why the signs persist for a linear interval

Put $A_{m,j}=[u^j]\prod_{r=1}^m B_r(u)$, where

~~~math
 B_r(u)=\frac{(1+u)^r-1}{ru},\qquad
 l_r=[u]B_r(u)=(r-1)/2,\qquad L_m=\sum_{r=1}^m l_r=m(m-1)/4 .
~~~

The coefficient of $t^{m+j}$ in $E_m(1-t)$ is $(-1)^j m! A_{m,j}$. Fix $m=M$ and $1\le j\le m/11$. For $1\le i\le j$, start from any term of degree $i-1$ in the product of the $B_r$. At most $i-1$ factors are occupied. Since the $l_r$ increase with $r$, the remaining linear weight is at least $L_{m-i+1}$. Adding one linear entry in an unoccupied factor produces each resulting term at most $i$ times, with the same weight after attachment. Thus

~~~math
 i A_{m,i}\ge L_{m-i+1} A_{m,i-1},\qquad
 A_{m,j-a}\le A_{m,j}\rho^a,\quad
 \rho=\frac{4j}{(m-j)(m-j+1)}\quad (0\le a\le j).
~~~

Set $y=(m+j)\rho$ and $D=e^y-1$. For $r\le m+j$,

~~~math
 B_r(\rho)\le\frac{e^{r\rho}-1}{r\rho}\le\frac{e^y-1}{y},
 \qquad y\le\frac{4(j/m)(1+j/m)}{(1-j/m)^2}\le\frac{12}{25}.
~~~

For $1\le s\le j$, expand the $s$ extra factors and apply the last bound on the earlier coefficients. This gives

~~~math
 \frac{(m+s)! A_{m+s,j-s}}{m! A_{m,j}}
 \le (m+j)^s\rho^s\prod_{r=m+1}^{m+s} B_r(\rho)
 \le D^s .
~~~

After multiplying the coefficient at $m+j$ by $(-1)^{j+1}$, subtracting the first omitted term contributes $+m!A_{m,j}$. An omitted term at offset $s>0$ has sign $(-1)^s$ in this normalization. Only the odd offsets can oppose the first term. Their total magnitude relative to $m!A_{m,j}$ is at most $D/(1-D^2)<997/1000$. Indeed $D<617/1000$, as is seen by taking the exponential series at $u=12/25$ through order four and bounding its tail by $u^5/(5!(1-u/6))$.

The full Fishburn coefficient is small enough uniformly. For $N\ge r$, a uniform inversion sequence has independent entries, with entry $i$ uniform on $\{0,\ldots,i-1\}$. The probability that its first $r$ entries are strictly increasing is $1/r!$, since then each has its maximum value. If they have a nonascent, an ascent sequence must avoid the maximum at every later position. The probability of this latter restriction is $\prod_{i=r+1}^N (i-1)/i=r/N$. Consequently $f_N/N!\le1/r!+r/N$. Using $r=7$ and $A_{m,0}=1\le A_{m,j}\rho^j$ gives for $m\ge1200$ and $j\ge1$

~~~math
 \frac{f_{m+j}}{m!A_{m,j}}
 \le\frac{f_{m+j}}{(m+j)!}y^j
 \le\frac{12}{25}\left(\frac1{7!}+\frac7{1200}\right)<\frac3{1000}.
~~~

The first omitted term dominates both the adverse later terms and the full coefficient. This proves (1). The case $j=0$ follows from the exact difference above.

## At which root of unity the first drop appears

For each root of unity of order at most $M$, $Z_S$ agrees exactly with the full quantum modular function. For **every** primitive root $\zeta$ of order $M+1$,

~~~math
                Z_{\rm full}(\zeta)-Z_S(\zeta)
                     =E_M(\zeta)=M+1 .
~~~

The product equals $M+1$ by evaluating $(X^{M+1}-1)/(X-1)$ at one. Thus this is the first denominator detecting an omission. It also explains how arbitrarily long exact agreement with a quantum modular form could coexist with a later failure.

Finally $2^d e^{mH_P}\le2^d\|P^{[m]}\|_1\le4^d e^{mH_P}$ for $d=\deg P$ and $H_P=\ln M(P)$. Consequently $S$ is full if $0<\lambda\le h$, and finite if $\lambda>h$, by testing one polynomial with $H_P<\lambda$ at all sufficiently large widths. At fixed $m$ the score exceeds one, so a first omission tends to infinity as $\lambda$ decreases to zero if $h=0$. Define

~~~math
 D(\lambda)=\sup_{N\ge1}\frac1N\#\{1\le k\le N:c_S(k)<0\}.
~~~

A positive gap gives $D(\lambda)=0$ for all sufficiently small positive thresholds. A zero gap gives $\liminf_{\lambda\downarrow0}D(\lambda)\ge1/24$ by (1). It would suffice to prove a strict upper bound below $1/24$ along any sequence of positive thresholds tending to zero. Establishing such a bound from the arithmetic of the minimizing polynomials remains open.
