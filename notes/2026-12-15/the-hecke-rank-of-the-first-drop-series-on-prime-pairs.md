# The Hecke rank of the first-drop series on prime pairs

At the benchmark, one Eisenstein eigenform gives all the coefficients of the actual Lambert series. After a first drop, the coefficients at products of distinct large primes and at their squares force growing Hecke rank, even if one allows errors. There is an exact binary matrix test and a mean-square estimate over the complex numbers. Both use sparse sets of coefficients.

Let $G_m$ minimize $2^{\deg P}L(P^{[m]})$ over monic irreducible integer polynomials of nontorsion units, with $P^{[m]}$ raising the roots to the $m$th power and $L$ summing absolute coefficients. Set $c_d=(G_{64d^6}/1024)\bmod2$, taking values zero and one, and form

~~~math
       L_S(q)=\frac54+\sum_{n\ge1}A_nq^n,\qquad
       A_n=\sum_{d\mid n}d c_d,\qquad
       F(q)=\sum_{n\ {\rm odd}}(A_n\bmod2)q^n\in\mathbb F_2[[q]] .
~~~

Write $f_n=[q^n]F$. Without a dyadic drop below the degree-ten benchmark the support of $c_d$ consists of the integers prime to 31. After a drop it is finite, contains 1, and lies below $bM$, where $b=(17/6)^{1/6}$ and $M$ is the first missing index prime to 31. Consequently in the drop case $A_p=A_{p\ell}=A_{p^2}=1$ at all primes $p,\ell>bM$. Odd prime and semiprime coefficients of $F$ are directly the reductions of the corresponding coefficients of $L_S$. [Score comparison and transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Use holomorphic modular forms on $\Gamma_0(N)$ with trivial character. In characteristic two use reductions of such forms of integral weight with coefficients integral at a prime above 2, over the resulting residue field. The good Hecke orbit of a form $g$ is the span of $g$ and the results of all products of $T_p$ for primes $p\nmid 2N$ applied to $g$. Its dimension is the rank used below. If $g$ is a sum of $r$ simultaneous good-prime eigenforms of the same weight and level, its orbit has dimension at most $r$. The arguments also apply to forms whose Hecke action is not diagonalizable. [Hecke operators on Fourier expansions, Ribet and Stein, §8.2.2](https://www.wstein.org/books/ribet-stein/main.pdf#page=77)

## A binary rank bound allowing errors

Take any set $\mathcal P$ of odd primes away from $N$, and a characteristic-two modular form $g=\sum_n a_nq^n$ with $a_1=1$. Let $H$ be the set of primes $p\in\mathcal P$ for which both $a_p=f_p$ and $a_{p^2}=f_{p^2}$, and put $h=|H|$. Let $E$ count the unordered pairs of distinct indices $p,\ell\in H$ for which $a_{p\ell}\ne f_{p\ell}$. After a drop and when $\min\mathcal P>bM$, the Hecke rank $r$ satisfies, for $h>0$,

~~~math
                            r\ge\frac{h^2}{h+2E}.                        \tag{1}
~~~

Indeed evaluate $(T_p-1)g$ at the Fourier indices $\ell\in H$. The resulting matrix has entries

~~~math
        B_{p,\ell}=a_{p\ell}+\mathbf1_{p=\ell}\,a_1-a_\ell .
~~~

The factor $p^{k-1}$ in integral weight $k$ reduces to one at odd $p$, and the minus sign equals a plus in characteristic two. In the drop case the target prime, square, and semiprime coefficients all equal one. Hence the diagonal is one throughout $H$. Every pair at which $a_{p\ell}=1$ has both off-diagonal entries zero. Join the $E$ other pairs in a simple graph on $H$. It has an independent subset of at least $h^2/(h+2E)$ vertices. In a random ordering select each vertex preceding all its neighbors, and apply Cauchy–Schwarz to the expected size $\sum_v(1+\deg v)^{-1}$. The corresponding principal matrix is the identity. All rows are evaluations of elements in the Hecke orbit of $g$, proving (1).

A proof of the following sparse approximation for the actual coefficients would therefore establish the benchmark. At prime sets with $\min\mathcal P\to\infty$, find normalized modular forms, allowing weights and levels to vary with the sets, such that $h>0$ and $r(h+2E)<h^2$ infinitely often. One sufficient regime is $h\to\infty$, $r=o(h)$ and $E=o(h^2/r)$. At the benchmark, the reduction of $\Delta(z)+\Delta(31z)$ at level 31 has good Hecke rank one and gives every target coefficient. Its series follows by pairing odd divisors and using $\bar\Delta=\sum_{s\ {\rm odd},s>0}q^{s^2}$. Each good $T_p$ kills $\bar\Delta$, since $U_p\bar\Delta=\bar\Delta(q^p)$, and commutes with dilation by 31. Obtaining the required match or error count for the unrestricted scores remains open. [The benchmark lift and prime-square test](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md)

## An Archimedean mean-square estimate for the original Lambert series

For a normalized complex modular form $g$ of integral weight $k\ge2$, write $a_n=[q^n]g$, with $a_1=1$. Let $\mathcal P$ consist of $K$ good primes in $[T,2T]$. After a drop, when $T>bM$, one has

~~~math
         \sum_{p,\ell\in\mathcal P}|a_{p\ell}-A_{p\ell}|^2
                  \ge (K-r)T^{2k-2}.                                    \tag{2}
~~~

Here the pairs are ordered and include the squares. Indeed the matrix $C_{p,\ell}=a_{p\ell}+\mathbf1_{p=\ell}p^{k-1}$ consists of evaluations of $T_pg$, so its rank is at most $r$. The target matrix is $J+\operatorname{diag}(p^{k-1})$, where $J$ has all entries one. It is Hermitian with every eigenvalue at least $T^{k-1}$. On each element of an orthonormal basis of the kernel of $C$ its difference from $C$ has norm at least $T^{k-1}$. Summing these squares gives (2), since their sum is bounded by the squared Frobenius norm of the difference.

In particular, at weight two with $r\le(1-\delta)K$, for fixed $\delta>0$, the root-mean-square error per ordered pair is at least $\sqrt\delta\,T/\sqrt K$. Achieving $o(T/\sqrt K)$ on any unbounded sequence of such prime sets would prove the benchmark. This test only compares the semiprime and prime-square coefficients. When there is no drop the weight-two Eisenstein series $(31E_2(31z)-E_2(z))/24$ supplies zero error with good Hecke rank one.

## All coprime dilations in the Hecke orbit after a drop

In the finite-support case let $D$ be the least common multiple of the active odd indices, allowing $D=1$. On formal series in characteristic two put $U_p\sum a_nq^n=\sum a_{pn}q^n$, $V_pg(q)=g(q^p)$, and use the good-prime formula $T_p=U_p+V_p$. For all odd $p\nmid D$ one has $U_pF=F$, by the divisor formula and the parity restriction. Define monic polynomials by

~~~math
        P_0(Z)=1,\qquad P_1(Z)=Z-1,\qquad
        P_{j+1}(Z)=ZP_j(Z)-P_{j-1}(Z)\quad(j\ge1).
~~~

Then $P_j(T_p)F=V_p^jF$. The initial identity follows from $U_pF=F$, and $T_pV_p^jF=V_p^{j-1}F+V_p^{j+1}F$ for $j\ge1$. For $(m,2ND)=1$ set $P_m^*=\prod_{p^j\parallel m}P_j(T_p)$. The operators for distinct primes commute with the other prime dilations, giving $P_m^*F=F(q^m)$. These series are linearly independent over any extension of $\mathbb F_2$, since their first terms occur at distinct indices $m$ and $f_1=1$. In particular the operators $T_p$, $p\nmid2ND$, obey no nonzero polynomial relation on $F$. The products of the monic $P_j$ are a basis for each finite multivariate polynomial algebra.

Suppose $g$ of level $N$ agrees with $F$ through $q^X$ in characteristic two. For every $m\le\sqrt X$ prime to $2ND$, its transform $P_m^*g$ agrees with $F(q^m)$ through index $\lfloor X/m\rfloor\ge\lfloor\sqrt X\rfloor$. Indeed each application of $T_p$ uses input coefficients at indices at most $p$ times the output index. This common prefix sees all the distinct first terms, so

~~~math
             r\ge\#\{1\le m\le\sqrt X:(m,2ND)=1\}.                     \tag{3}
~~~

Using just the primes $p\le\sqrt X$ in (3) yields $\log N\ge\vartheta(\sqrt X)-r\log(\sqrt X)-O_D(1)$, where $\vartheta(t)=\sum_{p\le t}\log p$. The prime number theorem then gives $\log N\ge(1-o(1))\sqrt X$ if $r=o(\sqrt X/\log X)$ in the drop case. Thus this level lower bound persists for growing Hecke rank. It also follows from the prime-pair matrix if one only assumes exact agreement on those primes and their pair products through $X$.
