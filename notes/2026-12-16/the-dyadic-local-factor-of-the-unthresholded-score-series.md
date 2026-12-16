# The dyadic local factor of the unthresholded score series

Write $P$ for the minimal polynomial of a nontorsion algebraic unit, $d=\deg P$, and $P^{[m]}$ for the monic polynomial whose roots are the $m$th powers of those of $P$, with multiplicities. Use the coefficient one-norm and put

~~~math
 G_m=\min_P 2^d\|P^{[m]}\|_1,\qquad g_m=\ln G_m,\qquad h=\inf_P\ln M(P).
~~~

Without computing a coefficient, one can distinguish two possible behaviors of a single local generating function. Set $L(q)=\sum_{3\nmid m} g_m q^m/(1-q^m)$ and take its normalized dyadic coefficients $c_j=2^{-j}[q^{2^j}]L$. Then:

* If $C(t)=\sum_{j\ge0}c_jt^j$ is meromorphic near the **one point** $t=1$, then $h>0$. It has a simple pole there, with $\lim_{t\uparrow1}(1-t)C(t)=2h$. If a unit attains the infimum, this meromorphy holds automatically.
* If $h=0$, every fixed holomorphic weight-two form $f\in M_2(\Gamma_1(N))$ of any odd level satisfies

~~~math
 \liminf_{j\to\infty}\left(\frac{j}{\ln j}\right)^3
       \left|c_j-2^{-j}[q^{2^j}]f\right|
       \ \ge\ \frac{9}{2(\ln2)^3}.
~~~

Thus an approximation beating this constant on **any one unbounded subsequence** proves a positive gap. The form may have complex coefficients and need not be an eigenform. A converse for the positive-gap question is obtained by clipping each $g_m$ to $\min(g_m,bm)$ for one fixed $b>0$. If $0<b\le h$, all positive coefficients of the clipped series equal those of the genuine modular form $b(3E_2(3z)-E_2(z))/24$. If $h=0$, clipping alters only finitely many Lambert summands and the same lower bound holds. Hence existence of such a cap and a fixed form beating the displayed error is equivalent to $h>0$. The same equivalence holds for meromorphy of the clipped local factor near one. The unrestricted arithmetic estimates below establish the obstruction in the gapless case and leave the requisite approximation open.

## Why the dyadic coefficients detect the singularity

Put $a_j=g_{2^j}/2^j$. Then

~~~math
 c_j=\sum_{i=0}^j2^{-i}a_{j-i},\qquad
 (1-t/2)C(t)=\sum_{j\ge0}a_jt^j,\qquad a_j\downarrow h.
~~~

Indeed a degree-$d$ competitor of log measure $H$ has log score between $mH+d\ln2$ and $mH+2d\ln2$. Testing a winner at twice its width proves monotonicity, and testing each fixed competitor proves the limit. The same bounds give $d=O(m)$ for the winners at arbitrary widths. Louboutin's lower bound, uniformly over degrees up to $O(2^j)$, then yields

~~~math
 a_j\ge\left(\frac{9}{4(\ln2)^3}-o(1)\right)
                       \left(\frac{\ln j}{j}\right)^3 .
~~~

For bounded degree use finiteness below a fixed height. The factor of two in the bound for $c_j$ comes from $c_j\ge(2-2^{-j})a_j$. [Louboutin's degree-height bound, as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

If $C$ is meromorphic near one, the bounded coefficients of $(1-t/2)C$ allow at most a simple pole there. Abel's limit identifies its coefficient in front of $(1-t)^{-1}$ as $h$. Upon subtracting that term the resulting function is holomorphic near one, with nonnegative coefficients $a_j-h$. Pringsheim's theorem yields radius of convergence strictly larger than one, so $a_j-h=O(\rho^j)$ for some $\rho<1$. The height lower bound excludes $h=0$. Conversely such exponential convergence gives meromorphy, and an attaining source of degree $d$ gives $0\le a_j-h\le2d\ln2/2^j$. No converse requiring attainment follows from meromorphy alone. Equivalently, in the gapless case the second derivative of $(1-t/2)C(t)$ tends to infinity as $t\uparrow1$, by the divergent sum of $j(j-1)a_j$, while its possible pole coefficient is zero. [Pringsheim's theorem, Theorem IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

## Comparison with a modular form on a sparse sequence

For fixed odd $N$ there is a periodic function $U_f$ of the integer $j$ such that

~~~math
       2^{-j}[q^{2^j}]f=U_f(j)+O_f((j+1)2^{-j/2}).
~~~

For each Eisenstein eigensystem at the good prime two the unnormalized coefficient is a sum of $\xi^{j-i}(2\zeta)^i$ over $0\le i\le j$, with $\xi,\zeta$ roots of unity. After division by $2^j$ the geometric sum is a constant times $\zeta^j$ plus $O(2^{-j})$. The trivial-character weight-two differences of $E_2$ have the same description for their positive dyadic coefficients. A nontrivial degeneracy substitution $q\mapsto q^d$ at this odd level makes no contribution at dyadic indices. The weight-two cuspidal Satake parameters at two have absolute value $\sqrt2$, so their contribution after normalization is $O_f((j+1)2^{-j/2})$, including repeated parameters. Finite linear combinations give the formula. [Eisenstein basis and coefficients](https://wstein.org/books/modform/modform/eisenstein.html) · [Newforms and oldforms](https://www.wstein.org/books/modform/modform/newforms.html) · [Coefficient bound for weight-two newforms](https://link.springer.com/article/10.1007/s12188-026-00303-4)

In the gapless case $c_j\to0$. On each residue class where $U_f$ is nonzero the scaled discrepancy goes to infinity. On all remaining classes the modular error term is smaller than $(\ln j/j)^3$, and the lower bound follows from the preceding section. Finite changes of Lambert weights change $c_j$ by $O(2^{-j})$, and change $C$ by a function holomorphic near one. Both clipped criteria follow, including the case where the infimum is positive and unattained. This test uses one dyadic sequence from an actual score series. It does not require modularity of the full series in the variable $q$.
