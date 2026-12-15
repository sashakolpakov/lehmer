# Two terms for the Gaussian degree sum of the plastic seed

Let $A=X^3-X-1$, let $\rho>1$ be its real root, and put $`A^*(X)=X^3A(1/X)`$. Use the distinct monic noncyclotomic irreducible factors $P$ of $`X^m A\pm A^*`$, $m\ge3$. Write $d=\deg P$ and let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $\Delta_k$ is the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$. Then

~~~math
  \frac{R(P)}{M(P)^2}=1+\frac1d+O\!\left(\frac1{d^2}\right)
  \qquad(d\to\infty).                                                   \tag{1}
~~~

For $b>2\log\rho$ put $u=b-2\log\rho$ and define

~~~math
 Z_b(t)=1+\sum_P R(P)^{-d^2}e^{bd^2-td^4},\qquad t>0.
~~~

The first two terms are

~~~math
      t\log Z_b(t)=\frac{u^2}{4}-\sqrt{\frac{ut}{2}}
                        +O_u(t)\qquad(t\downarrow0).    \tag{2}
~~~

At $b=2\log\rho$ the unregularized sum is finite and all its moments in $d$ exist.

## The constraints after reflecting the exterior root

For large $m$ the host has one Salem factor. Its exterior root $\lambda$ satisfies $\log\lambda=\log\rho+O(c^{-m})$ for some $c>1$. The cyclotomic cofactor has bounded degree, so $d=m+O(1)$, every sufficiently long interval of degrees is occupied, and only boundedly many factors occur at any degree. Indeed the previous seed calculation puts the roots of unity in a fixed finite set. The circle-root phases solve $`m\theta-\arg(A^*/A)(e^{i\theta})\equiv 0`$ or $\pi$ modulo $2\pi$ for the chosen host sign. The derivative of the argument of $`A^*/A`$ is bounded on the circle. The lifted phase is strictly increasing for large $m$, with derivative $m+O(1)$, so its roots are simple and circularly separated by at least $c_1/d$ for a fixed $c_1>0$. [Plastic-seed factorization, degree gaps and root spacing](the-growth-of-the-determinant-degree-series-at-one-fixed-weight.md#a-two-term-asymptotic-on-an-infinite-family)

Put $k=d^2$ and $N=k+d-1$. Reflect the exterior root $\lambda$ to $\beta=1/\lambda$ to obtain the monic polynomial $P_0$. Its roots are the $h=d-2$ circle roots $\zeta_i$ and the **double** root $\beta$. On the unit circle $|P|=M(P)|P_0|$. By the variational formula for the last Gram ratio and Parseval, $R(P)/M(P)^2$ is the least squared coefficient norm of a monic degree-$`N`$ polynomial divisible by $P_0$. [Gram-ratio variational formula and reflection](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md#the-contribution-of-one-root-on-the-circle)

Write that polynomial as $X^N+\sum_{j=0}^{N-1}v_j X^j$. Let $D$ be the evaluation matrix on the lower $N$ coefficients, consisting of the $h$ circle evaluations, evaluation at $\beta$, and differentiation at $\beta$. Write $w$ for the same constraints applied to $X^N$. These $d$ linear functionals are independent on polynomials of degree below $d$ by division by $P_0$. The least squared norm of a solution of $Dv=-w$ is $`w^*(DD^*)^{-1}w`$. Thus this quantity is the surplus over one in (1). Complex minimization gives the same value as real minimization by conjugation and uniqueness.

Partition $`DD^*`$ into the circle block $B$, the interior block $J$ and the off-diagonal block $C$ as displayed below.

~~~math
 DD^*=\begin{pmatrix}B&C\\ C^*&J\end{pmatrix},\qquad
 S=B-CJ^{-1}C^* .
~~~

The circle block satisfies $`\|B-NI\|=O(d)`$. Put $L=d$ and convolve the indicator of each of the integer intervals $[L,N-1-L]$ and $[-L,N-1+L]$ with the uniform probability on the integers in $[-L,L]$. The two resulting weights bound the indicator of $[0,N-1]$ below and above, so their weighted circle Gram matrices bound $B$ in quadratic form. Their diagonal entries are $N-2L$ and $N+2L$. At phase difference $\theta$ measured in turns, either off-diagonal entry is the product of an interval transform and the normalized averaging transform. The geometric sum bounds its magnitude by $`C_1/(L\|\theta\|^2)`$, where $`\|\theta\|`$ is distance to the nearest integer. Circular separation bounds each off-diagonal row sum by $O(d^2/L)$, summing inverse squares in both angular directions. The two quadratic-form bounds give the assertion.

Since $0<\beta\le q<1$ uniformly eventually, both columns of $C$ are bounded entrywise by the convergent series for $\sum q^j$ and $\sum j q^{j-1}$. In particular $`\|C\|=O(\sqrt d)`$. The two interior rows restricted to columns $j=0,1$ form the matrix with rows $(1,\beta)$ and $(0,1)$, whose inverse has bounded norm. Thus $`\|J^{-1}\|=O(1)`$, and the Schur complement satisfies

~~~math
       S=NI+O(d),\qquad S^{-1}=N^{-1}I+O(d/N^2)
~~~

in operator norm. Write $w=(w_0,w_1)$ in the same blocks. Each circle entry of $w_0$ has modulus one, and $w_1=(\beta^N,N\beta^{N-1})$ has exponentially small norm. Block elimination yields

~~~math
 w^*(DD^*)^{-1}w
  =(w_0-CJ^{-1}w_1)^* S^{-1}(w_0-CJ^{-1}w_1)+w_1^*J^{-1}w_1
  =\frac{d-2}{N}+O\!\left(\frac{d^2}{N^2}\right).
~~~

Substitution of $N=d^2+d-1$ proves (1).

## Summing the occupied degrees

Let $a_d=\sum_{\deg P=d}R(P)^{-d^2}\rho^{2d^2}$. Bounded multiplicity, exponential convergence of $M(P)=\lambda$ and (1) give $\log a_d=-d+O(1)$ at every large occupied degree. In particular $Z_{2\log\rho}(0)=1+\sum_d a_d<\infty$.

For fixed $u>0$ put $D_t=\sqrt{u/(2t)}$. Completing the square gives

~~~math
 u d^2-td^4-d=\frac{u^2}{4t}-D_t
               -t(d+D_t)^2(d-D_t)^2-(d-D_t).
~~~

For an upper bound, $t(d+D_t)^2\ge u/2$. The remaining Gaussian sum in $d-D_t$ is bounded uniformly in the center. For the lower bound choose an occupied degree within bounded distance of $D_t$. Its squared displacement costs $O_u(1)$ in the exponent. This proves (2).

At the critical tilt the right derivatives of all orders exist. More precisely, if $M_j=\sum_d a_d d^{4j}$, then

~~~math
        \log M_j=\log((4j)!)+O(1),\qquad
        Z_{2\log\rho}^{(j)}(0^+)=(-1)^j M_j\quad(j\ge1).
~~~

For the upper bound sum $d^{4j}e^{-d}$ by comparison with its integral and its maximum. For the lower bound put $m=4j$. Bounded degree gaps give at least a constant times $\sqrt m$ occupied degrees with $|d-m|\le\sqrt m$. At each of these, $d^m e^{-d}\gg m^m e^{-m}$ by Taylor's formula for $\log(d/m)$. Their total is comparable from below to $m!$ by Stirling's formula. Absolute convergence of all these moments permits differentiation from the right by dominated convergence.

## An exact last degree after raising the threshold

In degrees $d\ge8$, count each distinct factor in this family satisfying

~~~math
                         R(P)\le\rho^2\left(1+\frac{1}{4d}\right).
~~~

The degree-counting polynomial is **$`z^8+3z^{10}`$**. The octic $X^8-X^5-X^4-X^3+1$ enters at shift eleven with the minus sign. The three degree-ten factors are the same ones as at the original threshold $\rho^2$. More generally (1) shows that for every fixed $\kappa<1$ the test $R(P)\le\rho^2(1+\kappa/d)$ has finitely many solutions in the family. For every fixed $\kappa>1$ it contains every sufficiently large factor. The explicit quarter below gives an effective cutoff and the exact count.

For shift $m\ge40$, the root estimate for the plastic seed gives $M(P)^2>\rho^2-3(13/10)^{-m}>\rho^2-d^{-2}$, since $d\le m+3$ and $3(m+4)^2<(13/10)^m$. The projection bound for the $d-2$ unit-circle roots gives $R(P)\ge M(P)^2(1+q)$ with $q=(d-2)/(2d^2+d+1)$. Since $\rho^2>3/2$, the inequality $q-1/(4d)>2(1+q)/(3d^2)$ proves that every such shift is excluded. After clearing denominators this is $6d^3-43d^2-19d+8>0$, which holds for $d\ge8$ since $6d-43\ge5$. [Root estimate and projection bound](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md)

For the finite calculation, if $R=a/b$ put $v=4da$ and $w=(4d+1)b$. The test is exactly $v\le w$ or $v(v-w)^2\le w^3$, from $\rho^2(\rho^2-1)^2=1$ and monotonicity of $x(x-1)^2$ above one. The following PARI/GP calculation uses the consecutive Gram determinants in the power basis, as in the fixed-threshold verification.

~~~gp
passes_quarter(P) = {
  my(d=poldegree(P), k=d^2, C=matcompanion(P), e=vector(d,i,i==1)~);
  my(J=matid(d), G=matrix(d,d), bits=binary(d+k-1), col, num, den);
  for(i=1,#bits,
    G+=J*G*J~; J=J^2;
    if(bits[i],col=J*e; G+=col*col~; J=J*C));
  col=J*e;
  num=4*d*matdet(G+col*col~);
  den=(4*d+1)*matdet(G);
  num<=den || num*(num-den)^2<=den^3
};
{
  A=x^3-x-1; seen=[]; hits=List();
  for(m=3,39,forstep(s=-1,1,2,
    my(factors=factor(x^m*A+s*polrecip(A))[,1]);
    for(i=1,#factors,my(P=factors[i]);
      if(poldegree(P)>=8 && !poliscyclo(P) && !setsearch(seen,P),
        seen=setunion(seen,[P]);
        if(passes_quarter(P),listput(hits,[m,s,P]))))));
  expected=[[8,-1,x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1],
            [9,-1,x^10-x^7-x^5-x^3+1],
            [10,-1,x^10-x^8-x^5-x^2+1],
            [11,-1,x^8-x^5-x^4-x^3+1]];
  if(Vec(hits)!=expected,error("quarter-threshold census"));
}
~~~

Factoring both signs for $3\le m<40$ gives the four distinct factors at minus shifts $8,9,10,11$ and none at the plus sign. Every listed factor is Salem with a unique exterior root. Transitivity of its Galois group then precludes distinct roots with torsion quotient, since such a pair would have equal modulus even after sending one member to the exterior root. Thus the same degree polynomial holds after imposing the torsion-quotient restriction in the full problem.
