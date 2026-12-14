# Full weighted masks with no trace roots in any field up to a growing bound

There are signed Salem inputs of unbounded degree $d$ with all three properties below.

* At every width $a$, the entire list passes the per-residue weighted test at odds $1/2$, and at least $\lceil2a/3\rceil$ selected positions have distinct ordinary subset sums.
* The trace polynomial has **zero** roots in every finite field of size at most $L$, simultaneously in all characteristics. Along the family $L\to\infty$, and $L\ge(1-o(1))\ln d$.
* For every prime power $q$ the number $r_q$ of trace roots in $\mathbb F_q$ is at most $3+\sqrt{10(q+1)}$. In particular the weighted dyadic mean of $r_p$ is $o((sX)^{1/3})$ throughout $X=s^\gamma$, $s=d/2$, for each fixed $1/2<\gamma<2$. Thus the direct trace-root mean can miss even these full weighted masks. [Pooled trace-root bound](averaging-sparse-trace-gcds-over-a-prime-interval.md)

## A signed collision with a large positive conjugate

Use the quintic and its reversal
```math
 A=X^5-X^4-X^3-X^2+1,\qquad A^*=X^5-X^3-X^2-X+1 .
```
For $L\ge2$ take $`n=3\mathop{\mathrm{lcm}}(1,2,\ldots,L+1)`$, and form $`F_n=X^n A-A^*`$. Its two coefficient blocks are disjoint, so it is a signed polynomial. Since $`A-A^*=X(1-X^3)`$, there is an integer quotient
```math
        G_n=F_n/(X^3-1)=A(X)(X^n-1)/(X^3-1)-X.
```

The quintic has just one root outside the unit disk. Indeed its two positive roots lie respectively in $(0.73,0.74)$ and $(1.77,1.78)$ by substitution and Descartes' rule. Its unique negative root lies in $(-0.84,-0.83)$ since $A(-x)$ is strictly decreasing for $x>0$: its derivative is $-x(5x^3+4x^2-3x+2)$. The remaining conjugate pair has squared modulus below one because $0.73\cdot1.77\cdot0.83>1$ and the absolute product of all five roots is one. On the unit circle $`|A|=|A^*|>0`$. For $0\le u<1$, Rouché's theorem gives $`X^nA-uA^*`$ just one exterior root counting multiplicity. At $u=1$ at most one remains exterior, and $F_n(7/4)<0<F_n(2)$ gives one in $(7/4,2)$. Write it as $b_n$.

Antireciprocity supplies its inverse as the unique interior root. Its minimal polynomial $B_n$ contains both: its constant term is a unit, and omitting the unique interior root would make its absolute conjugate product greater than one. A quadratic factor is impossible since $2<b_n+b_n^{-1}<5/2$ cannot be an integer. Thus $b_n$ is Salem. The roots $b_n$ are distinct for distinct $n$ since $`A,A^*`$ have no common root. In fact $`A-A^*=X(1-X^3)`$ and $A(z)=-z$ at every cube root of unity. Bounded degree and $b_n<2$ would bound every coefficient of $B_n$, so their degrees tend to infinity as the distinct indices increase.

At a positive radix $b>7/4$, which exceeds the golden ratio, the largest occupied site in any sum has at most two possibilities, and this remains true after its removal. Leaf weights $2^{-|I|}$ therefore sum to at most one for each target. Ordinary support has size at least $(3/2)^a$. Also take exponents $0,1,3,4,6,7,\ldots$. At any such exponent the sum of the earlier selected powers divided by the current power is at most $(b^2+1)/(b^3-1)<1$, because $b^3-b^2>2$ already at $7/4$. The largest differing term distinguishes every pair of subsets. The list contains $\lceil 2a/3\rceil$ selected exponents on the original prefix. [Proof of the weighted largest-site bound](how-many-conjugate-traces-can-lie-in-a-small-finite-field.md#a-signed-salem-family-of-unbounded-degree)

Each member occurs at arbitrarily large original prime widths. For a fixed $B_n$ infinitely many primes divide values at integers since its constant term is one: plug a large multiple of all primes in any proposed finite list into $B_n$. If a root has order $h$ at such a prime $p$, then $p\le |\mathrm{Res}(B_n,X^h-1)|\le 2^d b_n^h$, so $h\ge\lceil\log_2 p\rceil$ eventually as $b_n<2$. Once $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ exceeds the host degree, $F_n$ supplies a signed collision. At those widths the binary equality partition is exactly that of $b_n$ since a nonzero resultant with any signed word of width $a$ is bounded by $a^d b_n^a<p$ eventually.

## Excluding roots simultaneously at all small prime powers

A trace $v\in\mathbb F_q$ lifts to $z+z^{-1}=v$, where $z^{q-1}=1$ or $z^{q+1}=1$. For $q\le L$, both $q-1,q+1$ divide $n$, and the characteristic divides $n/3$. If $z^3\ne1$ then $(z^n-1)/(z^3-1)=0$. If $z^3=1$, the corresponding polynomial $1+X^3+\cdots+X^{n-3}$ has value $n/3=0$ in the residue field. Hence $G_n(z)=-z\ne0$ in both cases. Since $B_n$ divides $G_n$ over the integers, no such $v$ can be a root of its reduced trace polynomial. Finally $\ln n=(1+o(1))L$ by the prime number theorem in its prime-power form and $d\le n+5$.

## The count at all larger fields

In every residue characteristic $`A,A^*`$ remain coprime by the cube-root calculation. The rational function $`R=A^*/A`$ satisfies $R(0)=1$ and $R'(0)=-1$. Each reduced root of $B_n$ obeys $z^n=R(z)$. For any scalar $w\ne0,1$, two such roots $z,wz$ force
```math
          A^*(wz)A(z)-w^n A^*(z)A(wz)=0 .
```
The polynomial on the left has degree at most ten. It is nonzero: an identity would give $R(wX)=w^nR(X)$, first forcing $w^n=1$ by its value at zero and then $w=1$ by its derivative. In a multiplicative subgroup of order $k$ let $m$ distinct roots occur. Taking quotients of ordered pairs gives $m(m-1)\le10(k-1)$. The same estimate, summed on the left over *all* cosets of a fixed subgroup, holds since each ratio is still used at most ten times.

Apply this to the groups with $k=q-1,q+1$. Each contributes at most $1+\sqrt{10(q+1)}$ roots. Each nonendpoint trace is counted by two roots, and the at most two endpoint traces cost at most two extra in the final upper bound. This proves the stated bound for $r_q$, uniformly in the polynomial, the characteristic and the extension degree. The analogous square-root estimate for the plastic-number construction holds with a smaller constant. The exact simultaneous exclusions above also remove every endpoint trace at the small fields. [Earlier binomial bound at all primes](../2026-12-13/a-signed-salem-family-with-small-binomial-gcds-at-every-prime.md)

```gp
A=x^5-x^4-x^3-x^2+1; D=Polrev(Vec(A));
if(A-D!=x*(1-x^3)||polresultant(A,D)!=-1,error("coprimality"));
if(subst(A,x,7/4)>=0||subst(D,x,7/4)<=0||5*2^6<=subst(D,x,2),error("root"));
if((7/4)^3-(7/4)^2<=2,error("two of three"));
L=8; n=3*lcm(vector(L+1,i,i)); G=(x^n*A-D)/(x^3-1);
forprime(p=2,L,for(f=1,logint(L,p),my(q=p^f);forstep(k=q-1,q+1,2,if(lift(Mod(Mod(1,p)*(G+x),Mod(1,p)*(x^k-1)))!=0,error("field")))));
```
