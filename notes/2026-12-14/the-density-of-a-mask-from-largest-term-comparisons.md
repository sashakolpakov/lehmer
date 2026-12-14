# The density of a mask from largest-term comparisons

A Salem trace gcd that gives $\liminf\ln b\ge3/32$ now gives at least $3a/23$ original positions with distinct subset sums, or $10a/53$ positions on which every fiber has weight at most one at odds $1/2$. Here $a$ is the prescribed width and $b$ the positive exterior conjugate. Both conclusions hold for all sufficiently large degrees along the sequence. A separate unbounded family of signed reciprocal factors in the generic rotation pattern retains **two thirds** of the original positions, even though every conjugate modulus is below $7/5$. [Trace gcd giving the height bound](trace-roots-in-fields-of-size-below-the-degree-over-its-logarithm.md) · [Exact transfer to marked prime lists](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## The optimal mask for a largest-digit interval test

Fix $b>1$ and an integer $K\ge1$. For selected exponents $0\le e_0<e_1<\cdots<a$ write $S_i=\sum_{j=0}^i b^{e_j}$, using zero for negative $i$. Impose $S_{i-K}<b^{e_i}$ for every $i$. This guarantees that any target $y>0$ belongs to at most $K$ intervals $[b^{e_i},S_i]$. Those intervals contain every possible choice of the largest occupied site in a representation. Removing that site and inducting on the prefix length shows that the sum of $K^{-|I|}$ over all representations $I$ of any target is at most one. The empty target has weight one. For $K=1$ all ordinary subset sums are distinct, also for powers of a complex number of modulus $b$ by the triangle inequality.

For $t\ge1$ put
```math
 F_{b,K}(t)=\sum_{j\ge K}b^{-\lfloor jt\rfloor},\qquad
 t_* = \inf\{t\ge1:F_{b,K}(t)\le1\}.
```
The set $`\{\lfloor it_*\rfloor:i\ge0\}\cap[0,a)`$ satisfies the interval test and retains $`\lceil a/t_*\rceil`$ sites. Moreover the maximal size of any selection satisfying this test divided by $a$ tends to $`1/t_*`$, even if one chooses the whole selection anew at each width.

Indeed $F$ is right-continuous by domination by the geometric series and strictly decreasing because some $\lfloor jt\rfloor$ changes between any two distinct arguments. For $`e_i=\lfloor it_*\rfloor`$ the backward gaps obey $`e_i-e_{i-j}\ge\lfloor jt_*\rfloor`$. Their finite sum over $K\le j\le i$ is strictly smaller after exponentiation and summation than the infinite sum at $`t_*`$. For the converse fix $`1\le t<t_*`$ and choose $M$ with $\sum_{j=K}^M b^{-\lfloor jt\rfloor}>1$. If the minimum of $e_i-it$ over a finite selection occurs at $i\ge M$, every backward gap at that index satisfies $e_i-e_{i-j}\le\lfloor jt\rfloor$. This violates the test. The minimum is therefore at least $-Mt$, so any selection on $a$ sites has size at most $a/t+M+1$. Take large widths, then $`t\uparrow t_*`$. At $`t_*=1`$ the upper bound is immediate.

At a reduced rational $t=u/v>1$ the test for this **exact** optimum is
```math
                       F_{b,K}(u/v)\le1\le F_{b,K}((u/v)^-).
```
To evaluate $F_{b,K}(u/v)$, sum $b^{-\lfloor ju/v\rfloor}$ over $K\le j<K+v$ and divide by $1-b^{-u}$. For the left limit multiply the term for the unique multiple of $v$ in that range by $b$ before summing. These are finite rational functions of $b$. For $b$ equal to Lehmer's degree-ten Salem number, $`t_*=9/2`$ at $K=1$. This proves optimality within the interval test of the earlier alternating gaps four and five. At $b_0=109828/100000<e^{3/32}$, the optima are $23/3$ at $K=1$ and $53/10$ at $K=2$. Since every tested mask continues to pass at larger $b$, these two rational slopes give the stated trace-gcd percentages. The first retains residues $0,7,15$ modulo 23. [Alternating gaps at the degree-ten example](../2026-12-13/a-signed-salem-family-with-small-binomial-gcds-at-every-prime.md)

## Two thirds from the phase of one expanding conjugate

Set $A=X^4+X^3-X+1$, $`A^*=X^4-X^3+X+1`$, $`F_n=X^n A+A^*`$ for $n\ge40$. Each $F_n$ has a unique irreducible factor $P_n$ with a root off the unit circle. It is reciprocal, has unbounded degree as $n$ increases, and every prime list marked by $P_n$ retains the four sites $0,1,2,3$ modulo six with all binary subset sums distinct. Each prefix therefore keeps at least $2a/3$ of its positions.

Let $c=(-1066121+864054i)/10^6$, $E=1/10000$, and $`D=\{z:|z-c|<E\}`$. The circle has $|A(z)|>1/2000$ by its Taylor expansion about $c$, where the linear term dominates the others. Throughout the disk $137/100<|z|<7/5$ and $`|A^*(z)|<10`$. Thus Rouché's theorem gives one root of $A$ and of each $F_n$ in $D$. The identity $A(X)/X^2=(X-X^{-1})^2+(X-X^{-1})+2$ pairs a root $w$ with $-1/w$. Together with complex conjugation this gives both exterior roots and both interior roots of $A$.

On the unit circle $`X^n A/A^*`$ takes values on that circle. Its winding number is $n$ by the argument principle since $A$ and $`A^*`$ each have two roots inside. A continuous map of degree $n>0$ on the circle takes the value $-1$ at least $n$ distinct times, as seen by lifting its argument over one turn. The $n$ unit roots of $F_n$ together with its roots in $D$, the conjugate disk, and both reciprocal disks account for its degree $n+4$. The irreducible factor containing the root in $D$ contains the conjugate exterior root. Its constant term is a unit, so it contains an interior root, and therefore both interior roots by conjugation. Sharing an inverse pair makes this factor reciprocal. All other factors have only unit-circle roots.

The $P_n$ are distinct since $`A,A^*`$ are coprime and a common exterior root of $F_n,F_m$ would give $z^{n-m}=1$. Their measures are bounded by $(7/5)^2$, so their degrees tend to infinity by the elementary coefficient bound. No $P_n$ is a polynomial in $X^h$ for $h>1$. Its two exterior roots both have negative real part, whereas the orbit of one nonzero root under all $`h`$th roots of unity has sum zero and would consist entirely of exterior roots. The classification of extra ratio equalities therefore puts these factors in the generic rotation pattern after torsion-class normalization for all sufficiently large $n$. [Finite exceptional factors after normalization](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md)

For $i=0,1,2,3$ set $s_i=1/2,-6/5,-1/4,-21/100$, respectively, and use the real linear form $L_i(w)=\Re w+s_i\Im w$. At every $z\in D$ the following four strict inequalities hold:
```math
             \sum_{j\ge1:\ (i-j)\bmod6\,<\,4}|L_i(z^{-j})|<1 .
```
To check them, sum the first 40 terms at the rational center. All four sums are below $987/1000$. With $r=137/100$, the error from replacing $c$ by $z$ and adding the omitted tail is at most
```math
        (1+|s_i|)\left(\frac{E}{(r-1)^2}+\frac{r^{-40}}{r-1}\right).
```
Indeed $|z^{-j}-c^{-j}|\le j E r^{-j-1}$ by factoring the difference of powers. In a nonzero signed relation on the four selected residues, divide by the leading power and its sign, where $i$ is the residue of that power. The leading contribution to $L_i$ is exactly one. The displayed strict bound excludes cancellation. A mask certified at just one embedding by requiring each absolute magnitude to exceed the sum of all its predecessors could never reach even density $1/2$ on this family. Its running sum more than doubles at each additional site and is $O_b(b^a)$ at any fixed expanding modulus $b<7/5<\sqrt2$.

## Exact arithmetic checks

The following PARI/GP computations use rational numbers and squared absolute values of Gaussian rationals. They verify the slopes and the entire complex disk used above.

```gp
F(b,k,u,v,h)=sum(j=k,k+v-1,b^(-floor(j*u/v)+h*(j%v==0)))/(1-b^-u);
b0=109828/100000;
if(sum(j=0,4,(3/32)^j/j!)<=b0,error("exponential bound"));
for(i=1,2,V=[[1,23,3],[2,53,10]][i];if(F(b0,V[1],V[2],V[3],0)>=1||F(b0,V[1],V[2],V[3],1)<=1,error("trace slopes")));
if(F(1176/1000,1,9,2,0)>=1||F(1177/1000,1,9,2,1)<=1,error("degree-ten slope"));
A=x^4+x^3-x+1; c=(-1066121+864054*I)/10^6; E=1/10000; r=137/100;
if(norm(c)<=(r+E)^2||norm(c)>=(7/5-E)^2,error("disk"));
T=subst(A,x,c+x);
if(norm(polcoef(T,0))>=(2/10^6)^2||norm(polcoef(T,1))<=36,error("linear term"));
if(norm(polcoef(T,2))>=100||norm(polcoef(T,3))>=36,error("remainder"));
if(6*E-2/10^6-10*E^2-6*E^3-E^4<=1/2000||r^40/2000<=10,error("Rouche"));
for(i=0,3,s=[1/2,-6/5,-1/4,-21/100][i+1];U=sum(j=1,40,if((i-j)%6<4,abs(real(c^-j)+s*imag(c^-j)),0));if(U>=987/1000,error("projection")));
if(987/1000+(11/5)*(E/(r-1)^2+r^-40/(r-1))>=1,error("projection error"));
```

These explicit masks leave open a uniform positive fraction over the full generic rotation pattern.
