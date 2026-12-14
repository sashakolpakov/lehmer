# An integer coefficient test at four for Salem subset sums

A consequence for the Salem gap is a finite search in each degree $m$ over Pisot polynomials whose trace and constant coefficient both equal $m$. [The exact limiting minimum of a single coefficient](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md)

Let $b>1$ be Salem, write $t=b+b^{-1}$, and let $p$ be the minimal polynomial of $t$. The other roots of $p$ are distinct and lie in $(-2,2)$. The following test certifies distinct subset sums at every original width using two integer coefficients and their denominator.

Optionally multiply $p$ by the trace polynomial of a primitive root of unity of order $2^j$, $j\ge3$. Write $P$ for the resulting monic polynomial, of degree $s$, and list its roots as $v_1<\cdots<v_{s-1}<2<t$. Let $K$ be an integer polynomial of degree $s-2$ with leading coefficient $C>0$ and exactly one root strictly between each consecutive pair of the $s-1$ compact roots. Write $k_1=[Y^{s-3}]K$ (zero for a constant), $p_1=[Y^{s-1}]P$, and form the integer
```math
                         E=k_1-Cp_1-4C .
```
If $E>0$, then $t-2>E/C\ge1/C$. More generally if $E/C\ge 2\cosh((\ln2)/m)-2$ for a positive integer $m$, every $`m`$th original position has distinct subset sums. The test uses the same fraction at every marked prime and width. Over all admissible $K$ and optional pads, the **supremum of $E/C$ is exactly $t-2$**. In particular an integer excess $E\ge\eta C$ with one fixed $\eta>0$ for every Salem polynomial would establish the Salem gap.

There is an integer evaluation giving the same supremum on the associated Pisot polynomials. For each monic Pisot polynomial $A$ with constant coefficient $C>0$, exterior root greater than $b$, and $`bA(b)+A^*(b)=0`$, set
```math
       V(A)=\frac{\max(0,-A(C+4))}{(C+5)^{\deg A-1}},
       \qquad A^*(X)=X^{\deg A}A(1/X).
```
Then $\sup_A V(A)=t-2$. This is an equality for each individual Salem number. Boyd's inequality already bounds the difference between a Pisot root and its constant coefficient using the associated Salem trace. Here the converse is quantitative and evaluates one integer at the fixed offset four. [Boyd, §6](https://doi.org/10.1090/S0025-5718-1978-0491587-8) · [Interlacers and Pisot associations with prescribed constant coefficient](../../research/lehmer-mahler-measure/prescribed-pisot-association-levels-from-compact-traces.md)

## Computing the supremum from the two coefficients

Let $u_1,\ldots,u_{s-2}$ be the roots of $K$ in increasing order. Viète's formula gives
```math
 \frac{E}{C}
   = t+v_{s-1}-4-\sum_{i=1}^{s-2}(u_i-v_i)
   < t-2 .
```
At fixed $P$ the supremum is $t+v_{s-1}-4$. Choose rational $u_i$ successively closer to $v_i$ from above inside their intervals, form the product of the linear factors, and clear denominators. The roots supplied by the optional pad include $2\cos(2\pi/2^j)$, which tends to two. This proves the assertion for $E/C$, including existence of a positive integer excess for every individual input. If $t-2>2\cosh((\ln2)/m)-2$, then $b^m>2$ and the largest differing term decides the subset sum on $0,m,2m,\ldots$. Exact binary equalities transfer to each original prime prefix with this Salem mark. [Prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Even without a pad, for $b\le2$ the loss from the exact supremum is $2-v_{s-1}=O(\ln s/s)$. For $s\ge3$ put $k=s-1$. On $[-2,v_k]$, the monic Chebyshev polynomial of degree $j\ge1$ has sup norm $2((2+v_k)/4)^j$ (use the rescaled first-kind polynomial). Use these columns and a constant column in the compact Vandermonde, then apply Hadamard's inequality. The nonzero integer discriminant of $P$ satisfies
```math
  1\le |\mathrm{disc}(P)|\le(9/2)^{2k} k^k4^{k-1}
                    ((2+v_k)/4)^{k(k-1)} .
```
Here $t\le5/2$ and each of its $k$ distances is at most $9/2$. Taking logs gives the claim. Voutier's bound on $\ln b$ in degree $2s$ implies $2-v_{s-1}=o(t-2)$ uniformly as $s\to\infty$ without padding and $1<b\le2$. Indeed $t-2\ge(\ln b)^2\gg(\ln\ln s/\ln s)^6$. Thus using the original compact roots alone recovers a fraction tending to one of the trace excess. The magnitude of that excess still varies with the input. [Voutier's bound](https://arxiv.org/abs/1211.3110)

## Computing the supremum by an integer evaluation

Write $\theta$ for the Pisot root of any eligible $A$. The other roots $\alpha$ have modulus less than one, and their absolute product is $C/\theta$. The disk map
```math
             F(z)=\prod_{\alpha\ne\theta}\frac{z-\alpha}{1-\bar\alpha z}
```
has real values $F(0)=-C/\theta$ and $F(1/b)=-b(\theta-b)/(\theta b-1)$ by the positive constant coefficient and the plus sign in the association. Put $u=C/\theta$, $v=b(\theta-b)/(\theta b-1)$, $r=1/b$. The Schwarz–Pick inequality gives $(u-r)/(1-ur)\le v\le (u+r)/(1+ur)$. For the degenerate constant disk product the same inequalities hold by continuity. Clearing the positive denominators gives both bounds
```math
       (\theta-C)(1+1/\theta)-2\le t\le(\theta-C)(1-1/\theta)+2 .
```
If $A(C+4)<0$, then $C+4<\theta$ and every interior factor has modulus at most $C+5$. Consequently $V(A)\le\theta-C-4<t-2$. If $A(C+4)\ge0$ the bound follows from $t>2$.

To attain the supremum in the limit, fix $P,K$ from the coefficient test, with $E/C>0$, and put $S(X)=X^sP(X+X^{-1})$. For each positive integer $l$ take
```math
 A_l(X)=XS(X)-l X^s(X-X^{-1})(X+X^{-1})K(X+X^{-1}).
```
This monic polynomial has degree $2s+1$, constant coefficient $lC$, and $`X A_l+A_l^*=(X^2+1)S`$. It is an irreducible Pisot polynomial with its exterior root greater than $b$. The compact interlacing proof applies to the padded $S$ verbatim: every circle root is simple, its trace is nonzero and distinct from the other pair traces, and only the exterior pair lies off the circle. The fixed pad $X^2+1$ adds the new trace zero. Explicitly the circle kernel weights are $-lK(v_i)/P'(v_i)>0$, the pad weights are $1/2$ each, and the exterior weight is negative. Positive crossings of $-1$ by $`X A_l/A_l^*`$ at all $2s$ circle roots of $(X^2+1)S$ give winding number $2s$, hence exactly one exterior zero of $A_l$. Its location above $b$ follows from $A_l(b)<0$. An integral factor missing that zero would have absolute constant coefficient strictly between zero and one. [Proof of the crossing and weight identities](../../research/lehmer-mahler-measure/prescribed-pisot-association-levels-from-compact-traces.md#the-associations-with-fixed-pad-weights)

For fixed $P,K$, the three highest coefficients of $A_l$ are $1,p_1-lC,O_{P,K}(1)-lk_1$. Every lower coefficient is $O_{P,K}(l+1)$. Evaluate at $x=lC+4$ and divide by $x^{2s}$ to obtain
```math
      A_l(x)/x^{2s}=4+p_1-k_1/C+O_{P,K}(1/l).
```
Replacing $x^{2s}$ by $(x+1)^{2s}$ has the same limit. Thus $V(A_l)\to E/C$, proving the second supremum formula. The argument allows the constant coefficient of the Pisot associate to grow arbitrarily large. In fact the entire interval of possible limits of $\theta-C$ as $C\to\infty$ for this fixed $b$ is $[t-2,t+2]$. The two Schwarz–Pick inequalities give containment. At fixed $P$ the quantity $k_1/C-p_1$ is dense between $t+v_1$ and $t+v_{s-1}$ by rational placement of the interlacing roots. For every such placement the exterior root of $A_l$ satisfies $\theta_l-lC\to k_1/C-p_1$: evaluate at $lC+y$ and divide by $(lC+y)^{2s}$ for two fixed values of $y$ bracketing $k_1/C-p_1$. The limits have opposite signs. The optional power-of-two pads have roots approaching both $-2$ and $2$, and a diagonal sequence gives the endpoints.

There is therefore a matching rational upper estimate. For $C>1$ put $U(A)=-A(C)/(C-1)^{\deg A-1}$. Each interior factor at $C$ has modulus at least $C-1$, so $U(A)\ge\theta-C>t-2$. On the fixed-degree sequences $A_l$, $U(A_l)$ has the same limit as $\theta_l-lC$. Taking successively larger pads gives $\inf_A U(A)=t-2$. Both ends of Boyd's estimate can thus be approached for the same Salem number. A positive lower bound on $V(A)$ uniform in the original polynomial is still required.

## A rational check at the degree-ten Salem number

Take its trace polynomial $p=Y^5+Y^4-5Y^3-5Y^2+4Y+3$ and adjoin the trace roots of the primitive 128th roots of unity. The following PARI/GP check produces an integer interlacer and an associated degree-75 Pisot polynomial. It verifies $E/C>1/50$ and $V(A)>1/50$. As $2\cosh((\ln2)/5)-2<1/50$, either certificate gives every fifth original position. The numerical roots in the code only choose candidate rational intervals. Exact signs certify their locations, interlacing and both inequalities.

```gp
p=y^5+y^4-5*y^3-5*y^2+4*y+3;
g=y; for(j=1,5,g=g^2-2);
P=p*g; s=poldegree(P); M=10^5; v=polrootsreal(P);
h=vector(s,i,floor(M*v[i]));
if(#v!=s || s!=37 || h[s]<=2*M,error("degree or exterior root"));
if(vecmin(vector(s-1,i,h[i+1]-h[i]))<2,error("overlapping brackets"));
if(sum(i=1,s,subst(P,y,h[i]/M)*subst(P,y,(h[i]+1)/M)>=0),error("brackets"));
K=prod(i=1,s-2,M*y-h[i]-1); C=pollead(K);
E=polcoef(K,s-3)-C*polcoef(P,s-1)-4*C;
if(50*E<=C,error("coefficient excess"));
z=x+1/x; S=simplify(x^s*subst(P,y,z));
A=simplify(x*S-x^s*(x-1/x)*z*subst(K,y,z));
if(poldegree(A)!=75 || polcoef(A,0)!=C,error("association coefficients"));
if(x*A+Polrev(Vec(A))!=(x^2+1)*S,error("reciprocal identity"));
if(-50*subst(A,x,C+4)<=(C+5)^74,error("integer evaluation"));
if((23/20)^5<=2 || 23/20+20/23-2>=1/50,error("stride"));
```
