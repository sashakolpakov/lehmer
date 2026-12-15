# When a growing shift cuts off the degree tail

For a monic integer polynomial $A$ of degree $h$, put $`A^*(X)=X^h A(1/X)`$. At any fixed $z$, the shift generating function has two terms.

```math
 \sum_{n\ge1}\bigl(z^n A(z)\pm A^*(z)\bigr)u^n
       = A(z)\frac{zu}{1-zu}\ \pm\ A^*(z)\frac{u}{1-u}.
```

The two poles give a uniform cutoff when the first term dominates on a circle. There is also a sequence of shifts tending to infinity on which **every admissible reciprocal polynomial occurs**, even if the seed is irreducible and all its zeros escape to infinity. The distinction matters when using the asymptotic for a single seed to study all degrees. These sections are usually called Salem–Boyd sequences. [Hironaka on exterior roots of Salem–Boyd sequences](https://arxiv.org/abs/math/0506602) · [The determinant ratio and admissible polynomials](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## A cutoff for individual irreducible factors

Fix $1<r<s$. Suppose every zero of $A$ outside the closed unit disk has modulus at least $s$, and let $e$ count these zeros with multiplicities. Define

```math
 C(r,s)=\frac{rs-1}{s-r}.
```

Whenever $r^n>C(r,s)^e$, every noncyclotomic irreducible factor $P$ of either section $`X^nA\pm A^*`$ has $M(P)>r$. In particular, if the seed degree is at most $H$, every factor with $M(P)\le r$ has degree at most

```math
             H+\left\lfloor H\frac{\log C(r,s)}{\log r}\right\rfloor .
```

This bound is independent of the seed coefficients. To see the root exclusion, take $|z|=\rho$ with $1<\rho\le r$. In the product for $`|A^*(z)/A(z)|`$, pair the numerator factor $1-\bar\alpha z$ with the denominator $z-\alpha$. Conjugation preserves the multiset of seed roots. For $|\alpha|\le1$ the quotient of moduli is at most one. For $|\alpha|=s_i\ge s$, its square is

```math
  1+\frac{(\rho^2-1)(s_i^2-1)}{|z-\alpha|^2}
     \le C(\rho,s_i)^2\le C(\rho,s)^2 .
```

The ratio $\log C(\rho,s)/\log\rho$ increases with $\rho$. Indeed, at $t=\log\rho$ the logarithm of $C$ is $t+2\sum_{j\ge1}s^{-j}\sinh(jt)/j$, and every summand divided by $t$ increases. It follows that $`|z^nA(z)|>|A^*(z)|`$ throughout $1<|z|\le r$. The sections are monic with constant term of magnitude one for $n\ge1$, so Kronecker's theorem puts an exterior root in each noncyclotomic irreducible factor. This proves the claim. The argument also works with the sharper product $\prod_i C(r,s_i)$.

For example, let $r=6/5$. If every exterior seed root has modulus at least $3e+2$, **the single extra shift $n\ge e+1$ suffices**, at arbitrary seed degree. For $e>0$, use

```math
 \frac{C(r,s)^e}{r^e}
   =\left(1+\frac{r-r^{-1}}{s-r}\right)^e
   < \exp(11/90)<6/5 .
```

The last inequality follows from $\log(6/5)\ge1/6$. For $e=0$ every positive shift satisfies the original criterion.

## What happens at the boundary

At $n=h=e$ every monic reciprocal polynomial $P$ of even degree $d$ occurs as a factor, no matter how far out the seed roots are required to lie. Write $(X^2-1)P=\sum f_iX^i$, an anti-reciprocal polynomial of degree $2h=d+2$. Its middle coefficient is zero. Then

```math
 A(X)=B+\sum_{i=1}^h f_{h+i}X^i,\qquad
 X^h A(X)-A^*(X)=(X^2-1)P(X).
```

The identity holds for every integer $B$. On any prescribed closed disk a sufficiently large $B$ exceeds the modulus of the remaining sum, putting every seed root outside that disk.

For a concrete finite calculation let $h\le27$ and require every seed root to have modulus greater than 100. All shifts $n\ge h+1$ are covered by the preceding cutoff. All other sections have degree at most 54. On the admissible irreducible list, the degree polynomial counting distinct factors with $1<M(P)\le6/5$ is exactly

```math
                         2z^{10}+2z^{18}.
```

Indeed the published census and exact threshold comparisons leave just the degree-ten and degree-eighteen polynomials and their reflections. The middle-coefficient construction realizes all four with $h=6,10$. The analogous degree polynomial counting $R_{d^2}(P)\le36/25$ is zero. Each of the four exact Gram ratios exceeds $36/25$, and every other candidate has $R_{d^2}\ge M(P)^2>36/25$. [Mossinghoff, Rhin and Wu, degree census](https://doi.org/10.1080/10586458.2008.10128872) · [Exact comparisons at this threshold](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Determinants for the two representatives](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

## A single growing schedule that retains the full problem

Fix any monic irreducible noncyclotomic reciprocal $P\in\mathbb Z[X]$ with $P(0)=1$, and let $d=\deg P$. There are arbitrarily large positive integers $m$ for which $P$ divides

```math
 X^{h+2m}A(X)-A^*(X),\qquad h=m^2,\qquad \deg A=h .
```

Here $A$ can be required to be **Eisenstein at two** and all of its roots to have modulus greater than $\log(h+2)$. In fact every sufficiently large multiple $m$ of the order of $X$ in $(\mathbb F_2[X]/(P\bmod2))^\times$ works. Thus the infimum of $R_{d^2}(P)$ over admissible factors on this one schedule equals the unrestricted infimum, taken at each factor's own degree $d$. The same equality holds for the infimum of $M(P)$.

First construct, for every $R\ge1$, an integer polynomial $J$ with no zero on $|z|\le R$, with $\deg J=O_P((1+R)^{d-1})$, and satisfying

```math
                        X^2J(X)=J(1/X)\pmod P.
```

The residue of $X$ is a unit in $\mathbb Z[X]/(P)$. Let $V$ be the integral remainder of $1+X^{-2}$. Its values at roots of $P$ are nonzero, since $P$ is irreducible and noncyclotomic, and positive at real roots. Choose logarithms $l_\alpha$ of those values in conjugate pairs, real at real roots. Interpolate the values $\exp(l_\alpha/t)$ by a polynomial $D_t$ of degree $<d$ with real coefficients. In the Lagrange formula for $D_t-1$, the basis polynomials have norm $O_P((1+R)^{d-1})$ on the disk and the interpolated differences are $O_P(1/t)$. Some integer $t=O_P((1+R)^{d-1})$ therefore gives $|D_t-1|<1/2$ there.

The real polynomial $D_t^t-V$ vanishes at every root of $P$. Approximate its quotient by $P$ coefficientwise by a rational polynomial without increasing the degree, closely enough that adding $V$ back after multiplication by $P$ preserves nonvanishing on the disk. Clearing denominators gives $J$ of the asserted degree, congruent to an integer multiple of $V$. The identity follows from $X^2(1+X^{-2})=1+X^2$ and reciprocity of $P$. If an explicit $J$ is wanted for a prescribed rational radius, rational coefficient search with exact root isolation terminates by this argument.

Now take $h=m^2$, $R=\log(h+2)$, and $m$ as in the theorem. Let

```math
 A_0=X^h+\mathop{\mathrm{rem}}_P(X^{-m}-X^h),\qquad
 A=A_0+2N J^m+2bP,\qquad b\in\{0,1\}.
```

For large $m$, $m\deg J=O_P(m(1+\log(h+2))^{d-1})<h$, and $d<h$. Hence $A$ is monic of degree $h$. The order condition implies $X^{h+m}=1\pmod{2,P}$, so the remainder in $A_0$ has even coefficients. Choose $b$ to make $A(0)\equiv2\pmod4$, using $P(0)=1$. All nonleading coefficients are even, proving irreducibility by Eisenstein. On the prescribed disk $N$ can be chosen large enough for $2NJ^m$ to exceed $|A_0|+2|P|$ in modulus everywhere, for either $b$. This gives the asserted root exclusion for the seed.

Modulo $P$, $A_0=X^{-m}$ and $X^{2m}J(X)^m=J(1/X)^m$. It follows that $X^{2m}A(X)=A(1/X)\pmod P$. Multiplication by $X^h$ gives the desired divisibility.

### A finite seed list containing any prescribed finite catalogue

The seed can also satisfy a nearly minimal coefficient bound. Put $R=\log(h+2)$ and let $r_h$ be a computable rational upper approximation with $R\le r_h\le R+1/h$. Use the integer cap

```math
       K_h=\lceil r_h^h\rceil\,2^{\lceil h^{3/5}\rceil}.
```

At every sufficiently large eligible $m$ the construction gives $\lVert A\rVert_1\le K_h$ and all seed roots have modulus greater than $r_h$. The one-norm is the sum of the absolute coefficients. The root condition itself forces $|A(0)|>r_h^h$. The logarithm of the cap exceeds $h\log R$ by $O(h^{3/5})$.

To see this, carry out the interpolation on the disk of radius $r_h$, using $t=O_P((1+r_h)^{d-1})$. The fixed Lagrange basis gives $\lVert D_t-1\rVert_1=O_P(1/t)$, so $\lVert D_t^t\rVert_1=O_P(1)$. Its modulus on the disk is at least $2^{-t}$. Monic division shows that $W=(D_t^t-V)/P$ has degree at most $dt$ and one-norm at most $\exp(O_P(t))$: at each of at most $dt+1$ coefficient elimination steps the current norm grows by a factor at most $1+\lVert P\rVert_1$. Round each coefficient of $W$ to a multiple of $1/D$. For an integer $D$ with $\log D=O_P(t\log(2r_h))$ taken sufficiently large, the error after multiplication by $P$ is at most $2^{-t-1}$ throughout the disk. Indeed it is at most $\lVert P\rVert_1 r_h^d(dt+1)r_h^{dt}/D$. Choose also $D\ge2^{t+1}$. Clearing this denominator gives the integral $J$, now with minimum modulus at least one on the disk and $\log\lVert J\rVert_1=O_P(t\log(2r_h))$.

The remainder $A_0-X^h$ has degree $<d$ and one-norm at most $C_P^h$ for a fixed $C_P>1$, by taking powers of the fixed matrices for multiplication by $X$ and $X^{-1}$ modulo $P$. Since $r_h$ tends to infinity, $C_P^h r_h^d=o(r_h^h)$. Thus $N=\lceil2r_h^h\rceil$ dominates the other summands on the disk as above, for either choice of $b$. Moreover

```math
       \log\lVert A\rVert_1
          \le h\log r_h+O_P\big(1+\sqrt h\,(1+r_h)^{d-1}\log(2r_h)\big)
          =h\log r_h+o(h^{3/5}).
```

This gives the claimed cap. There are finitely many monic integer seeds within it, and the root test at the rational radius is effective.

The same proof works with $P$ equal to the **squarefree product of any fixed finite set** of admissible reciprocal polynomials. The product still has unit constant coefficient, simple roots and no root at $\pm i$, exactly what the interpolation and reduction steps need. Taking $m=j!$ makes the required divisibility by the order of $X$ modulo $(2,P)$ automatic for all sufficiently large $j$. Thus a *single* seed from the finite capped list contains every prescribed factor in its section, at **every sufficiently late factorial stage**. The stage at which this occurs may depend on the finite catalogue.

For example, fix a rational $T>1$. At each integer $m$ maximize, over this finite seed list with the stated root and Eisenstein conditions, the sum of the degrees of the distinct admissible factors of its section having $M(P)<T$. Assign zero to an empty list and let $V_N$ be the running maximum through $m=N$. Each $V_N$ is computable and $0\le V_N\le2N^2+2N$. The simultaneous realization proves that $V_N$ increases to the total degree sum of the unrestricted catalogue, allowing infinity. Hence the same sum equals the Abel limit

```math
                \lim_{z\uparrow1}(1-z)\sum_{N\ge1}V_N z^N .
```

This follows by summing geometric tails, including when the increasing sequence diverges. An upper bound for that limit would bound every contributing degree. The finiteness of each seed list alone supplies no such bound.

Here is an integer check at the first degree of the admissible search. Take $J=500+2X-X^4$ and

```math
 P=\frac{X^6J-X^4J(1/X)}{1-X^2}
   =X^8+X^6-2X^5-499X^4-2X^3+X^2+1.
```

This $P$ is irreducible, has the required coefficient bound $2^9$, and has no root-of-unity quotient of distinct roots. To check the last assertion, a quotient of order $q$ would give $\varphi(q)\le64$ and $q\le8192$. It would force the multiplication matrix of $X^q$ modulo $P$ to have minimal polynomial of degree below eight, also upon reduction modulo any prime. Equivalently the eight power-basis columns would be dependent there. The exact calculation below excludes all 126 possible orders at a single prime.

Here $X^{10}=1$ modulo $(2,P)$, so $m=10$, $h=100$ and $n=120$ work. The disk radius $r_0=14/3$ exceeds $\log 102$, as follows, for example, from the exponential series through degree ten. On that disk $|J|\ge500-2r_0-r_0^4>1$. For a polynomial $F$ write $\lVert F\rVert_1$ for the sum of its absolute coefficient values. Taking $N=10^{101}(1+\lVert A_0\rVert_1+\lVert P\rVert_1)$ dominates the two remaining summands uniformly on the disk, since $r_0<5$ and their degrees are at most 100. This constructs a degree-100 Eisenstein seed for an admissible octic. The example checks the representation; its measure is large.

```gp
{
J=500+2*x-x^4;
P=x^8+x^6-2*x^5-499*x^4-2*x^3+x^2+1;
if(!polisirreducible(P)||x^6*J-polrecip(J)!=(1-x^2)*P,error("factor"));
p=1000003; y=Mod(x*Mod(1,p),P*Mod(1,p)); count=0;
for(q=2,8192,if(eulerphi(q)<=64,count++;
  if(poldegree(minpoly(y^q))!=8,error("torsion test",q))));
if(!isprime(p)||count!=126||lift(Mod(x*Mod(1,2),P*Mod(1,2))^10)!=1,error("orders"));
r=14/3;
if(sum(j=0,10,r^j/j!)<=102||500-2*r-r^4<=1,error("radius"));
y=Mod(x,P); A0=x^100+lift(y^(-10)-y^100);
N=10^101*(1+vecsum(abs(Vec(A0)))+vecsum(abs(Vec(P))));
A=A0+2*N*J^10; if(polcoef(A,0)%4!=2,A+=2*P);
if(poldegree(A)!=100||lift(Mod(1,2)*(A-x^100))!=0||polcoef(A,0)%4!=2,error("Eisenstein"));
if((x^120*A-polrecip(A))%P!=0,error("section"));
}
```

On the square-degree schedule the shift surplus and the seed root radii both tend to infinity, yet every admissible factor survives. A uniform bound on those factors, or an effective last degree for the unrestricted determinant test, remains open.
