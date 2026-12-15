# The exact degree series for small reciprocal units with abelian trace

Let $P$ range over all monic irreducible reciprocal integer polynomials whose root $\alpha$ is nontorsion and whose trace $t=\alpha+\alpha^{-1}$ generates an abelian extension of $\mathbb Q$. Allow all degrees and all root signatures. Write $d=\deg P$, $M(P)$ for the Mahler measure and $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for the ratio of the two coefficient-shift Gram determinants.

At $T=43/25$, the degree polynomial counting distinct $P$ with $M(P)\le T$ and the one counting $R(P)\le T^2$ are both $2z^6$. The two polynomials are $P_0(X)$ and $P_0(-X)$, where

```math
              P_0=X^6-2X^5+2X^4-3X^3+2X^2-2X+1 .
```

They attain the exact minimum of both quantities. Their measure is the positive exterior root $\theta=1.635573\ldots$ of $P_0$, and their Gram ratio is $940441548967574673/318500202505934680$ with square root $1.718347\ldots$. In the admissible search beginning at degree eight both degree polynomials are zero. Calegari and Guo identified $\theta$ as the least Salem number of abelian type. The proof below also covers factors having several exterior roots or nonreal trace, and checks the determinant threshold at the factor's own degree. [Calegari–Guo, after Proposition 8.2](https://math.uchicago.edu/~fcale/papers/AbelianSpiders.pdf) · [Gram inequality and determinant definition](what-is-finite-in-the-determinant-gap.md)

## A degree bound when the trace is nonreal

The trace is an algebraic integer in a cyclotomic field, by Kronecker–Weber. For nonreal $t$, complex conjugation commutes with every automorphism there, and thus each embedding sends $t-\bar t$ to the difference of the corresponding trace and its complex conjugate. The absolute norm of this nonzero algebraic integer is at least one. Write $s_\sigma=|\log|\sigma\alpha||$ over all $d$ embeddings. Each $s_\sigma$ is positive, since otherwise $\sigma t$ would be real. The trace identity gives

```math
  |\sigma(t-\bar t)|=2|\Im(\sigma\alpha+(\sigma\alpha)^{-1})|
            \le 4\sinh s_\sigma .
```

Here $\bar t\in\mathbb Q(t)$. Repeating the norm over $\mathbb Q(\alpha)$, using the concavity of $\log\sinh s$ for $s>0$ and $\sum_\sigma s_\sigma=2\log M(P)$, gives

```math
             \log M(P)\ \ge\ \frac d2\mathop{\mathrm{arsinh}}(1/4).
             \tag{1}
```

This norm argument also applies to a nonreciprocal unit with nonreal abelian trace. For a reciprocal irreducible, inversion gives a nonidentity automorphism fixing $t$, so $d=2[\mathbb Q(t):\mathbb Q]$. At $d\ge6$ the bound (1) exceeds $\log2$, since $`e^{\mathop{\mathrm{arsinh}}(1/4)}=(1+\sqrt{17})/4>1.27`$ and $1.27^3>2$. At $d=4$, a nonreal quadratic integral trace has imaginary part of modulus at least $\sqrt3/2$ by its discriminant. The exterior roots then form a conjugate pair of modulus $r>1$ with $r-r^{-1}\ge\sqrt3/2>1/\sqrt2$. This implies $M(P)=r^2>2$. At $d=2$ the trace is a rational integer, and a nontorsion reciprocal quadratic has $|t|\ge3$ and measure at least $(3+\sqrt5)/2$.

## The real traces below the threshold

In an abelian field a real trace has only real conjugates. Put $b=\max_\sigma|\sigma t|$. If $b\le2$, all conjugates of $\alpha$ have modulus one, contradicting Kronecker's theorem. If $M(P)\le T$, each exterior trace contributes the outside root of $X^2-(\sigma t)X+1$, so $b\le T+T^{-1}<76/33$. The classification of Calegari, Morrison and Snyder gives just four possible houses in this smaller interval:

```math
  \frac{\sqrt7+\sqrt3}{2},\qquad \sqrt5,\qquad
  1+2\cos(2\pi/7),\qquad \frac{1+\sqrt5}{\sqrt2}.
```

The fifth house in their list, $(1+\sqrt{13})/2$, exceeds $T+T^{-1}$. For the first, second and fourth houses, $b$ and $-b$ are conjugates, as their irreducible even minimal polynomials show. In each case $b>13/6=3/2+2/3$, so these two traces alone give $M(P)>(3/2)^2>T$. The criterion uses multiplicity of the outside pairs even for inputs admitting opposite roots. [Calegari–Morrison–Snyder, Theorems 1.0.1 and 1.0.5](https://doi.org/10.1007/s00220-010-1136-2)

The remaining house is a root of $G(Y)=Y^3-2Y^2-Y+1$. Its other conjugates are in $(-1,0)$ and $(0,1)$. Thus $t$ is conjugate to $b$ or $-b$, and the lifts give precisely $P_0(X)=X^3G(X+X^{-1})$ and its reflection. These are irreducible because the totally real cubic has an embedding where $t^2-4<0$, preventing it from being a square. The trace is in $\mathbb Q(\zeta_7+\zeta_7^{-1})$. The determinant computation below puts both factors below $T^2$, and all other factors satisfy $R(P)\ge M(P)^2>T^2$. This proves the degree polynomial for both tests.

## A computable last period for Laurent polynomials

Take a fixed integer Laurent polynomial $A$ supported on $[-w,w]$ with $A(X)\ne A(1/X)$. At each primitive order $n$ put $t=A(\zeta_n)$ and examine the irreducible factors of the product of $X^2-tX+1$ over primitive $`n`$th roots, counting each factor once. For any cutoff $U>1$, all nontorsion factors with $M(P)\le U$ occur at periods satisfying

```math
             \varphi(n)\le B,\qquad n\le 2B^2,\qquad
             B=\max\left(2w,\frac{4w\log U}{\mathop{\mathrm{arsinh}}(1/4)}\right).
             \tag{2}
```

Indeed, reality of $t$ forces $\Phi_n$ to divide the nonzero polynomial $X^w(A(X)-A(1/X))$ of degree at most $2w$. In the nonreal case, $X^w(A(X)-t)$ shows $[\mathbb Q(\zeta_n):\mathbb Q(t)]\le2w$. Equation (1) then bounds $\varphi(n)$ as in (2). Finally $\varphi(n)\ge\sqrt{n/2}$ follows by multiplication of the prime-power factors. The period bound requires no restriction on the size of the coefficients or irreducibility of the full product. Together with finite polynomial factorization it computes the degree-and-order generating polynomial. For reciprocal factors at $U=43/25$, the nonreal branch is entirely excluded, so $\varphi(n)\le2w$ already suffices.

For example, with $A(T)=T^7+T^9+T^{19}$ the exact degree-and-order polynomial at $43/25$ for reciprocal factors is $z^6(u^7+u^{14})$, under either cutoff. The only cyclotomic divisors of $T^{19}(A(T)-A(1/T))$ have orders $1,2,7,14$. The first two give $\pm3$. At orders $7,14$ one gets respectively the positive and negative trace orbits of $1+\zeta_7+\zeta_7^{-1}$. These statements give a finite tail in the period as well as in the degree.

```gp
{
T=43/25; cap=T+1/T; G=y^3-2*y^2-y+1;
P=x^6-2*x^5+2*x^4-3*x^3+2*x^2-2*x+1;
if(!polisirreducible(P)||x^3*subst(G,y,x+1/x)!=P,error("sextic"));
if(polsturm(G,[-1,0])!=1||polsturm(G,[0,1])!=1||polsturm(G,[2,cap])!=1,error("trace"));
for(i=1,3,H=[y^4-5*y^2+1,y^2-5,y^4-6*y^2+4][i];
  if(!polisirreducible(H)||polsturm(H,[13/6,cap])!=1||polsturm(H,[cap,+oo]),error("paired traces")));
if(cap>=76/33||cap^2-cap-3>=0,error("fifth house"));
forstep(s=-1,1,2,Q=subst(P,x,s*x); C=matrix(36,36,i,j,polcoef(Q^2,6-abs(i-j)));
  R=matdet(C)/matdet(C[1..35,1..35]);
  if(R!=940441548967574673/318500202505934680||R>=T^2,error("Gram")));
A=x^7+x^9+x^19; V=factor(x^19*(A-subst(A,x,1/x))); orders=List();
for(j=1,matsize(V)[1],n=poliscyclo(V[j,1]);if(n,
  listput(orders,n); z=Mod(A,V[j,1]);
  if((subst(G,y,z)==0)!=(n==7)||(subst(G,y,-z)==0)!=(n==14),error("trace at order",n))));
if(Set(Vec(orders))!=[1,2,7,14],error("orders"));
}
```
