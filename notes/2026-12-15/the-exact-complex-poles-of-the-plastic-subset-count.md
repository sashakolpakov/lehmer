# The poles of the plastic subset count and its binomial differences

Let $\rho>1$ solve $X^3-X-1=0$. Write $a_n$ for the number of distinct sums of subsets of $1,\rho,\ldots,\rho^{n-1}$, with $a_0=1$. For a center $c$ and a stride $q\ge1$ let

~~~math
 L_q(c)=\limsup_{n\to\infty}
 \left|\sum_{j=0}^n\binom nj(-c)^{n-j}a_{qj}\right|^{1/n}.
~~~

Ordinary forward differences satisfy $2.026<L_1(1)<2.027$. The next two strides give $2.240<L_2(1)<2.241$ and $2.097<L_3(1)<2.098$. In fact $L_1(t)>1+|t|$ for every real center $t$. A complex center gives a strict improvement at the same normalization:

~~~math
      c=(3+4i)/5,\qquad |c|=1,\qquad L_1(c)<1997/1000<2 .
~~~

At the rational complex center $c_0=(18+25i)/41$ the same calculation gives $L_1(c_0)<7/4<1+|c_0|$, since $16\cdot949>9\cdot41^2$. This meets the cancellation hypothesis of the [finite-degree criterion for a translated center](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md#a-translated-center-that-works-for-the-plastic-number).

These estimates concern the single plastic source at all widths. Its counts agree with the global minima at widths 9 through 48. [Finite minima](binary-subset-sum-minima-through-width-48.md) · [Binomial-difference criterion](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md)

## The exact rational function

Write $A(z)=\sum_{n\ge0}a_nz^n=N(z)/D(z)$ with $D(0)=1$. Its reduced denominator is $D(z)=z^{27}E(1/z)$, where

~~~math
 \begin{aligned}
 E(X)&=(X-1)^3(X^2+X+1)(X^3-X-1)U(X),
 \\ U(X)&=X^{19}-X^{18}+X^{16}-X^{15}+X^{13}-X^{12}-X^{10}
                         +X^9-X^7-X^2+X-1 .
 \end{aligned}
~~~

The coefficients of $N$ in ascending order are the 36 integers in the certificate below. The roots $\mu$ of $E$ are the reciprocals of the poles of $A$. In particular, $U$ is irreducible modulo 337 and is an irreducible factor over $\mathbb Q$. The fraction has a polynomial part since $\deg N=35$.

The established automaton reads binary words from the most significant digit and accepts exactly the lexicographically least representative of each sum. Closing its live transitions gives 538 reachable states and 645 labeled edges. If $T$ is the matrix counting edges, $a_n=e_0^{\mathsf T}T^n\mathbf1$. For $n\ge27$, the coefficient of $z^n$ in $DA$ is consequently a matrix coefficient of $T^{n-27}E(T)$. It satisfies the characteristic recurrence of $T$, of order 538. The 538 consecutive exact zero coefficients starting at index 36 therefore prove $DA=N$ at every index. Equivalently, with $S$ the forward shift, $E(S)a_n=0$ throughout $n\ge9$, and $E(S)a_8=-2$ is the leading coefficient of $N$. The second certificate verifies coprimality. [Automaton and proof of acceptance](../2026-12-13/the-golden-and-plastic-minima-of-finite-binary-support.md)

Run this Python block at the repository root. It takes its two labeled transitions directly from the existing automaton and explores every reachable state.

~~~python
from runpy import run_path

path = "notes/2026-12-13/verify_finite_binary_support_minima.py"
transition = run_path(path)["plastic_transition"]()

states = [frozenset()]
index = {states[0]: 0}
edges = []
for state in states:
    row = []
    for bit in (0, 1):
        successor = transition(state, bit)
        if successor is None:
            continue
        if successor not in index:
            index[successor] = len(states)
            states.append(successor)
        row.append(index[successor])
    edges.append(row)
assert (len(states), sum(map(len, edges))) == (538, 645)

D = [1,-3,2,1,0,-2,1,0,0,-2,6,-4,-2,-1,6,-1,-3,-2,5,-2,1,-3,4,-3,1,-1,2,-1]
N = [1,-1,0,1,0,0,-1,1,1,-2,1,0,0,0,-1,2,-1,-1,1,0,1,-2,0,2,0,0,-2,2,2,0,-2,0,4,2,-2,-2]
suffixes = [1] * len(states)
a = []
for n in range(len(N) + len(states)):
    a.append(suffixes[0])
    coefficient = sum(d * a[n-j] for j, d in enumerate(D[:n+1]))
    assert coefficient == (N[n] if n < len(N) else 0)
    suffixes = [sum(suffixes[j] for j in row) for row in edges]
~~~

## Which poles survive taking differences

Partial fractions give terms of the form $p(n)\mu^n$, plus a finitely supported initial sequence. Sampling every $`q`$th term raises each base to $\mu^q$; the binomial difference at $c$ then shifts it to $\mu^q-c$. The initial sequence can contribute base $-c$, of modulus $|c|$. A surviving pole gives its absolute base as a lower bound for the limsup by the radius-of-convergence formula.

Every root of $U$ is a nontorsion unit: an odd-degree irreducible cyclotomic polynomial has degree one. Since 19 is prime, $\mathbb Q(\mu^q)=\mathbb Q(\mu)$ for its roots at every positive stride. Indeed a rational power would be a rational unit $\pm1$. Thus the 19 conjugate powers are pairwise distinct and cannot coincide with powers from the other factors, whose degrees are at most three. Their shifted nonzero bases all survive.

There is a root of $U$ in the disk of radius $10^{-4}$ about $(-10112-2505i)/10000$. On that disk the linear Taylor term dominates the sum of the constant and all higher terms on the boundary, as certified below. In particular $\Re\mu<-1.011$, so $|\mu-t|>1+t$ at every $t\ge0$. The signs $U(101/100)<0<U(6/5)$ also give a real conjugate with $|\mu-1|<1/5$. Thus the shifted pole has conjugates of distinct absolute values. No positive power of $\mu-1$ can be rational. By the same prime-degree argument, taking an arithmetic progression of indices *after* the ordinary binomial difference retains every degree-19 base on every residue class. The limsup along each such progression, taking roots in the original index, therefore exceeds two. For $t<0$, the pole base $\rho$ gives $\rho-t>1+|t|$. The normalized maximum over all pole bases strictly decreases for $t\ge0$. Indeed $(\mu-t')/(1+t')$ lies on the segment from $(\mu-t)/(1+t)$ to $-1$ for $t'>t$, and the maximum modulus at $t$ exceeds one. For integer centers from 1 through 50 the minimum consequently occurs at 50 and is strictly between 1.000232 and 1.000233.

## Exact disk tests

The following PARI/GP block tests each asserted radius using rational coefficients. The Schur recursion sends a real polynomial $P$ of degree $d$, leading coefficient $a$ and constant coefficient $h$, to $(aP-hX^dP(1/X))/X$. When $|h|<|a|$, the roots of $P$ lie in the open unit disk exactly when the reduced polynomial has that property. This follows by Rouché on the circle, with a boundary zero shared by the two polynomials. If the roots are all in the closed disk, the reduced polynomial also has all roots there by approximation from the interior. Thus a strict failure $|h|>|a|$ at any stage certifies a root outside the closed disk. The equality case is excluded in the tests. For a nonreal center the product with the coefficientwise conjugate polynomial makes the recursion real.

~~~gp
U=x^19-x^18+x^16-x^15+x^13-x^12-x^10+x^9-x^7-x^2+x-1;
E=(x-1)^3*(x^2+x+1)*(x^3-x-1)*U;
D=Polrev([1,-3,2,1,0,-2,1,0,0,-2,6,-4,-2,-1,6,-1,-3,-2,5,-2,1,-3,4,-3,1,-1,2,-1]);
N=Polrev([1,-1,0,1,0,0,-1,1,1,-2,1,0,0,0,-1,2,-1,-1,1,0,1,-2,0,2,0,0,-2,2,2,0,-2,0,4,2,-2,-2]);
if(polrecip(D)!=E || poldegree(gcd(N,D))!=0,error("fraction"));
if(matsize(factormod(U,337))[1]!=1,error("irreducibility"));
if(subst(U,x,101/100)>=0 || subst(U,x,6/5)<=0,error("real conjugate"));

inside(P) = {
  my(h,a); P=P/content(P);
  while(poldegree(P)>0,
    h=polcoef(P,0); a=pollead(P);
    if(abs(h)==abs(a),error("equality"));
    if(abs(h)>abs(a),return(0));
    P=(a*P-h*polrecip(P))\x; P=P/content(P));
  1
}
teststride(q,lower) = {
  my(f=polresultant(subst(U,x,y),x-y^q,y));
  my(g=polresultant(subst(E,x,y),x-y^q,y));
  if(inside(subst(f,x,1+lower*x)),error("lower"));
  if(!inside(subst(g,x,1+(lower+1/1000)*x)),error("upper"))
}
teststride(1,2026/1000); teststride(2,2240/1000); teststride(3,2097/1000);
if(inside(subst(U,x,50+51*1000232/10^6*x)),error("center 50 lower"));
if(!inside(subst(E,x,50+51*1000233/10^6*x)),error("center 50 upper"));

c=(3+4*I)/5; R=1997/1000;
if(!inside(subst(E,x,c+R*x)*subst(E,x,conj(c)+R*x)),error("complex center"));
c=(18+25*I)/41; R=7/4;
if(!inside(subst(E,x,c+R*x)*subst(E,x,conj(c)+R*x)),error("seven fourths"));
w=(-10112-2505*I)/10000; V=subst(U,x,w+x/10000);
l1(z)=abs(real(z))+abs(imag(z));
h=polcoef(V,1); rest=l1(polcoef(V,0))+sum(i=2,19,l1(polcoef(V,i)));
if(rest>=max(abs(real(h)),abs(imag(h))),error("Rouche disk"));
~~~
