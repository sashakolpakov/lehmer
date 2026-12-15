# A degree cutoff from the spectrum of an integral symmetric matrix

Let $P$ be a monic irreducible reciprocal integer polynomial of degree $d\ge8$, with nontorsion roots and no root-of-unity quotient between distinct roots. Define $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ using the Gram determinants of the coefficient shifts.

Consider the following class. In a finite symmetric integer matrix $A$ with spectral radius strictly below $2019/1000$, choose any eigenvalue $y$ and a root $z$ of $z^2-yz+1=0$. Suppose some root $\alpha$ of $P$ satisfies $\alpha^m=\zeta z^n$ for nonzero integers $m,n$ and a root of unity $\zeta$. The matrix dimension, all the other eigenvalues, the exponents and the order of $\zeta$ may vary.

Every polynomial in this class has $d\le36$, and **every one satisfies $R(P)>36/25$**. Thus the degree generating polynomial counting distinct $P$ in this class with $25\Delta_{d^2}(P)\le36\Delta_{d^2-1}(P)$ is zero. The result permits $y$ to be a subdominant eigenvalue. [Original determinant test and admissibility](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#the-integer-inequality-to-prove)

## The spectrum of a connected component

Decompose $A$ into indecomposable blocks by a simultaneous permutation of rows and columns, and choose one whose spectrum contains $y$. If its spectrum lies in $[-2,2]$, every conjugate of $y$ also lies there. Both roots of $Z^2-yZ+1$ and all their conjugates then have modulus one. They are algebraic integers, so Kronecker's theorem would make $z$ torsion, contrary to the relation with $\alpha$.

McKee and Smyth classify all the remaining indecomposable integral symmetric matrices of spectral radius less than $2.019$. Their Table 1 contains ten radii and seventeen matrices up to equivalence, the largest with eighteen rows. Consequently $[\mathbb Q(y):\mathbb Q]\le18$ and $[\mathbb Q(z):\mathbb Q]\le36$. Take the $h$-th power of the relation, where $h$ is the order of $\zeta$. The powers of distinct conjugates of $\alpha$ are still distinct, so $\mathbb Q(\alpha)=\mathbb Q(\alpha^{mh})=\mathbb Q(z^{nh})\subseteq\mathbb Q(z)$. This gives the claimed absolute degree bound irrespective of the number of other blocks. [McKee and Smyth, Theorem 3 and Table 1](https://arxiv.org/pdf/0907.0371#page=3)

If $M(P)>6/5$, Jensen's inequality gives $R(P)\ge M(P)^2>36/25$. At measure at most $6/5$, the exhaustive bounded-degree census leaves only the two Salem polynomials $L,S$ below and their reflections. The census of primitive-in-$`X`$ polynomials applies because a nontrivial power substitution would give a torsion quotient between two roots. The measure of a monic integer unit polynomial cannot equal $6/5$: its exterior real roots contribute algebraic units up to sign and its exterior nonreal roots contribute algebraic units in conjugate pairs. For the finite candidates, the exact degree-ten comparison gives $\lfloor1000R(L)\rfloor=1487$ and the degree-eighteen comparison gives $\lfloor1000R(S)\rfloor=1479$. Reflection preserves the Gram ratio by sign changes on rows and columns. Testing the four candidates suffices regardless of which ones admit the specified representation. [Mossinghoff, Rhin and Wu, Theorem 1 and the degree census](https://doi.org/10.1080/10586458.2008.10128872) · [Exact census reduction at six fifths](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

The class contains the degree-ten Lehmer polynomial itself. For the tree with arms of lengths $1,2,6$ incident to a central vertex, let $f$ be the characteristic polynomial of its adjacency matrix. This is the first entry of Table 1. It satisfies $X^{10}f(X+X^{-1})=L(X^2)$, so the positive square root of the Salem number provides $z$. The following calculation uses the path recurrence to check this identity and complementary Gram minors to compute the two ratios. [Complementary-minor formula](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

```gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
S=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
ratio(P)={
  my(d=poldegree(P),k=d*d,U=matrix(d,d),v=Mod(1,P),step=Mod(x,P),c);
  for(i=0,k+d-2,c=Col(vector(d,j,polcoef(lift(v),j-1)));U+=c*c~;v*=step);
  c=Col(vector(d,j,polcoef(lift(v),j-1)));
  matdet(U+c*c~)/matdet(U)
};
if(vector(2,i,floor(1000*ratio([L,S][i])))!=[1487,1479],error("Gram"));
path=vector(7);path[1]=1;path[2]=x;
for(i=3,7,path[i]=x*path[i-1]-path[i-2]);
f=x*path[2]*path[3]*path[7]-path[3]*path[7]-path[2]^2*path[7]-path[2]*path[3]*path[6];
if(simplify(x^10*subst(f,x,x+1/x))!=subst(L,x,x^2),error("tree"));
```

## Products of spectral values

There is also a finite degree cutoff if $\alpha^m$ is a torsion multiple of a product of arbitrarily many integer powers of such $z$, taken from any number of matrices. Let $K$ be the compositum of the splitting fields of $X^s f(X+X^{-1})$ for the seventeen listed blocks, with $s$ the size and $f$ the characteristic polynomial. Changing the sign of a block changes every corresponding $z$ by a sign. Cyclotomic blocks contribute only roots of unity. After raising to a common power one has $\alpha^{mh}\in K$, and hence $\mathbb Q(\alpha)\subseteq K$ as before. Since adjoining the eigenvalues of a block and the quadratic roots over them takes degree at most $2^s s!$, the fixed bound $[K:\mathbb Q]\le(2^{18}18!)^{17}$ suffices. The original degree generating series below a fixed measure or Gram threshold is therefore a computable polynomial for this larger class: enumerate the finite list through that degree and test membership in the divisible multiplicative group of the finitely many algebraic units in $K$. For the membership test, first check the root field embeds in $K$; then use the integer exponent vectors in a basis of the unit group of $K$ modulo torsion and test rational linear span. This bound gives no degree cutoff for sources without the spectral representation.
