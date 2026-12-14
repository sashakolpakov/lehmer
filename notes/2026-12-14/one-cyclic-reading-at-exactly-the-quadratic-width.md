# One cyclic reading at exactly the quadratic width

Let $\alpha$ be a nontorsion algebraic unit with monic reciprocal minimal polynomial $P$, degree $d$, and $0<H=\ln M(P)\le\ln(6/5)$. Put $n=d^2$. For all sufficiently large $d$, the following statements hold uniformly.

* If $\mathbb Q(\alpha^n)=\mathbb Q(\alpha)$, there are an even $b\le4n^{25}$, an odd $q$ and a unit $x\bmod q$ with $P(x)=0$ and $x^n=b\bmod q$. Two binary words of length $n$ give the same sum at $x$ if and only if they give the same sum at $\alpha$.
* If the field drops at $n$, then for every fixed $C$ and all sufficiently large $d$ depending on $C$, no such exact reading with $|b|\le n^C$ exists.
* For every input, including a field drop, the equation $x^n+2nx=b\bmod q$ gives an exact reading with the same bounds.

Both constructions test at most $n$ integers $b$, use the exponent $n$ exactly and give $\ln q=nH+O(d\ln n)$. In particular, at least $q^{0.9998}$ residues occur. A common positive lower bound for $H$ remains open. [Finite bound for ordinary binary sums](when-one-gram-determinant-group-remembers-every-binary-remainder.md#the-number-of-represented-classes-at-quadratic-width)

## The two choices of polynomial

Write $Y(T)=T^n+sT$. Use $s=0$ when the power generates the full field. For $s=2n$ the values $Y(\alpha_i)$ on all conjugates are distinct at every sufficiently large degree. Indeed, $Y$ is injective on the closed unit disk because the divided difference of $T^n$ at two distinct points there has modulus at most $n<s$. Reciprocity places at least $d/2$ conjugates in the disk. If $g=[\mathbb Q(\alpha):\mathbb Q(Y(\alpha))]\ge2$, the conjugates split into $d/g$ fibers of size $g$. Each fiber contains at most one point in the disk. Hence $g=2$ and every fiber pairs an expanding root $u$ with a root $v$ in the disk. The equality $Y(u)=Y(v)$ and $|u|\le e^H\le6/5$ imply

$$
                |u|^n\le1+s(1+|u|)\le1+3s,\qquad
                nH\le(d/2)\ln(1+3s).
$$

This contradicts the degree bound $H\gg(\ln(3d))^{-3}$ for sufficiently large $d$. The same bound gives $d\ln n=o(nH)$ uniformly. [Degree bound and its use at quadratic width](one-odd-cyclic-modulus-preserving-every-binary-equality.md#a-uniform-quotient-ring-within-a-short-interval-of-quadratic-width)

## A finite list of even values

For either choice of $s$ giving distinct $y_i=Y(\alpha_i)$, put $C(Z)=\prod_i(Z-y_i)$, $\Delta=|\operatorname{disc}C|$, and let $A$ be the integral matrix of multiplication by $\alpha$ in the power basis. Take $S$ to be the least power of two at least $n^{24}$. Test the $n$ values $b=Sj$ for $n<j\le2n$. At each $b$ compute

$$
 E=bI-Y(A),\quad R=|\det E|,\quad D=\operatorname{Tr}(\operatorname{adj}E),
 \quad q_b=\frac{R}{\gcd(R,\gcd(R,D)^2)} .
$$

The determinant is odd because $s$ and $b$ are even and $A$ is a unit modulo two. For $q_b>1$ reduce the rational number $\operatorname{Tr}(A\operatorname{adj}E)/D$ to lowest terms and take its residue $x$ modulo $q_b$. The trace formula gives $P(x)=0$ and $Y(x)=b$. Its local proof applies to any integral $Y$ with distinct $y_i$. At each prime retained by $q_b$ a unique $y_i$ maximizes $v(b-y_i)$, so the local Galois group fixes its corresponding $\alpha_i$. Cancellation of the term indexed by $i$ in the trace difference gives the asserted scalar to the full retained precision. [Trace formula and its local proof](one-odd-cyclic-modulus-preserving-every-binary-equality.md#a-finite-test-for-obtaining-a-scalar-at-the-same-exponent)

For this list the mean loss satisfies

$$
 \frac1n\sum_{n<j\le2n}\ln\frac{R(Sj)}{q_{Sj}}
 \le 2d\sum_{\ell\mid\Delta}\frac{\ln\ell}{\ell-1}+\frac{\ln\Delta}{n}
 \le 4d\ln n
$$

for all sufficiently large $d$, with the sum over prime divisors. In the proof of the first inequality, a cluster of roots at valuation depth $t>0$ is met in at most $n/\ell^{\lceil t\rceil}+1$ places on this grid, because $S$ is invertible at every odd prime. There is no loss at two. This is the same cluster count as for consecutive even values. For the last inequality, Hadamard's bound on the Vandermonde determinant gives

$$
   \ln\Delta\le d\ln d+2(d-1)\big(nH+d\ln(1+s)\big).
$$

Indeed $|y_i|\le(1+s)\max(1,|\alpha_i|)^n$. Thus $\ln\Delta/n=O(d+\ln n)$ and $\ln\ln(3\Delta)\le(3/2)\ln n+O(1)$. Use $\sum_{\ell\mid\Delta}\ln\ell/(\ell-1)\le\ln\ln(3\Delta)+O(1)$. [Cluster count and prime-divisor estimate](one-odd-cyclic-modulus-preserving-every-binary-equality.md#the-average-loss-on-passing-to-a-scalar)

Put $B=Sn$. For each expanding $\alpha_i$ discard grid points $b$ with $|b-y_i|<B/(16d)$. Each root discards at most $n/(8d)+1$ points. At least $3n/4$ points remain for large $d$, with conditional mean loss at most $6d\ln n$. For every remaining $b$ and $|\alpha_i|\le1$ we have $|b-y_i|\ge B-s-1\ge B/2$. For $|\alpha_i|>1$ we have $|b-y_i|\ge|\alpha_i|^n/(128d)$. This follows from the exclusion if $|\alpha_i|^n\le8B$. Otherwise subtract $b+s|\alpha_i|\le2B+6s/5$ from $|\alpha_i|^n$. At some remaining point,

$$
     \ln q_b\ge nH+\frac d2\ln(B/2)-d\ln(128d)-6d\ln n
                   >(n-1)H+d\ln(2n).
$$

The last inequality holds because $B\ge n^{25}$. At every point $\ln q_b\le\ln R\le nH+d\ln(2B+s+1)$. Choose the largest $q_b$, breaking ties by the least $b$. This integer search needs neither $H$ nor a factorization.

## Exact equality and the obstruction

If a signed difference $W$ of two words is nonzero at $\alpha$, its norm satisfies

$$
           0<|\operatorname{Res}(P,W)|\le n^d e^{(n-1)H}<q_b
$$

at the chosen point. A common root modulo $q_b$ forces this integer to be divisible by $q_b$. Conversely $W(\alpha)=0$ implies $P\mid W$ in $\mathbb Z[T]$, hence $W(x)=0$. This proves exact agreement and transfers the native lower bound $\ln Y_n\ge(1-\eta)nH$ for the number of endpoints, with $\eta<0.00019$. The upper bound on $\ln q_b$ and $d\ln n=o(nH)$ give the stated occupancy.

For the obstruction take $g=[\mathbb Q(\alpha):\mathbb Q(\alpha^n)]\ge2$ and let $D_n$ be the minimal polynomial of $\alpha^n$. Every scalar reading with $P(x)=0$ and $x^n=b$ satisfies $q\mid D_n(b)$, since $P\mid D_n(T^n)$. This integer is nonzero because $\alpha^n\in\mathbb Q$ would make $\alpha^n$ a rational unit $\pm1$. Each conjugate of $\alpha^n$ occurs $g$ times in the powered characteristic polynomial. Consequently

$$
         \ln q\le\ln|D_n(b)|
              \le\frac{nH+d\ln(1+|b|)}{g}.
$$

For each fixed $C$ and $|b|\le n^C$, the right side is at most $(1/2+o(1))nH$, strictly smaller than $\ln Y_n$. An exact reading would require at least $Y_n$ residues.

## Two finite checks

Let $P_{10}=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. For $P_{10}$ the first grid point at $n=100$ with $s=0$ gives a modulus of 1,667 bits. For the irreducible $P_{10}(T^2)$, the uncorrected powered polynomial at $n=400$ has only ten distinct roots. The first grid point with $s=800$ gives a modulus of 4,333 bits and certifies every length-400 equality. The code checks a strict norm bound, both congruences and the degree drop using integer arithmetic. [The degree-ten unit and its conjugates](one-odd-cyclic-modulus-preserving-every-binary-equality.md#testing-just-the-exponent-equal-to-the-width)

~~~gp
check(P,s,bits,drop)={
  my(d=poldegree(P),n=d^2,A=matcompanion(P),S=2^logint(2*n^24-1,2));
  my(b=S*(n+1),Y=A^n+s*A,E=b*matid(d)-Y,J=matadjoint(E));
  my(R=abs(matdet(E)),D=trace(J),q=R/gcd(R,gcd(R,D)^2));
  my(z=Mod(trace(A*J)/D,q),C=charpoly(A^n),v=Vec(charpoly(A^(n-1))));
  if(!polisirreducible(P) || poldegree(gcd(C,deriv(C)))!=drop,error("degree"));
  if(!issquarefree(charpoly(Y)) || logint(q,2)+1!=bits,error("radix"));
  if(subst(P,x,z)!=0 || z^n+s*z!=Mod(b,q),error("scalar"));
  if(q^2<=n^(2*d)*norml2(v),error("word norm"));
};
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
check(P,0,1667,0);
check(subst(P,x,x^2),800,4333,10);
~~~
